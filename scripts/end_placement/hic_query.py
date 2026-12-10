#!/usr/bin/env python3
"""Hi-C contacts of each region (candidate terminal components and controls).

Input: pairs.tsv.gz from hic_pairs.py (chr1 pos1 mapq1 chr2 pos2 mapq2; one haplotype),
regions.tsv from define_regions.py. Only regions whose `seq` occurs in the pairs reference are
used. Both ends MAPQ >= --mapq. Exact-coordinate duplicates are removed per region.

For every region, each pair with exactly one end inside the region (the other end = partner)
is classed as
  near   partner on the same sequence within --near bp of the region
  cisfar partner on the same sequence further away
  trans  partner on another chromosome
  unpl   partner on an unplaced sequence (name without 'Teff' chromosome tag)
Pairs with both ends inside the region are `within` (not used for fractions).
Also writes, per region, partner counts in 1-Mb bins of every chromosome (long table) so the
partner peak can be located, and the genome-wide marginal (MAPQ-passing pair ends per 1-Mb bin,
P.marginal.tsv) used as the expectation for observed/expected partner enrichment.
"""
import argparse
import bisect
import csv
import gzip
import re
from collections import Counter, defaultdict

CHR = re.compile(r'Teff\dH(\d+[AB])$')


def is_chrom(name):
    return bool(CHR.search(name))


def load_regions(path, seqs=None):
    reg = defaultdict(list)
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            reg[r['seq']].append((int(r['start']), int(r['end']), r['region_id']))
    for v in reg.values():
        v.sort()
    return reg


def load_windows(path):
    out = defaultdict(list)
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            out[r['region_id']].append((r['label'], r['seq'], int(r['start']), int(r['end'])))
    return out


def hits(reg, seq, pos):
    """region ids containing pos (regions may overlap; lists are short)."""
    lst = reg.get(seq)
    if not lst:
        return []
    i = bisect.bisect_right(lst, (pos, float('inf'), ''))
    out = []
    for s, e, rid in lst[max(0, i - 60):i]:
        if s <= pos < e:
            out.append((rid, s, e))
    return out


def classify(seq, s, e, pseq, ppos, near):
    if pseq == seq:
        d = s - ppos if ppos < s else ppos - e + 1
        return 'near' if d <= near else 'cisfar'
    return 'trans' if is_chrom(pseq) else 'unpl'


def _lines(fh, allow_truncated):
    try:
        yield from fh
    except EOFError:
        if not allow_truncated:
            raise


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--pairs', required=True)
    ap.add_argument('--regions', required=True)
    ap.add_argument('--out-prefix', required=True)
    ap.add_argument('--mapq', type=int, default=30)
    ap.add_argument('--near', type=int, default=2_000_000)
    ap.add_argument('--windows', help='optional TSV region_id label seq start end: count partner pairs '
                    'of each region inside its windows (local current-vs-proposed test)')
    ap.add_argument('--allow-truncated', action='store_true',
                    help='stop quietly at a truncated gzip end (interim query of a file still being written)')
    a = ap.parse_args()
    reg = load_regions(a.regions)
    win = load_windows(a.windows) if a.windows else {}
    win_by_seq = defaultdict(list)
    for rid, ws in win.items():
        for label, seq, ws0, we0 in ws:
            win_by_seq[seq].append((ws0, we0, rid, label))
    win_pairs = Counter()
    win_ends = Counter()
    seen = defaultdict(set)
    counts = defaultdict(Counter)
    bins = defaultdict(Counter)
    total = Counter()
    marginal = Counter()
    with gzip.open(a.pairs, 'rt') as fh:
        for line in _lines(fh, a.allow_truncated):
            parts = line.rstrip('\n').split('\t')
            if len(parts) != 6:
                continue  # partial last line of a truncated interim file
            c1, p1, q1, c2, p2, q2 = parts
            total['pairs'] += 1
            if int(q1) < a.mapq or int(q2) < a.mapq:
                continue
            total['mapq_ok'] += 1
            p1 = int(p1); p2 = int(p2)
            marginal[(c1, p1 // 1_000_000)] += 1
            marginal[(c2, p2 // 1_000_000)] += 1
            for cc, pp in ((c1, p1), (c2, p2)):
                for ws0, we0, wrid, label in win_by_seq.get(cc, ()):
                    if ws0 <= pp < we0:
                        win_ends[(wrid, label)] += 1
            h1 = hits(reg, c1, p1)
            h2 = hits(reg, c2, p2)
            if not h1 and not h2:
                continue
            key = (c1, p1, c2, p2) if (c1, p1) <= (c2, p2) else (c2, p2, c1, p1)
            for (hs, seq, pseq, ppos, other) in ((h1, c1, c2, p2, h2), (h2, c2, c1, p1, h1)):
                for rid, s, e in hs:
                    if key in seen[rid]:
                        continue
                    if any(o[0] == rid for o in other):
                        seen[rid].add(key)
                        counts[rid]['within'] += 1
                        continue
                    seen[rid].add(key)
                    counts[rid][classify(seq, s, e, pseq, ppos, a.near)] += 1
                    bins[rid][(pseq, ppos // 1_000_000)] += 1
                    for label, wseq, ws0, we0 in win.get(rid, ()):
                        if pseq == wseq and ws0 <= ppos < we0:
                            win_pairs[(rid, label)] += 1
    with open(a.out_prefix + '.contacts.tsv', 'w') as fh:
        fh.write('region_id\twithin\tnear\tcisfar\ttrans\tunpl\n')
        for rid in sorted(counts):
            c = counts[rid]
            fh.write(f"{rid}\t{c['within']}\t{c['near']}\t{c['cisfar']}\t{c['trans']}\t{c['unpl']}\n")
    with open(a.out_prefix + '.bins.tsv', 'w') as fh:
        fh.write('region_id\tpartner_seq\tpartner_mb\tpairs\n')
        for rid in sorted(bins):
            for (pseq, mb), n in sorted(bins[rid].items()):
                fh.write(f'{rid}\t{pseq}\t{mb}\t{n}\n')
    if win:
        with open(a.out_prefix + '.windows.tsv', 'w') as fh:
            fh.write('region_id\tlabel\tseq\tstart\tend\tregion_partner_pairs\tpairs_to_window\t'
                     'window_ends\ttotal_ends\n')
            tot_ends = 2 * total['mapq_ok']
            for rid, ws in sorted(win.items()):
                n = sum(counts[rid][k] for k in ('near', 'cisfar', 'trans', 'unpl'))
                for label, wseq, ws0, we0 in ws:
                    fh.write(f'{rid}\t{label}\t{wseq}\t{ws0}\t{we0}\t{n}\t{win_pairs[(rid, label)]}\t'
                             f'{win_ends[(rid, label)]}\t{tot_ends}\n')
    with open(a.out_prefix + '.marginal.tsv', 'w') as fh:
        fh.write('seq\tmb\tends\n')
        for (seq, mb), n in sorted(marginal.items()):
            fh.write(f'{seq}\t{mb}\t{n}\n')
    with open(a.out_prefix + '.totals.tsv', 'w') as fh:
        for k, v in total.items():
            fh.write(f'{k}\t{v}\n')


if __name__ == '__main__':
    main()
