#!/usr/bin/env python3
"""Lift the full hap1 Hi-C pairs table (v1 coordinates) to assembly v2 via the base-exact crosswalk.

Input pairs: end_placement_20261003/hic/hap1/pairs.tsv.gz, one line per read pair with both primary
ends mapped: ``chr1 pos1 mapq1 chr2 pos2 mapq2`` (0-based mapped 5' positions, v1 ids ``HAP1_Teff1H1A``).
Crosswalk: assembly_v2 ``PI494237_hap1.v2.crosswalk.tsv`` (v1 ids WITHOUT the HAP1_ prefix, 1-based
inclusive intervals, rel +/-). Every v2 placed part is an exact (possibly reverse-complemented) copy of
its v1 interval, so a mapped position lifts exactly; ends on removed sequence (organellar, trimmed
adaptor, removed gaps) are dropped.

Filters follow the pilot: both ends MAPQ >= 30; exact-coordinate dedup (the pairs table has no strand,
so the key is the unordered (chr, pos) pair; slightly more aggressive than the pilot's strand-aware key).

Outputs (``--out``): v1 and v2 500-kb chromosome contact matrices (upper triangle TSV), qc.json,
moved_pieces.tsv (partner locality of every relocated/reordered piece in v1 vs v2 coordinates),
contacts_500kb_v2.png and affected_chromosomes_100kb.png.
"""
import argparse
import bisect
import csv
import gzip
import json
import re
import sys
from array import array
from pathlib import Path

CHR_RX = re.compile(r'^(?:HAP1_)?Teff1H(\d+)([AB])$')
POS_BITS = 26          # chromosomes are < 67 Mb
CHR_BITS = 5           # 20 chromosomes


def chrom_order(names):
    keyed = []
    for n in names:
        m = CHR_RX.match(n)
        if m:
            keyed.append(((int(m.group(1)), m.group(2)), n))
    keyed.sort()
    return [n for _, n in keyed]


def read_fai(path):
    with open(path) as fh:
        return {l.split('\t')[0]: int(l.split('\t')[1]) for l in fh}


def load_crosswalk(path):
    """v1 seq (no prefix) -> sorted list of (v1_start0, v1_end0_excl, v2_seq, v2_start1, v2_end1, rel)."""
    lift = {}
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            if r['v2_file'] != 'genome':
                continue                       # removed organellar / trimmed / removed gap
            lift.setdefault(r['v1_seq'], []).append(
                (int(r['v1_start']) - 1, int(r['v1_end']), r['v2_seq'], int(r['v2_start']), int(r['v2_end']), r['rel']))
    starts = {}
    for k, v in lift.items():
        v.sort()
        starts[k] = [x[0] for x in v]
    return lift, starts


def lift_pos(seq, p, lift, starts):
    rows = lift.get(seq)
    if rows is None:
        return None
    i = bisect.bisect_right(starts[seq], p) - 1
    if i < 0:
        return None
    s0, e0, v2s, a, b, rel = rows[i]
    if p >= e0:
        return None
    off = p - s0
    return (v2s, a - 1 + off) if rel == '+' else (v2s, b - 1 - off)


def encode(c1, p1, c2, p2):
    if (c1, p1) > (c2, p2):
        c1, p1, c2, p2 = c2, p2, c1, p1
    return (((c1 << POS_BITS | p1) << CHR_BITS | c2) << POS_BITS) | p2


def decode(keys, np):
    pmask = (1 << POS_BITS) - 1
    cmask = (1 << CHR_BITS) - 1
    p2 = keys & pmask
    c2 = (keys >> POS_BITS) & cmask
    p1 = (keys >> (POS_BITS + CHR_BITS)) & pmask
    c1 = (keys >> (2 * POS_BITS + CHR_BITS)) & cmask
    return c1, p1, c2, p2


def matrix_from(keys, chroms, lengths, binw, np):
    offs, n = [], 0
    for c in chroms:
        offs.append(n)
        n += -(-lengths[c] // binw)
    offs = np.array(offs, dtype=np.int64)
    c1, p1, c2, p2 = decode(keys, np)
    i = offs[c1] + p1 // binw
    j = offs[c2] + p2 // binw
    lo, hi = np.minimum(i, j), np.maximum(i, j)
    m = np.zeros((n, n), dtype=np.int64)
    np.add.at(m, (lo, hi), 1)
    return m, offs


def write_matrix(m, path, np):
    ii, jj = np.nonzero(m)
    with open(path, 'w') as fh:
        fh.write('bin1\tbin2\tpairs\n')
        for a, b in zip(ii.tolist(), jj.tolist()):
            fh.write(f'{a}\t{b}\t{m[a, b]}\n')


def piece_stats(keys, chroms, piece_chr, s0, e0, np):
    """Pairs with exactly one end inside [s0,e0) of chromosome piece_chr (index); partner locality."""
    c1, p1, c2, p2 = decode(keys, np)
    in1 = (c1 == piece_chr) & (p1 >= s0) & (p1 < e0)
    in2 = (c2 == piece_chr) & (p2 >= s0) & (p2 < e0)
    one = in1 ^ in2
    pc = np.where(in1, c2, c1)[one]
    pp = np.where(in1, p2, p1)[one]
    n = int(one.sum())
    cis = pc == piece_chr
    mid = (s0 + e0) // 2
    dist = np.abs(pp[cis] - mid)
    out = dict(partner_pairs=n, cis=int(cis.sum()),
               within_1Mb=int((dist <= 1_000_000).sum()), within_2Mb=int((dist <= 2_000_000).sum()))
    out['frac_within_1Mb'] = round(out['within_1Mb'] / n, 4) if n else None
    out['frac_within_2Mb'] = round(out['within_2Mb'] / n, 4) if n else None
    if n:
        # top partner 500-kb bin excluding bins overlapping the piece itself
        b = pc.astype(np.int64) * 1000 + pp // 500_000
        own = (pc == piece_chr) & (pp // 500_000 >= s0 // 500_000) & (pp // 500_000 <= (e0 - 1) // 500_000)
        b = b[~own]
        if b.size:
            vals, cnt = np.unique(b, return_counts=True)
            k = int(np.argmax(cnt))
            out['top_partner'] = f'{chroms[int(vals[k] // 1000)]}:{(vals[k] % 1000) * 0.5:.1f}-{(vals[k] % 1000) * 0.5 + 0.5:.1f}Mb'
            out['top_partner_pairs'] = int(cnt[k])
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument('--pairs', required=True)
    ap.add_argument('--crosswalk', required=True)
    ap.add_argument('--fai-v1', required=True)
    ap.add_argument('--fai-v2', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--mapq', type=int, default=30)
    ap.add_argument('--max-lines', type=int, default=0, help='testing only')
    a = ap.parse_args(argv)
    import numpy as np
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=False)
    len1, len2 = read_fai(a.fai_v1), read_fai(a.fai_v2)
    ch1, ch2 = chrom_order(len1), chrom_order(len2)
    assert len(ch1) == 20 and len(ch2) == 20, (ch1, ch2)
    i1 = {c: k for k, c in enumerate(ch1)}
    i2 = {c: k for k, c in enumerate(ch2)}
    lift, starts = load_crosswalk(a.crosswalk)
    # Q19.4: print id samples from both sides before joining
    sample_pairs_ids = []
    print('id samples: v1 fai', ch1[:2], '| v2 fai', ch2[:2], '| crosswalk', sorted(lift)[:2], file=sys.stderr)
    k1, k2 = array('q'), array('q')
    c = dict(lines=0, both_mapq=0, v1_both_chr=0, v2_both_chr=0, end_removed=0, end_unplaced_v2=0)
    opener = gzip.open if a.pairs.endswith('.gz') else open
    with opener(a.pairs, 'rt') as fh:
        for line in fh:
            c['lines'] += 1
            if a.max_lines and c['lines'] > a.max_lines:
                break
            s1, q1s, m1, s2, q2s, m2 = line.rstrip('\n').split('\t')
            if len(sample_pairs_ids) < 2:
                sample_pairs_ids.append(s1)
                if len(sample_pairs_ids) == 2:
                    print('id samples: pairs', sample_pairs_ids, file=sys.stderr)
            if int(m1) < a.mapq or int(m2) < a.mapq:
                continue
            c['both_mapq'] += 1
            q1, q2 = int(q1s), int(q2s)
            if s1 in i1 and s2 in i1:
                c['v1_both_chr'] += 1
                k1.append(encode(i1[s1], q1, i1[s2], q2))
            n1, n2 = s1[5:] if s1.startswith('HAP1_') else s1, s2[5:] if s2.startswith('HAP1_') else s2
            l1, l2 = lift_pos(n1, q1, lift, starts), lift_pos(n2, q2, lift, starts)
            if l1 is None or l2 is None:
                c['end_removed'] += 1
                continue
            if l1[0] in i2 and l2[0] in i2:
                c['v2_both_chr'] += 1
                k2.append(encode(i2[l1[0]], l1[1], i2[l2[0]], l2[1]))
            else:
                c['end_unplaced_v2'] += 1
    u1 = np.unique(np.frombuffer(k1, dtype=np.int64))
    u2 = np.unique(np.frombuffer(k2, dtype=np.int64))
    c['v1_unique_matrix_pairs'], c['v2_unique_matrix_pairs'] = int(u1.size), int(u2.size)
    for tag, u, ch in [('v1', u1, ch1), ('v2', u2, ch2)]:
        a1, _, a2, _ = decode(u, np)
        c[f'{tag}_cis'] = int((a1 == a2).sum())
        c[f'{tag}_trans'] = int((a1 != a2).sum())
    lens1 = {k: len1[k] for k in ch1}
    lens2 = {k: len2[k] for k in ch2}
    m1, _ = matrix_from(u1, ch1, lens1, 500_000, np)
    m2, offs2 = matrix_from(u2, ch2, lens2, 500_000, np)
    write_matrix(m1, out / 'contacts_500kb_v1.tsv', np)
    write_matrix(m2, out / 'contacts_500kb_v2.tsv', np)
    with open(out / 'bins_v2.tsv', 'w') as fh:
        fh.write('bin\tseqid\tstart0\tend0\n')
        b = 0
        for chname in ch2:
            for s in range(0, lens2[chname], 500_000):
                fh.write(f'{b}\t{chname}\t{s}\t{min(s + 500_000, lens2[chname])}\n')
                b += 1
    # moved pieces: relocate / reorder rows that land on v2 chromosomes
    rows = []
    with open(a.crosswalk) as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            if r['action'] in ('relocate', 'reorder') and r['kind'] == 'W' and r['v2_seq'] in i2:
                v1c = 'HAP1_' + r['v1_seq']
                st1 = piece_stats(u1, ch1, i1[v1c], int(r['v1_start']) - 1, int(r['v1_end']), np)
                st2 = piece_stats(u2, ch2, i2[r['v2_seq']], int(r['v2_start']) - 1, int(r['v2_end']), np)
                row = dict(piece=r['note'], action=r['action'], length=int(r['length']),
                           v1=f"{r['v1_seq']}:{r['v1_start']}-{r['v1_end']}",
                           v2=f"{r['v2_seq']}:{r['v2_start']}-{r['v2_end']}({r['rel']})")
                row.update({f'v1_{k}': v for k, v in st1.items()})
                row.update({f'v2_{k}': v for k, v in st2.items()})
                rows.append(row)
    keys = sorted({k for r in rows for k in r}, key=lambda k: (not k in ('piece', 'action', 'length', 'v1', 'v2'), k))
    with open(out / 'moved_pieces.tsv', 'w') as fh:
        w = csv.DictWriter(fh, keys, delimiter='\t', restval='')
        w.writeheader()
        w.writerows(rows)
    (out / 'qc.json').write_text(json.dumps(dict(counts=c, mapq=a.mapq, bin=500_000, chromosomes_v1=ch1,
        chromosomes_v2=ch2, dedup='exact unordered (chr,pos) pair, no strand in input table',
        lift='crosswalk W/N parts with v2_file==genome; removed sequence dropped'), indent=2) + '\n')
    plot(m1, m2, ch1, ch2, lens1, lens2, out, np, u1, u2)
    print(json.dumps(c), file=sys.stderr)


def plot(m1, m2, ch1, ch2, lens1, lens2, out, np, u1, u2):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    full = m2 + np.triu(m2, 1).T
    fig, ax = plt.subplots(figsize=(11, 10))
    im = ax.imshow(np.log1p(full), origin='lower', cmap='magma', interpolation='nearest')
    ticks, offs = [], 0
    for c in ch2:
        n = -(-lens2[c] // 500_000)
        ticks.append(offs + n / 2)
        ax.axhline(offs - .5, color='grey', lw=.3)
        ax.axvline(offs - .5, color='grey', lw=.3)
        offs += n
    ax.set_xticks(ticks, ch2, rotation=90, fontsize=7)
    ax.set_yticks(ticks, ch2, fontsize=7)
    ax.set_title('Assembly v2 hap1, full Hi-C lifted from v1 (MAPQ>=30, dedup), 500 kb\nUnbalanced log1p counts')
    fig.colorbar(im, ax=ax, label='log(1 + pair count)')
    fig.tight_layout()
    fig.savefig(out / 'contacts_500kb_v2.png', dpi=180)
    plt.close(fig)
    # affected chromosomes, cis only, 100-kb bins, v1 vs v2
    affected = ['Teff1H2A', 'Teff1H2B', 'Teff1H6B', 'Teff1H10B']
    fig, axes = plt.subplots(2, 4, figsize=(18, 9))
    for row, (tag, u, ch, lens, pref) in enumerate([('v1', u1, ch1, lens1, 'HAP1_'), ('v2', u2, ch2, lens2, '')]):
        a1, p1, a2, p2 = decode(u, np)
        for col, name in enumerate(affected):
            ci = ch.index(pref + name)
            sel = (a1 == ci) & (a2 == ci)
            n = -(-lens[pref + name] // 100_000)
            m = np.zeros((n, n), dtype=np.int64)
            i, j = p1[sel] // 100_000, p2[sel] // 100_000
            np.add.at(m, (np.minimum(i, j), np.maximum(i, j)), 1)
            m = m + np.triu(m, 1).T
            ax = axes[row, col]
            ax.imshow(np.log1p(m), origin='lower', cmap='magma', interpolation='nearest')
            ax.set_title(f'{tag} {name} cis, 100 kb', fontsize=9)
            ax.set_xlabel('Mb x10')
    fig.tight_layout()
    fig.savefig(out / 'affected_chromosomes_100kb.png', dpi=150)
    plt.close(fig)


if __name__ == '__main__':
    main()
