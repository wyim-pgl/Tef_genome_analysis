#!/usr/bin/env python3
"""Summarize Tsedey scaffolds (query) aligned to PI-494237 hap1 v2 chromosomes (target).

Reuses dna_summarize.py parsing and the Dabbi high-quality selection unchanged
(primary tp:P, 20 <= mapQ <= 254, block length >= 1 kb). Coverage = 0-based half-open
interval union. Query coverage is reported against total scaffold length and against
non-N (ACGT) bases; target coverage against hap1 chromosome lengths, by A/B subgenome.

Scaffold placement: for each scaffold, the high-quality query-union bp to each target
chromosome; subgenome = the one receiving most of the scaffold's aligned bp; the scaffold is
flagged A/B-mixed when the minority subgenome receives >= 10% of its aligned bp. An uncovered
scaffold or base is NOT a presence/absence call: Tsedey is a 2014 short-read draft.
"""
import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path
import re
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from dna_summarize import parse_paf, selected, sha256, union_bp  # noqa: E402
from tsedey_assembly_metrics import records  # noqa: E402

MIXED_MINOR_FRACTION = 0.10


def merge(intervals):
    out = []
    for s, e in sorted(intervals):
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def overlap_bp(a, b):
    """Overlap of two merged, sorted interval lists."""
    i = j = total = 0
    while i < len(a) and j < len(b):
        lo, hi = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
        if hi > lo:
            total += hi - lo
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return total


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--paf', type=Path, required=True)
    p.add_argument('--query-fasta', type=Path, required=True)
    p.add_argument('--target-lengths', type=Path, required=True, help='TSV chr<TAB>length_bp; chr names 1A..10B')
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args()

    tlen = {}
    with a.target_lengths.open() as h:
        for r in csv.DictReader(h, delimiter='\t'):
            tlen[r['chr']] = int(r['length_bp'])
    if set(tlen) != {f'{i}{s}' for s in 'AB' for i in range(1, 11)}:
        raise ValueError('target must be exactly the 20 hap1 chromosomes 1A..10B')
    qlen, qn = {}, {}
    for seqid, seq in records(a.query_fasta):
        qlen[seqid] = len(seq)
        qn[seqid] = [[m.start(), m.end()] for m in re.finditer(r'N+', seq)]
    rows = []
    with a.paf.open() as h:
        for i, line in enumerate(h, 1):
            try:
                rows.append(parse_paf(line, qlen, tlen))
            except ValueError as exc:
                raise ValueError(f'PAF line {i}: {exc}') from exc
    if not rows:
        raise ValueError('empty PAF')

    q_total = sum(qlen.values())
    q_n = sum(e - s for v in qn.values() for s, e in v)
    out = {'query_sequences': len(qlen), 'query_length_bp': q_total, 'query_n_bp': q_n,
           'query_acgt_bp': q_total - q_n, 'target_length_bp': sum(tlen.values()),
           'target_length_bp_by_subgenome': {s: sum(v for k, v in tlen.items() if k[-1] == s) for s in 'AB'},
           'paf_records': len(rows), 'scopes': {}}
    for scope, subset in [('primary', [r for r in rows if r['primary'] == 'P']),
                          ('primary_mapq20_block1kb', [r for r in rows if selected(r)])]:
        qiv, tiv = defaultdict(list), defaultdict(list)
        for r in subset:
            qiv[r['query']].append((r['qstart'], r['qend']))
            tiv[r['target']].append((r['tstart'], r['tend']))
        q_cov = q_cov_acgt = 0
        for q, iv in qiv.items():
            m = merge(iv)
            c = sum(e - s for s, e in m)
            q_cov += c
            q_cov_acgt += c - overlap_bp(m, qn[q])
        t_cov = {t: union_bp(tiv[t]) for t in tlen}
        nm, bl = sum(r['nmatch'] for r in subset), sum(r['blocklen'] for r in subset)
        out['scopes'][scope] = {
            'records': len(subset),
            'query_covered_bp': q_cov, 'query_covered_fraction_of_length': q_cov / q_total,
            'query_covered_acgt_bp': q_cov_acgt, 'query_covered_fraction_of_acgt': q_cov_acgt / (q_total - q_n),
            'query_sequences_with_alignment': len(qiv),
            'target_covered_bp': sum(t_cov.values()), 'target_covered_fraction': sum(t_cov.values()) / sum(tlen.values()),
            'target_covered_fraction_by_subgenome': {s: sum(v for k, v in t_cov.items() if k[-1] == s) /
                                                     out['target_length_bp_by_subgenome'][s] for s in 'AB'},
            'approx_alignment_identity': nm / bl if bl else None}
        if scope == 'primary_mapq20_block1kb':
            hq_t_cov, hq_q = t_cov, qiv
    a.out.mkdir(parents=True, exist_ok=False)
    with (a.out / 'target_coverage.tsv').open('x') as h:
        h.write('chromosome\tsubgenome\tlength_bp\thq_covered_bp\thq_covered_fraction\n')
        for t in sorted(tlen, key=lambda x: (x[-1], int(x[:-1]))):
            h.write(f'{t}\t{t[-1]}\t{tlen[t]}\t{hq_t_cov[t]}\t{hq_t_cov[t] / tlen[t]:.6f}\n')

    hq = [r for r in rows if selected(r)]
    per = defaultdict(lambda: defaultdict(list))
    for r in hq:
        per[r['query']][r['target']].append((r['qstart'], r['qend']))
    cats = defaultdict(lambda: {'scaffolds': 0, 'length_bp': 0, 'acgt_bp': 0, 'hq_aligned_bp': 0})
    with (a.out / 'scaffold_placement.tsv').open('x') as h:
        h.write('scaffold\tlength_bp\tacgt_bp\thq_aligned_union_bp\tA_bp\tB_bp\tbest_chr\tbest_chr_bp\t'
                'n_target_chr\tsubgenome\tab_mixed\n')
        for q in qlen:
            acgt = qlen[q] - sum(e - s for s, e in qn[q])
            if q not in per:
                cat = 'no_hq_alignment'
                h.write(f'{q}\t{qlen[q]}\t{acgt}\t0\t0\t0\t\t0\t0\t{cat}\t\n')
                aligned = 0
            else:
                by_chr = {t: union_bp(iv) for t, iv in per[q].items()}
                aligned = union_bp([x for iv in per[q].values() for x in iv])
                sub = {s: union_bp([x for t, iv in per[q].items() if t[-1] == s for x in iv]) for s in 'AB'}
                best = max(by_chr, key=lambda t: (by_chr[t], t))
                major = 'A' if sub['A'] >= sub['B'] else 'B'
                minor = sub['B' if major == 'A' else 'A']
                mixed = minor >= MIXED_MINOR_FRACTION * aligned
                cat = f'{major}_mixed' if mixed else major
                h.write(f"{q}\t{qlen[q]}\t{acgt}\t{aligned}\t{sub['A']}\t{sub['B']}\t{best}\t{by_chr[best]}\t"
                        f"{len(by_chr)}\t{major}\t{int(mixed)}\n")
            c = cats[cat]
            c['scaffolds'] += 1
            c['length_bp'] += qlen[q]
            c['acgt_bp'] += acgt
            c['hq_aligned_bp'] += aligned
    with (a.out / 'placement_by_subgenome.tsv').open('x') as h:
        h.write('category\tscaffolds\tlength_bp\tlength_fraction\tacgt_bp\thq_aligned_bp\n')
        for cat in ['A', 'B', 'A_mixed', 'B_mixed', 'no_hq_alignment']:
            c = cats[cat]
            h.write(f"{cat}\t{c['scaffolds']}\t{c['length_bp']}\t{c['length_bp'] / q_total:.6f}\t{c['acgt_bp']}\t"
                    f"{c['hq_aligned_bp']}\n")
    out.update(paf_sha256=sha256(a.paf), query_fasta_sha256=sha256(a.query_fasta),
               target_lengths_sha256=sha256(a.target_lengths),
               definitions={'selection': 'primary tp:P, 20<=mapQ<=254, blocklen>=1000 (Dabbi comparison, unchanged)',
                            'coverage': '0-based half-open interval union; query ACGT coverage excludes N runs inside aligned spans',
                            'placement': f'subgenome receiving most HQ query-union bp; A/B-mixed if minority >= {MIXED_MINOR_FRACTION:.0%} of aligned bp',
                            'identity': 'sum PAF nmatch / sum blocklen; approximate, overlap-inclusive; not SNP divergence',
                            'limits': 'uncovered sequence is not PAV evidence; 2014 short-read draft with known A/B chimerism'})
    with (a.out / 'summary.json').open('x') as h:
        json.dump(out, h, indent=2)
        h.write('\n')


if __name__ == '__main__':
    main()
