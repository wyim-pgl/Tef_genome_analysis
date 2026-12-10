#!/usr/bin/env python3
"""Check that featureCounts features (exon rows grouped by gene_id) are structurally identical v1 -> v2.

For every gene in the v1 GTF:
  missing          : absent from the v2 GTF (organellar removal or withheld split model)
  identical        : same seqid (after stripping HAP1_), coordinates and strand
  shifted          : same seqid and strand, every exon start/end moved by one common offset
  moved_same       : other seqid and/or flipped strand, exon set an exact rigid image
                     (+: v2 = v1 + d ; -: v2 = C - v1 with strand flipped)
  structure_differs: anything else (exon count, lengths or spacing changed)
Also compares exon-overlap gene pairs (featureCounts ambiguity) between v1 and v2: pairs of genes
whose exons overlap on the same strand-agnostic interval (counting was unstranded).
"""
import argparse
import collections
import json
import re
import sys

GID = re.compile(r'gene_id "([^"]+)"')


def read_exons(path):
    genes = collections.defaultdict(list)
    seqids = set()
    with open(path) as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            f = line.rstrip('\n').split('\t')
            if len(f) < 9 or f[2] != 'exon':
                continue
            m = GID.search(f[8])
            seqids.add(f[0])
            genes[m.group(1)].append((f[0], int(f[3]), int(f[4]), f[6]))
    for g in genes:
        genes[g] = sorted(set(genes[g]))
    return genes, seqids


def classify(e1, e2):
    if e1 == e2:
        return 'identical'
    if len(e1) != len(e2):
        return 'structure_differs'
    s1 = {x[0] for x in e1}
    s2 = {x[0] for x in e2}
    if len(s1) != 1 or len(s2) != 1:
        return 'structure_differs'
    st1, st2 = {x[3] for x in e1}, {x[3] for x in e2}
    a = sorted((x[1], x[2]) for x in e1)
    b = sorted((x[1], x[2]) for x in e2)
    if st1 == st2:
        d = {y[0] - x[0] for x, y in zip(a, b)} | {y[1] - x[1] for x, y in zip(a, b)}
        if len(d) == 1:
            return 'shifted' if s1 == s2 else 'moved_same'
    flip = {'+': '-', '-': '+'}
    if {flip.get(s, s) for s in st1} == st2:
        b_rev = list(reversed(b))
        c = {x[0] + y[1] for x, y in zip(a, b_rev)} | {x[1] + y[0] for x, y in zip(a, b_rev)}
        if len(c) == 1:
            return 'moved_same'
    return 'structure_differs'


def overlap_pairs(genes):
    by_seq = collections.defaultdict(list)
    for g, ex in genes.items():
        for s, a, b, _ in ex:
            by_seq[s].append((a, b, g))
    pairs = set()
    for s, iv in by_seq.items():
        iv.sort()
        active = []
        for a, b, g in iv:
            active = [x for x in active if x[1] >= a]
            for _, _, h in active:
                if h != g:
                    pairs.add(tuple(sorted((g, h))))
            active.append((a, b, g))
    return pairs


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument('--v1', required=True)
    ap.add_argument('--v2', required=True)
    ap.add_argument('--out-prefix', required=True)
    a = ap.parse_args(argv)
    g1, sq1 = read_exons(a.v1)
    g2, sq2 = read_exons(a.v2)
    print('seqid samples v1', sorted(sq1)[:3], 'v2', sorted(sq2)[:3], file=sys.stderr)
    norm = lambda s: s[5:] if s.startswith('HAP1_') else s
    cls = {}
    for g, e1 in g1.items():
        e2 = g2.get(g)
        if e2 is None:
            cls[g] = 'missing'
            continue
        n1 = [(norm(s), x, y, st) for s, x, y, st in e1]
        n2 = [(norm(s), x, y, st) for s, x, y, st in e2]
        cls[g] = classify(n1, n2)
    extra = sorted(set(g2) - set(g1))
    counts = collections.Counter(cls.values())
    p1, p2 = overlap_pairs(g1), overlap_pairs(g2)
    kept = {g for g, c in cls.items() if c != 'missing'}
    p1k = {p for p in p1 if p[0] in kept and p[1] in kept}
    res = dict(v1_genes=len(g1), v2_genes=len(g2), v2_only_genes=len(extra), classes=dict(counts),
               v1_overlap_pairs=len(p1), v1_overlap_pairs_among_kept=len(p1k), v2_overlap_pairs=len(p2),
               overlap_pairs_lost=sorted(p1k - p2), overlap_pairs_gained=sorted(p2 - p1k))
    with open(a.out_prefix + '.gene_class.tsv', 'w') as fh:
        fh.write('gene_id\tclass\n')
        for g in sorted(cls):
            fh.write(f'{g}\t{cls[g]}\n')
    with open(a.out_prefix + '.summary.json', 'w') as fh:
        json.dump(res, fh, indent=2)
    print(json.dumps({k: v for k, v in res.items() if not k.startswith('overlap_pairs_')}, indent=1))
    print('overlap pairs lost/gained:', len(res['overlap_pairs_lost']), len(res['overlap_pairs_gained']))


if __name__ == '__main__':
    main()
