#!/usr/bin/env python3
"""Summarize minimap2 asm5 PAFs of terminal segments vs hap1/hap2/Dabbi.

Per query x target assembly: up to --top target sequences ranked by query bp covered (union of
query intervals over all primary+secondary hits with identity >= --min-id and aln >= --min-aln),
with the target span of those hits and their strand majority. The query's own locus is
excluded when query and target assembly are the same.
Usage: summarize_segaln.py --dir D --out O
"""
import argparse
import csv
from collections import defaultdict
from pathlib import Path


def union_len(iv):
    tot, cur = 0, None
    for s, e in sorted(iv):
        if cur is None or s > cur[1]:
            if cur:
                tot += cur[1] - cur[0]
            cur = [s, e]
        else:
            cur[1] = max(cur[1], e)
    return tot + (cur[1] - cur[0] if cur else 0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--dir', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--min-id', type=float, default=0.95)
    ap.add_argument('--min-aln', type=int, default=2000)
    ap.add_argument('--top', type=int, default=4)
    a = ap.parse_args()
    d = Path(a.dir)
    q = {r[0]: r for r in csv.reader(open(d / 'q.tsv'), delimiter='\t')}
    out = open(a.out, 'w')
    out.write('query\tquery_asm\tquery_locus\tqlen\ttarget_asm\trank\ttarget\tq_cov_bp\tq_cov_frac\t'
              'target_span\tstrand_plus_frac\n')
    for tasm in ('h1', 'h2', 'db'):
        hits = defaultdict(lambda: defaultdict(list))
        qlen = {}
        for line in open(d / f'q_vs_{tasm}.paf'):
            f = line.rstrip('\n').split('\t')
            qn, ql, qs, qe, st, tn, tl, ts, te, m, al = f[:11]
            qlen[qn] = int(ql)
            if int(al) < a.min_aln or int(m) / int(al) < a.min_id:
                continue
            qid, qasm, qseq, qs0, qe0 = q[qn]
            if qasm == tasm and tn == qseq and int(ts) < int(qe0) and int(te) > int(qs0):
                continue  # own locus
            hits[qn][tn].append((int(qs), int(qe), int(ts), int(te), st, int(qe) - int(qs)))
        for qn in q:
            qid, qasm, qseq, qs0, qe0 = q[qn]
            ql = qlen.get(qn, int(qe0) - int(qs0))
            ranked = sorted(hits[qn].items(), key=lambda kv: -union_len([(h[0], h[1]) for h in kv[1]]))
            if not ranked:
                out.write(f'{qn}\t{qasm}\t{qseq}:{qs0}-{qe0}\t{ql}\t{tasm}\t0\tnone\t0\t0\t-\t-\n')
            for i, (tn, hs) in enumerate(ranked[:a.top], 1):
                cov = union_len([(h[0], h[1]) for h in hs])
                ts = min(h[2] for h in hs); te = max(h[3] for h in hs)
                plus = sum(h[5] for h in hs if h[4] == '+') / sum(h[5] for h in hs)
                out.write(f'{qn}\t{qasm}\t{qseq}:{qs0}-{qe0}\t{ql}\t{tasm}\t{i}\t{tn}\t{cov}\t{cov / ql:.2f}\t'
                          f'{ts / 1e6:.3f}-{te / 1e6:.3f}Mb\t{plus:.2f}\n')
    out.close()


if __name__ == '__main__':
    main()
