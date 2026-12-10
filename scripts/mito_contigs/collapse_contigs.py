#!/usr/bin/env python3
"""Greedy non-redundant collapse of assembly contigs (draft mt sequence set).

Usage: collapse_contigs.py <in.fa> <out.fa> <minimap2> <workdir>
Contigs are processed longest first. Each contig is aligned (minimap2 -x asm5 -c) to the pieces
already accepted AND to itself (intra-contig repeats/circular overlap); bases covered by alignments
>= 2 kb at >= 99 % identity to an earlier-accepted piece or to an earlier position of the same
contig are dropped. Uncovered runs >= 1 kb are kept as new pieces named <contig>:<start>-<end>.
Shared repeats therefore end up once; the output is an unordered, multipartite sequence set, not
a resolved genome path.
"""
import os
import subprocess
import sys

MIN_BLOCK, MIN_ID, MIN_KEEP = 2000, 0.99, 1000


def read_fa(p):
    seqs, name = {}, None
    for line in open(p):
        if line.startswith('>'):
            name = line[1:].split()[0]
            seqs[name] = []
        else:
            seqs[name].append(line.strip())
    return {k: ''.join(v) for k, v in seqs.items()}


def write_fa(p, recs):
    with open(p, 'w') as fh:
        for n, s in recs:
            fh.write(f'>{n}\n')
            for i in range(0, len(s), 80):
                fh.write(s[i:i + 80] + '\n')


def merge(iv):
    out = []
    for a, b in sorted(iv):
        if out and a <= out[-1][1]:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return out


def main():
    inp, outp, mm, wd = sys.argv[1:5]
    seqs = read_fa(inp)
    accepted = []
    for name in sorted(seqs, key=lambda k: -len(seqs[k])):
        s = seqs[name]
        q = os.path.join(wd, 'q.fa')
        write_fa(q, [(name, s)])
        cov = []
        if accepted:
            r = os.path.join(wd, 'acc.fa')
            write_fa(r, accepted)
            paf = subprocess.run([mm, '-x', 'asm5', '-c', '-t', '8', r, q], capture_output=True,
                                 text=True, check=True).stdout
            for line in paf.splitlines():
                f = line.split('\t')
                if int(f[10]) >= MIN_BLOCK and int(f[9]) / int(f[10]) >= MIN_ID:
                    cov.append((int(f[2]), int(f[3])))
        # intra-contig: drop the later copy of a self-repeat (incl. circular end overlap)
        paf = subprocess.run([mm, '-x', 'asm5', '-c', '-D', '-P', '-t', '8', q, q], capture_output=True,
                             text=True, check=True).stdout
        for line in paf.splitlines():
            f = line.split('\t')
            qs, qe, ts, te = int(f[2]), int(f[3]), int(f[7]), int(f[8])
            if (qs, qe) == (ts, te) or int(f[10]) < MIN_BLOCK or int(f[9]) / int(f[10]) < MIN_ID:
                continue
            if qs > ts:
                cov.append((qs, qe))
        pos = 0
        for a, b in merge(cov) + [[len(s), len(s)]]:
            if a - pos >= MIN_KEEP:
                accepted.append((f'{name}:{pos}-{a}', s[pos:a]))
            pos = max(pos, b)
        sys.stderr.write(f'{name}\t{len(s)}\tkept={sum(len(x) for n, x in accepted if n.startswith(name + ":"))}\n')
    write_fa(outp, accepted)
    sys.stderr.write(f'total non-redundant = {sum(len(x) for _, x in accepted)} in {len(accepted)} pieces\n')


if __name__ == '__main__':
    main()
