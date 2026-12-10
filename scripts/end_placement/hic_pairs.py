#!/usr/bin/env python3
"""Stream name-grouped SAM (bwa mem -5SP output order) to a compact pairs table.

One line per read pair whose two primary alignments are both mapped:
  chr1 pos1 mapq1 chr2 pos2 mapq2
pos = 0-based mapped 5' position (forward: aligned left end; reverse: aligned right end,
reference-consuming M/D/N/=/X), the same definition as the hic_qc pilot.
Counts go to stderr. No deduplication here (done at query time on exact coordinates).
"""
import re
import sys

CIG = re.compile(r'(\d+)([MIDNSHP=X])')


def ref_len(cigar):
    return sum(int(n) for n, op in CIG.findall(cigar) if op in 'MDN=X')


def five_prime(flag, pos, cigar):
    left = pos - 1
    return left + ref_len(cigar) - 1 if flag & 16 else left


def emit(group, out, stats):
    r1 = r2 = None
    for f in group:
        flag = int(f[1])
        if flag & 0x900:
            continue
        if flag & 0x40:
            r1 = f
        elif flag & 0x80:
            r2 = f
    stats['pairs'] += 1
    if r1 is None or r2 is None or int(r1[1]) & 4 or int(r2[1]) & 4:
        stats['not_both_mapped'] += 1
        return
    p1 = five_prime(int(r1[1]), int(r1[3]), r1[5])
    p2 = five_prime(int(r2[1]), int(r2[3]), r2[5])
    out.write(f'{r1[2]}\t{p1}\t{r1[4]}\t{r2[2]}\t{p2}\t{r2[4]}\n')
    stats['written'] += 1


def main():
    stats = dict(pairs=0, not_both_mapped=0, written=0)
    out = sys.stdout
    group, name = [], None
    for line in sys.stdin:
        if line.startswith('@'):
            continue
        f = line.split('\t', 6)
        if f[0] != name:
            if group:
                emit(group, out, stats)
            group, name = [], f[0]
        group.append(f)
    if group:
        emit(group, out, stats)
    sys.stderr.write(' '.join(f'{k}={v}' for k, v in stats.items()) + '\n')


if __name__ == '__main__':
    main()
