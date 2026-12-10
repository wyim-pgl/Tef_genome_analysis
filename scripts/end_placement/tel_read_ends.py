#!/usr/bin/env python3
"""Do reads that run into a telomere array continue into other sequence?

For every telomere array in <prefix>.tel.tsv (from hifi_query.py) and each side, take primary
MAPQ>=20 reads anchored >= 2 kb on that side whose alignment reaches the array. For each read,
the unaligned (soft-clipped) part beyond the array is examined: a read that ends inside the
array, or whose far clip is itself telomeric repeat, is consistent with a chromosome end; a far
clip >= 1 kb that is mostly non-telomeric means the molecule continues into other sequence
(SA targets reported).

Usage: tel_read_ends.py --bam B --tel P.tel.tsv --out O.tsv
"""
import argparse
import csv
import os
import re
import subprocess
from collections import Counter

SAM = os.environ.get('SAMTOOLS', 'samtools')
CIG = re.compile(r'(\d+)([MIDNSHP=X])')


def tel_frac(seq):
    if not seq:
        return 0.0
    n = seq.count('TTTAGGG') + seq.count('CCCTAAA')
    return 7 * n / len(seq)


def classify_read(fields, a_start, a_end, side, anchor=2000, min_clip=1000):
    """side 'L' = anchored left of the array (far side is right). Returns None if not anchored,
    else (far_clip_len, far_clip_seq, aligned_beyond_array)."""
    ops = CIG.findall(fields[5])
    rl = sum(int(n) for n, op in ops if op in 'MDN=X')
    s0 = int(fields[3]) - 1
    e0 = s0 + rl
    seq = fields[9]
    lc = int(ops[0][0]) if ops[0][1] == 'S' else 0
    rc = int(ops[-1][0]) if ops[-1][1] == 'S' else 0
    if side == 'L':
        if s0 > a_start - anchor or e0 < a_start + 200:
            return None
        return rc, seq[len(seq) - rc:] if rc else '', e0 > a_end
    if e0 < a_end + anchor or s0 > a_end - 200:
        return None
    return lc, seq[:lc], s0 < a_start


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--bam', required=True)
    ap.add_argument('--tel', required=True)
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    out = open(a.out, 'w')
    out.write('region_id\tarray_start\tarray_end\torient\tside\tanchored_reads\tbeyond_array\t'
              'far_clip_ge1kb\tfar_clip_nontelomeric\tsa_of_nontelomeric\n')
    for r in csv.DictReader(open(a.tel), delimiter='\t'):
        x, y = int(r['array_start']), int(r['array_end'])
        lines = subprocess.run([SAM, 'view', '-F', '0x904', '-q', '20', a.bam,
                                f"{r['seq']}:{max(1, x - 20000)}-{y + 20000}"],
                               check=True, capture_output=True, text=True).stdout.splitlines()
        for side in ('L', 'R'):
            n = beyond = clip = nontel = 0
            sa = Counter()
            for line in lines:
                f = line.split('\t')
                res = classify_read(f, x, y, side)
                if res is None:
                    continue
                n += 1
                cl, cseq, bey = res
                beyond += int(bey)
                if cl >= 1000:
                    clip += 1
                    if tel_frac(cseq) < 0.5:
                        nontel += 1
                        for t in f[11:]:
                            if t.startswith('SA:Z:'):
                                for e in t[5:].strip(';').split(';'):
                                    p = e.split(',')
                                    sa[f'{p[0]}:{int(p[1]) // 100000 / 10:.1f}Mb(q{p[4]})'] += 1
            top = ','.join(f'{k}x{v}' for k, v in sa.most_common(4)) or '-'
            out.write(f"{r['region_id']}\t{x}\t{y}\t{r['orient']}\t{side}\t{n}\t{beyond}\t{clip}\t{nontel}\t{top}\n")
    out.close()


if __name__ == '__main__':
    main()
