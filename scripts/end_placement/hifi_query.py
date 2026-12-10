#!/usr/bin/env python3
"""HiFi read evidence for each region (one BAM = one assembly).

Usage: hifi_query.py --bam B --fasta F --regions regions.tsv --asm h1|h2|db --out-prefix P

Writes
  P.tel.tsv       exact telomere-repeat arrays inside each tel_array window (+/-10 kb)
  P.span.tsv      spanning test for tel arrays, AGP junction gaps, Dabbi N-run gaps in candidate
                  zones and controls: primary, MAPQ>=20, >= --anchor bp aligned on each side
  P.depth.tsv     mean primary MAPQ>=20 depth per region
  P.boundary.tsv  for term_comp / ctl_comp: reads ending at a component boundary with a >= 1 kb
                  clip toward the gap; where their other (SA, MAPQ>=20) segments map
  P.sa.tsv        all reads in a component with an SA segment (MAPQ>=20) on another sequence or
                  > 1 Mb away, by destination 1-Mb bin
"""
import argparse
import csv
import os
import re
import subprocess
from collections import Counter, defaultdict

SAM = os.environ.get('SAMTOOLS', 'samtools')
CIG = re.compile(r'(\d+)([MIDNSHP=X])')
TEL = re.compile(r'(?:TTTAGGG){3,}|(?:CCCTAAA){3,}')


def run(cmd):
    return subprocess.run(cmd, check=True, capture_output=True, text=True).stdout


def fetch(fasta, seq, s0, e0):
    out = run([SAM, 'faidx', fasta, f'{seq}:{s0 + 1}-{e0}'])
    return ''.join(out.split('\n')[1:]).upper()


def aln(fields):
    """(ref_start0, ref_end0, left_clip, right_clip) of a SAM record."""
    ops = CIG.findall(fields[5])
    rl = sum(int(n) for n, op in ops if op in 'MDN=X')
    lc = int(ops[0][0]) if ops and ops[0][1] in 'SH' else 0
    rc = int(ops[-1][0]) if ops and ops[-1][1] in 'SH' else 0
    s0 = int(fields[3]) - 1
    return s0, s0 + rl, lc, rc


def sa_entries(fields):
    for f in fields[11:]:
        if f.startswith('SA:Z:'):
            for e in f[5:].strip(';').split(';'):
                rname, pos, strand, cigar, mapq, nm = e.split(',')
                yield rname, int(pos) - 1, strand, int(mapq)


def records(bam, seq, s0, e0, flt='0x904'):
    out = run([SAM, 'view', '-F', flt, '-q', '20', bam, f'{seq}:{s0 + 1}-{e0}'])
    for line in out.splitlines():
        yield line.split('\t')


def find_tel_runs(sq, offset, min_bp=500, merge=300):
    """Telomere-repeat runs (>=3 tandem units) merged when same orientation and <= merge bp apart."""
    runs = []
    for m in TEL.finditer(sq):
        o = 'TTTAGGG' if m.group(0).startswith('TTTAGGG') else 'CCCTAAA'
        a, b = offset + m.start(), offset + m.end()
        if runs and a - runs[-1][1] <= merge and runs[-1][2] == o:
            runs[-1][1] = b
            runs[-1][3] += m.end() - m.start()
        else:
            runs.append([a, b, o, m.end() - m.start()])
    return [r for r in runs if r[3] >= min_bp]


def tel_arrays(fasta, seq, s0, e0):
    lo = max(0, s0 - 10_000)
    return find_tel_runs(fetch(fasta, seq, lo, e0 + 10_000), lo)


def span(bam, seq, s0, e0, anchor):
    n_span = n_left_end = n_right_end = 0
    for f in records(bam, seq, max(0, s0 - anchor), e0 + anchor):
        if int(f[1]) & 0x800:
            continue
        rs, re_, lc, rc = aln(f)
        if rs <= s0 - anchor and re_ >= e0 + anchor:
            n_span += 1
        elif rs <= s0 - anchor and s0 - 2000 <= re_ <= e0 + 2000:
            n_left_end += 1           # anchored on the left, alignment stops at the interval
        elif re_ >= e0 + anchor and s0 - 2000 <= rs <= e0 + 2000:
            n_right_end += 1
    return n_span, n_left_end, n_right_end


def depth(bam, seq, s0, e0):
    out = run([SAM, 'depth', '-a', '-Q', '20', '-G', '0x904', '-r', f'{seq}:{s0 + 1}-{e0}', bam])
    vals = [int(l.split('\t')[2]) for l in out.splitlines()]
    return sum(vals) / len(vals) if vals else 0.0


def n_runs(fasta, seq, s0, e0):
    sq = fetch(fasta, seq, s0, e0)
    return [(s0 + m.start(), s0 + m.end()) for m in re.finditer(r'N{50,}', sq)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--bam', required=True)
    ap.add_argument('--fasta', required=True)
    ap.add_argument('--regions', required=True)
    ap.add_argument('--asm', required=True)
    ap.add_argument('--fai', required=True)
    ap.add_argument('--out-prefix', required=True)
    ap.add_argument('--anchor', type=int, default=5000)
    a = ap.parse_args()
    lengths = {l.split('\t')[0]: int(l.split('\t')[1]) for l in open(a.fai)}
    regs = [r for r in csv.DictReader(open(a.regions), delimiter='\t') if r['asm'] == a.asm]

    tel_out = open(a.out_prefix + '.tel.tsv', 'w')
    tel_out.write('region_id\tseq\tarray_start\tarray_end\torient\ttel_bp\n')
    span_out = open(a.out_prefix + '.span.tsv', 'w')
    span_out.write('region_id\tkind\tseq\tstart\tend\tspanning\tleft_anchored_stop\tright_anchored_stop\n')
    dep_out = open(a.out_prefix + '.depth.tsv', 'w')
    dep_out.write('region_id\tkind\tseq\tstart\tend\tmean_depth\n')
    bnd_out = open(a.out_prefix + '.boundary.tsv', 'w')
    bnd_out.write('region_id\tkind\tside\tboundary\tn_clipped_reads\tsa_same_neighbourhood\tsa_destinations\n')
    sa_out = open(a.out_prefix + '.sa.tsv', 'w')
    sa_out.write('region_id\tkind\tn_reads\tn_reads_distant_sa\tdest_seq\tdest_mb\tn\n')

    for r in regs:
        rid, kind, seq = r['region_id'], r['kind'], r['seq']
        s0, e0 = int(r['start']), int(r['end'])
        if kind == 'tel_array':
            arrays = tel_arrays(a.fasta, seq, s0, e0)
            for j, (x, y, o, bp) in enumerate(arrays):
                tel_out.write(f'{rid}\t{seq}\t{x}\t{y}\t{o}\t{bp}\n')
                sp = span(a.bam, seq, x, y, a.anchor)
                span_out.write(f'{rid}_a{j}\ttel_array\t{seq}\t{x}\t{y}\t' + '\t'.join(map(str, sp)) + '\n')
            if a.asm == 'db':   # Dabbi has no AGP here: test N-run gaps in the candidate zone
                L = lengths[seq]
                zs, ze = (0, max(e0, 150_000)) if s0 < L / 2 else (min(s0, L - 300_000), L)
                for j, (x, y) in enumerate(n_runs(a.fasta, seq, zs, ze)):
                    sp = span(a.bam, seq, x, y, a.anchor)
                    span_out.write(f'{r["candidate"]}_gap{j}\tjunction\t{seq}\t{x}\t{y}\t' + '\t'.join(map(str, sp)) + '\n')
            continue
        if kind in ('junction', 'ctl_gap', 'ctl_point'):
            sp = span(a.bam, seq, s0, e0, a.anchor)
            span_out.write(f'{rid}\t{kind}\t{seq}\t{s0}\t{e0}\t' + '\t'.join(map(str, sp)) + '\n')
            if kind == 'ctl_point':
                dep_out.write(f'{rid}\t{kind}\t{seq}\t{s0 - 25000}\t{e0 + 25000}\t{depth(a.bam, seq, s0 - 25000, e0 + 25000):.2f}\n')
            continue
        # component-like regions
        dep_out.write(f'{rid}\t{kind}\t{seq}\t{s0}\t{e0}\t{depth(a.bam, seq, s0, e0):.2f}\n')
        reads = set()
        distant = defaultdict(set)
        clipped = {'L': [], 'R': []}
        for f in records(a.bam, seq, s0, e0):
            rs, re_, lc, rc = aln(f)
            if re_ <= s0 or rs >= e0:
                continue
            reads.add(f[0])
            sas = [(n, p, m) for n, p, st, m in sa_entries(f) if m >= 20]
            for n, p, m in sas:
                if n != seq or p < s0 - 1_000_000 or p > e0 + 1_000_000:
                    distant[(n, p // 1_000_000)].add(f[0])
            if kind in ('term_comp', 'ctl_comp'):
                if s0 - 500 <= rs <= s0 + 2000 and lc >= 1000:
                    clipped['L'].append(sas)
                if e0 - 2000 <= re_ <= e0 + 500 and rc >= 1000:
                    clipped['R'].append(sas)
        dreads = set().union(*distant.values()) if distant else set()
        if not distant:
            sa_out.write(f'{rid}\t{kind}\t{len(reads)}\t0\t-\t-\t0\n')
        for (n, mb), q in sorted(distant.items(), key=lambda kv: -len(kv[1])):
            sa_out.write(f'{rid}\t{kind}\t{len(reads)}\t{len(dreads)}\t{n}\t{mb}\t{len(q)}\n')
        if kind in ('term_comp', 'ctl_comp'):
            for side, b in (('L', s0), ('R', e0)):
                dest = Counter()
                near = 0
                for sas in clipped[side]:
                    for n, p, m in sas:
                        if n == seq and abs(p - b) <= 1_000_000:
                            near += 1
                        else:
                            dest[f'{n}:{p // 100_000 / 10:.1f}Mb'] += 1
                top = ','.join(f'{k}({v})' for k, v in dest.most_common(5)) or '-'
                bnd_out.write(f'{rid}\t{kind}\t{side}\t{b}\t{len(clipped[side])}\t{near}\t{top}\n')
    for fh in (tel_out, span_out, dep_out, bnd_out, sa_out):
        fh.close()


if __name__ == '__main__':
    main()
