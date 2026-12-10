#!/usr/bin/env python3
"""Per-gene CDS overlap with TE annotation for the tef proteomes used by OrthoFinder.

TEs = RepeatMasker hits of the archival PI-494237 EDTA library (common-library run,
genome_comparison_remaining_20260924/repeats) whose class starts with DNA, LTR, MITE, LINE,
SINE, RC, Helitron or Unknown (same rule as scripts/helixer/helixer_postprocess.py).
Simple/low-complexity/satellite/rRNA hits are not TEs. Only the transcript that OrthoFinder
used (gene_map.tsv) is measured. Chromosome names are reduced to '<n><A|B>' on both sides.
Stdlib only.

Usage: te_overlap.py --gene-map gene_map.tsv --sets EtefOwnA,EtefOwnB --annot HAP1.gtf \
           --fmt gtf --rm-out chr.fa.out --out te_overlap_own.tsv
Output columns: set gene transcript chrom cds_bp te_bp te_frac
"""
import argparse
import bisect
import gzip
import re
from collections import defaultdict

TE_PREFIXES = ("DNA", "LTR", "MITE", "LINE", "SINE", "RC", "Helitron", "Unknown")
CHR = re.compile(r"(\d+[AB])$")


def norm(c):
    m = CHR.search(c)
    return m.group(1) if m else c


def opn(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def merge(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def read_rm(path):
    te = defaultdict(list)
    with opn(path) as fh:
        for line in fh:
            f = line.split()
            if len(f) < 11 or not f[0].isdigit():
                continue
            if f[10].startswith(TE_PREFIXES):
                te[norm(f[4])].append((int(f[5]), int(f[6])))
    out = {}
    for c, iv in te.items():
        m = merge(iv)
        out[c] = ([s for s, _ in m], [e for _, e in m], m)
    return out


def overlap(te, chrom, cds):
    if chrom not in te:
        return 0
    starts, _, iv = te[chrom]
    tot = 0
    for s, e in cds:
        i = max(0, bisect.bisect_right(starts, e) - 1)
        j = i
        while j >= 0 and iv[j][1] >= s:  # walk left over merged, sorted, disjoint intervals
            j -= 1
        for a, b in iv[j + 1:i + 1]:
            lo, hi = max(a, s), min(b, e)
            if hi >= lo:
                tot += hi - lo + 1
    return tot


def read_cds(path, fmt, wanted):
    cds = defaultdict(list)
    chrom = {}
    with opn(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) != 9 or f[2] != "CDS":
                continue
            if fmt == "gtf":
                m = re.search(r'transcript_id "([^"]+)"', f[8])
                tid = m.group(1) if m else None
            else:
                m = re.search(r"Parent=(?:transcript:)?([^;]+)", f[8])
                tid = m.group(1) if m else None
            if tid in wanted:
                cds[tid].append((int(f[3]), int(f[4])))
                chrom[tid] = norm(f[0])
    return cds, chrom


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gene-map", required=True)
    ap.add_argument("--sets", required=True)
    ap.add_argument("--annot", required=True)
    ap.add_argument("--fmt", choices=["gtf", "gff3"], required=True)
    ap.add_argument("--rm-out", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    sets = set(a.sets.split(","))
    rows = []
    with open(a.gene_map) as fh:
        next(fh)
        for line in fh:
            s, g, t, c, _ = line.rstrip("\n").split("\t")
            if s in sets:
                rows.append((s, g, t))
    wanted = {t for _, _, t in rows}
    cds, chrom = read_cds(a.annot, a.fmt, wanted)
    te = read_rm(a.rm_out)
    missing = 0
    with open(a.out, "w") as out:
        out.write("set\tgene\ttranscript\tchrom\tcds_bp\tte_bp\tte_frac\n")
        for s, g, t in rows:
            if t not in cds:
                missing += 1
                out.write(f"{s}\t{g}\t{t}\tNA\t0\t0\tNA\n")
                continue
            m = merge(cds[t])
            bp = sum(e - s0 + 1 for s0, e in m)
            ov = overlap(te, chrom[t], m)
            out.write(f"{s}\t{g}\t{t}\t{chrom[t]}\t{bp}\t{ov}\t{ov / bp:.4f}\n")
    print(f"{a.out}: {len(rows)} genes, {missing} without CDS records")
    if missing > 0.01 * len(rows):
        raise SystemExit("more than 1% of transcripts lack CDS records - check ID parsing")


if __name__ == "__main__":
    main()
