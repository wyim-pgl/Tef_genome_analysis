#!/usr/bin/env python3
"""Reference-bias check on sorted BAMs (PLAN.md Q3c): per gene, uniquely mapped read-1 count, multi-mapped
read-1 count (NH > 1, primary alignment only), and mean edit distance (NM) of uniquely mapped read-1.

Usage: refbias_nm.py <sorted.bam> <genes.tsv.gz> <out.tsv>
Genes: own hap1 genes (chrom names in the BAM are 'HAP1_' + chrom).
"""
import sys

import pandas as pd
import pysam

bam = pysam.AlignmentFile(sys.argv[1])
g = pd.read_csv(sys.argv[2], sep="\t", dtype=str).fillna("")
g = g[g.genome == "own"]
refs = set(bam.references)
rows = []
for gene, chrom, st, en, arr in zip(g.gene, g.chrom, g.start.astype(int), g.end.astype(int), g.arr_og10):
    ref = "HAP1_" + chrom if "HAP1_" + chrom in refs else chrom
    if ref not in refs:
        continue
    nu = nm = nmsum = 0
    mm = 0
    for r in bam.fetch(ref, st, en):
        if r.is_secondary or r.is_supplementary or r.is_unmapped or not r.is_read1:
            continue
        if r.reference_start < st:  # count each fragment once per gene; ignore reads starting upstream
            continue
        nh = r.get_tag("NH") if r.has_tag("NH") else 1
        if nh > 1:
            mm += 1
        else:
            nu += 1
            nmsum += r.get_tag("nM") if r.has_tag("nM") else (r.get_tag("NM") if r.has_tag("NM") else 0)
    rows.append((gene, arr != "", nu, mm, nmsum / nu if nu else float("nan")))
pd.DataFrame(rows, columns=["gene", "in_array", "unique_r1", "multi_r1", "mean_nM_unique"]).to_csv(sys.argv[3], sep="\t", index=False)
