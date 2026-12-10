#!/usr/bin/env python3
"""HiFi depth on hap1 v2: per-subgenome summary of 1-Mb windows and the dehydrin-array table.

Run from the repository root:
    python3 analysis/qc_subgenome_haplotype_v5/scripts/depth_summary.py
Reads results/depth/hifi_hap1{,.q20}.regions.bed.gz (mosdepth --by 1000000) and, if present,
results/depth/dehydrin_{regions,genes}{,.q20}.regions.bed.gz.
Windows shorter than 500 kb (chromosome ends) are excluded from window statistics.
"""
import gzip
import os
import statistics as st

D = "analysis/qc_subgenome_haplotype_v5/results/depth"


def read_bed(path):
    with gzip.open(path, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            yield f


def window_summary() -> None:
    out = [["mapq", "set", "n_windows", "median_depth", "mean_depth", "windows_lt_0.5x_median",
            "windows_gt_1.5x_median"]]
    for tag in ("", ".q20"):
        rows = [f for f in read_bed(f"{D}/hifi_hap1{tag}.regions.bed.gz")
                if f[0].startswith("Teff1H") and int(f[2]) - int(f[1]) >= 500_000]
        allv = [float(f[3]) for f in rows]
        med_all = st.median(allv)
        for sg in ("A", "B", "A+B"):
            v = [float(f[3]) for f in rows if sg == "A+B" or f[0].endswith(sg)]
            out.append(["0" if not tag else "20", sg, len(v), round(st.median(v), 2), round(st.mean(v), 2),
                        sum(x < 0.5 * med_all for x in v), sum(x > 1.5 * med_all for x in v)])
    with open(f"{D}/hifi_hap1_window_summary.tsv", "w") as fh:
        fh.write("# 1-Mb windows on the 20 hap1 v2 chromosomes (windows >= 500 kb); thresholds relative to the "
                 "A+B median of the same MAPQ setting\n")
        for r in out:
            fh.write("\t".join(map(str, r)) + "\n")
    for r in out:
        print(*r, sep="\t")


def dehydrin() -> None:
    p = f"{D}/dehydrin_regions.regions.bed.gz"
    if not os.path.exists(p):
        return
    out = [["region", "chrom", "start0", "end", "length_bp", "mean_depth_mapq0", "mean_depth_mapq20"]]
    for kind in ("regions", "genes"):
        q0 = list(read_bed(f"{D}/dehydrin_{kind}.regions.bed.gz"))
        q20 = {(f[0], f[1], f[2]): f[4] for f in read_bed(f"{D}/dehydrin_{kind}.q20.regions.bed.gz")}
        for f in q0:
            out.append([f[3], f[0], f[1], f[2], int(f[2]) - int(f[1]), f[4], q20[(f[0], f[1], f[2])]])
    with open(f"{D}/dehydrin_array_depth.tsv", "w") as fh:
        for r in out:
            fh.write("\t".join(map(str, r)) + "\n")
    for r in out:
        print(*r, sep="\t")


if __name__ == "__main__":
    window_summary()
    dehydrin()
