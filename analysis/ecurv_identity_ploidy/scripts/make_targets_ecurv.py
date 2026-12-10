#!/usr/bin/env python3
"""Top-N expressed E. curvula genes (median CPM over the 24 libraries) on the CERZOS
pseudochromosomes 1-7 only (the unplaced contigs carry duplicated copies, quarantine Q29.11).

Usage: make_targets_ecurv.py COUNTS GTF N OUTDIR
Writes OUTDIR/targets_genes.tsv and OUTDIR/targets_exons.bed (merged exons of all transcripts,
BED 0-based, overlaps between genes merged so that every base appears once).
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

CHROMS = {str(i) for i in range(1, 8)}


def merge(iv):
    iv = sorted(iv)
    out = []
    for s, e in iv:
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def main(counts, gtf, n, outdir):
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    cts = pd.read_csv(counts, sep="\t", index_col=0)
    if cts.shape[1] != 24:
        sys.exit(f"expected 24 libraries, got {cts.shape[1]}")
    cpm = cts / cts.sum() * 1e6
    exons, chrom_of = {}, {}
    with open(gtf) as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            f = ln.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "exon":
                continue
            g = re.search(r'gene_id "([^"]+)"', f[8]).group(1)
            exons.setdefault(g, []).append((int(f[3]) - 1, int(f[4])))
            chrom_of[g] = f[0]
    ok = [g for g in cpm.index if chrom_of.get(g) in CHROMS]
    med = cpm.loc[ok].median(axis=1).sort_values(ascending=False)
    top = list(med.index[: int(n)])
    rows, byc = [], {}
    for g in top:
        m = merge(exons[g])
        rows.append(dict(gene=g, chrom=chrom_of[g], exonic_bp=sum(e - s for s, e in m),
                         median_cpm=round(float(med[g]), 2)))
        byc.setdefault(chrom_of[g], []).extend(m)
    bed = []
    for c in sorted(byc, key=int):
        bed += [(c, s, e) for s, e in merge(byc[c])]
    pd.DataFrame(rows).to_csv(out / "targets_genes.tsv", sep="\t", index=False)
    pd.DataFrame(bed).to_csv(out / "targets_exons.bed", sep="\t", header=False, index=False)
    print(f"genes on chr1-7: {len(ok):,}; targets {len(top):,}; merged exonic bp "
          f"{sum(e - s for _, s, e in bed):,}; median CPM range {med[top].min():.1f}-{med[top].max():.1f}")


if __name__ == "__main__":
    main(*sys.argv[1:5])
