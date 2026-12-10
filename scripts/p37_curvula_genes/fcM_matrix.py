#!/usr/bin/env python3
"""Build gene x library matrices from the -M --fraction recount and check them against the canonical unique counts.

Usage: fcM_matrix.py <workdir>   (workdir = ~/scratch/data/Teff/p37_curvula_genes_20261027)
Writes recount/{tef,curvula}_{fraction,unique}.tsv and recount/matrix_report.txt.
The unique matrices are the canonical ones (hap1_quant/teff_hap1_counts_s0.tsv, ecurv_quant/ecurv_counts_s0.tsv),
copied with columns in the same order, so both DE refits read identical layouts.
"""
import sys
from pathlib import Path

import pandas as pd

W = Path(sys.argv[1])
T = W.parent
out = W / "recount"
out.mkdir(exist_ok=True)
rep = open(out / "matrix_report.txt", "w")
for sp, uniq_path, samples in (("tef", T / "hap1_quant/teff_hap1_counts_s0.tsv", T / "hap1_quant/samples.txt"),
                               ("curvula", T / "ecurv_quant/ecurv_counts_s0.tsv", T / "ecurv_quant/samples.txt")):
    libs = [s.strip() for s in open(samples) if s.strip()]
    uniq = pd.read_csv(uniq_path, sep="\t", index_col=0)
    cols = {}
    summ = {}
    for s in libs:
        d = pd.read_csv(W / f"fcM/{s}.M.txt", sep="\t", comment="#", index_col=0)
        cols[s] = d.iloc[:, -1]
        sm = pd.read_csv(W / f"fcM/{s}.M.txt.summary", sep="\t", index_col=0).iloc[:, 0]
        su = pd.read_csv(T / ("hap1_quant" if sp == "tef" else "ecurv_quant") / f"counts/{s}.s0.txt.summary", sep="\t", index_col=0).iloc[:, 0]
        summ[s] = dict(unique_assigned=su["Assigned"], unique_unassigned_multimapping=su["Unassigned_MultiMapping"],
                       frac_assigned=sm["Assigned"])
    frac = pd.DataFrame(cols)
    frac.index.name = "gene_id"
    uniq = uniq[libs]
    assert set(uniq.index) == set(frac.index), "gene sets differ"
    frac = frac.loc[uniq.index]
    # fraction counts must be >= unique counts gene by gene (unique fragments are counted identically)
    viol = (frac + 1e-6 < uniq).to_numpy().sum()
    sm = pd.DataFrame(summ).T
    sm["multimap_share_of_assignable"] = sm.unique_unassigned_multimapping / (sm.unique_assigned + sm.unique_unassigned_multimapping)
    print(f"{sp}: {len(libs)} libraries, {len(frac)} genes; cells with fraction < unique: {viol}", file=rep)
    print(f"{sp}: library Unassigned_MultiMapping share of (Assigned + MultiMapping), median {sm.multimap_share_of_assignable.median():.4f} "
          f"range {sm.multimap_share_of_assignable.min():.4f}-{sm.multimap_share_of_assignable.max():.4f}", file=rep)
    print(f"{sp}: total fraction / unique assigned, median {(frac.sum() / uniq.sum()).median():.4f}", file=rep)
    sm.to_csv(out / f"{sp}_library_summary.tsv", sep="\t")
    frac.round(3).to_csv(out / f"{sp}_fraction.tsv", sep="\t")
    uniq.to_csv(out / f"{sp}_unique.tsv", sep="\t")
rep.close()
print(open(out / "matrix_report.txt").read())
