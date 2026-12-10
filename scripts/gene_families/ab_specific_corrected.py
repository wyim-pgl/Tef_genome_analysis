#!/usr/bin/env python3
"""A- vs B-specific orthogroup counts corrected by the full miniprot check.

Usage: ab_specific_corrected.py <absence_full_scored.tsv> <orthogroup_counts_annotated.tsv> <outdir>
Every own and Dabbi gene of every A-/B-specific OG was aligned (miniprot) to the other
subgenome's chromosomes of its own assembly. An OG is 'intact in Own/Dabbi' if any of
its genes has an intact hit (cov >= 0.9, no frameshift/stop). Corrections drop OGs with
an intact copy in either ('any') or both ('both') accessions. Binomial tests against 0.5
and against the genome-wide A gene share (0.51).
"""
import os
import sys

import pandas as pd
from scipy.stats import binomtest

scored, counts_p, od = sys.argv[1:4]
f = pd.read_csv(scored, sep="\t")
f["sg"] = f.category.str.slice(5, 6)
f["og"] = f.category.str.split(":").str[1]
f["acc"] = ["Own" if "Own" in s else "Dabbi" for s in f.query_set]
f["intact"] = f["class"] == "intact"
g = f.groupby(["sg", "og", "acc"]).intact.any().unstack().fillna(False).reset_index()
g["any"] = g.Own | g.Dabbi
g["both"] = g.Own & g.Dabbi
c = pd.read_csv(counts_p, sep="\t", index_col=0)
out = ["n_ecu", "n_oth", "n_zjn", "n_sbi", "n_sit", "n_osa"]
g["outgroup"] = g.og.map(lambda o: bool((c.loc[o, out] > 0).any()))
g["flagged"] = g.og.map(lambda o: c.loc[o, "n_flagged_own_genes"] > 0)
g.to_csv(os.path.join(od, "AB_specific_per_OG_miniprot.tsv"), sep="\t", index=False)
rows = []
for name, mask in (("all", g.sg.notna()), ("with_outgroup", g.outgroup),
                   ("tef_only", ~g.outgroup), ("no_flagged_gene", ~g.flagged)):
    for corr in ("none", "any", "both"):
        sub = g[mask] if corr == "none" else g[mask & ~g[corr]]
        a, b = int((sub.sg == "A").sum()), int((sub.sg == "B").sum())
        rows.append({"subset": name, "excluded_if_intact_in": corr, "A": a, "B": b,
                     "A_share": round(a / (a + b), 3),
                     "p_vs_0.5": binomtest(a, a + b, 0.5).pvalue,
                     "p_vs_0.51": binomtest(a, a + b, 0.51).pvalue})
t = pd.DataFrame(rows)
t.to_csv(os.path.join(od, "AB_specific_corrected.tsv"), sep="\t", index=False)
print(t.to_string(index=False))
