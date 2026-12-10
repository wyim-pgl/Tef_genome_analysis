#!/usr/bin/env python3
"""Summarise dehydrin_union.sbatch: union-of-exons array totals vs sum of per-gene counts (with / without -O),
normalised with the canonical 71-library size factors. Usage: dehydrin_union_summary.py <workdir> <out_tsv>"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import p37cur_lib as L  # noqa: E402

W = Path(sys.argv[1])
u = pd.read_csv(W / "recount/tef_unique.tsv", sep="\t", index_col=0).drop(columns="P37C_1_Rep3")
excl = set(open(W.parent / "v2_reruns_20261004/scripts/excluded_v2_genes.txt").read().split())
u = u.loc[~u.index.isin(excl)]
sf = pd.Series(L.size_factors(u.to_numpy()), index=u.columns)


def tab(name):
    t = pd.read_csv(W / f"dehydrin_union/{name}.tab", sep="\t", index_col=0)
    t.columns = [Path(c).stem for c in t.columns]
    return t / sf[t.columns]


arrays = {"chr6A_dhn": ["Teff1H6A_11870", "Teff1H6A_11900", "Teff1H6A_11910", "Teff1H6A_11920", "Teff1H6A_11930"],
          "chr6B_dhn": ["Teff1H6B_09880", "Teff1H6B_09890", "Teff1H6B_09900", "Teff1H6B_09910", "Teff1H6B_09920", "Teff1H6B_09930"]}
au, af, go, gn = tab("arrays_unique"), tab("arrays_fraction"), tab("genes_unique_O"), tab("genes_unique_noO")
canon = u / sf
rows = []
for a, genes in arrays.items():
    for gt in ("P37", "D", "P55"):
        for cond, suf in (("drought", ""), ("control", "C")):
            cols = [f"{gt}{suf}_3_Rep{r}" for r in (1, 2, 3)]
            rows.append(dict(array=a, genotype=gt, condition=cond,
                             canonical_sum_of_genes=canon.loc[genes, cols].sum().mean(),
                             sum_of_genes_noO=gn.loc[genes, cols].sum().mean(),
                             sum_of_genes_with_O_double_counted=go.loc[genes, cols].sum().mean(),
                             union_unique=au.loc[a, cols].mean(), union_fraction=af.loc[a, cols].mean()))
out = pd.DataFrame(rows)
out.to_csv(sys.argv[2], sep="\t", index=False, float_format="%.1f")
pd.set_option("display.width", 200)
print(out.round(0).to_string(index=False))
