#!/usr/bin/env python3
"""Collapse tandem-array members into one expression unit (sum of counts), for array-level DE.

Usage: array_matrix.py <workdir> <array_column>   (array_column: arr_og10 | arr_og50k)
Reads recount/{tef,curvula}_{unique,fraction}.tsv and tandem/genes.tsv.gz;
writes recount/{tef,curvula}_{unique,fraction}_collapsed_<array_column>.tsv
(singletons keep their gene id; arrays get the array id).
"""
import sys
from pathlib import Path

import pandas as pd

W = Path(sys.argv[1])
col = sys.argv[2]
genes = pd.read_csv(W / "tandem/genes.tsv.gz", sep="\t", dtype=str).fillna("")
excl = set(open(W.parent / "v2_reruns_20261004/scripts/excluded_v2_genes.txt").read().split())
for sp, gn in (("tef", "own"), ("curvula", "curvula")):
    amap = genes[(genes.genome == gn) & (genes[col] != "")].set_index("gene")[col].to_dict()
    for kind in ("unique", "fraction"):
        m = pd.read_csv(W / f"recount/{sp}_{kind}.tsv", sep="\t", index_col=0)
        m = m.loc[~m.index.isin(excl)]
        unit = [amap.get(g, g) for g in m.index]
        c = m.groupby(unit, sort=False).sum()
        c.index.name = "gene_id"
        c.to_csv(W / f"recount/{sp}_{kind}_collapsed_{col}.tsv", sep="\t", float_format="%.3f")
        print(sp, kind, col, "genes", len(m), "-> units", len(c), "arrays", sum(1 for u in c.index if u in set(amap.values())))
