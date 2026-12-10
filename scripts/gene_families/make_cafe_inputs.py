#!/usr/bin/env python3
"""CAFE5 inputs for three designs from orthogroup_counts_annotated.tsv + the rooted
species tree (chronos ultrametric tree is made separately by make_ultrametric.R).

Designs (tips):
  own_AB     EtefOwnA, EtefOwnB + 6 PLAZA      (A and B as separate tips)
  dabbi_AB   EtefDabbiA, EtefDabbiB + 6 PLAZA  (independent annotation replicate)
  own_merged Etef (= own A + own B) + 6 PLAZA  (polyploid-merged sensitivity)
Gate (opuntia lesson / lab wiki CAFE5 entry): families with max-min copy number >= 70
are excluded and listed; all-zero rows dropped. The ungated own_AB table is the
pangenome-mirror input.
Usage: make_cafe_inputs.py <orthogroup_counts_annotated.tsv> <outdir>
"""
import os
import sys

import pandas as pd

OUT = ["ecu", "oth", "zjn", "sbi", "sit", "osa"]
c = pd.read_csv(sys.argv[1], sep="\t", index_col=0)
c = c[[x for x in c.columns if x.startswith("n_")]]
c.columns = [x[2:] for x in c.columns]
od = sys.argv[2]
os.makedirs(od, exist_ok=True)
designs = {
    "own_AB": c[["EtefOwnA", "EtefOwnB"] + OUT],
    "dabbi_AB": c[["EtefDabbiA", "EtefDabbiB"] + OUT],
    "own_merged": pd.concat([(c.EtefOwnA + c.EtefOwnB).rename("Etef"), c[OUT]], axis=1),
}


def write(df, path):
    with open(path, "w") as fh:
        fh.write("Desc\tFamily ID\t" + "\t".join(df.columns) + "\n")
        for og, r in df.iterrows():
            fh.write("(null)\t" + og + "\t" + "\t".join(str(int(x)) for x in r) + "\n")


for name, df in designs.items():
    df = df[df.sum(axis=1) > 0]
    diff = df.max(axis=1) - df.min(axis=1)
    keep = diff < 70
    write(df[keep], os.path.join(od, f"{name}.gated.tsv"))
    df[~keep].assign(max_minus_min=diff[~keep]).to_csv(
        os.path.join(od, f"{name}.gate70_excluded.tsv"), sep="\t")
    if name == "own_AB":
        write(df, os.path.join(od, "own_AB.ungated_mirror.tsv"))
    print(name, "families", len(df), "kept", int(keep.sum()), "excluded", int((~keep).sum()))
