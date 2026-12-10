#!/usr/bin/env python3
"""Q3b: drought-family copy number and tandem copies in own hap1 (P37), Dabbi and curvula.

Usage: copy_number.py <tandem_dir> <out_dir>
Families: Pfam panel (build_tandem.py, hmmsearch --cut_ga). Tandem: same family within 10 genes (arr_fam10)
or 50 kb (arr_fam50k). Null for own vs X: exact binomial with p0 = own / (own + X) over ALL orthogroup-assigned
genes (genome-wide annotation-size ratio), so that a family differs only if it departs from the
genome-wide ratio. Descriptive: GETA / MAKER / CERZOS annotations differ.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import p37cur_lib as L  # noqa: E402

TAN, OUT = Path(sys.argv[1]), Path(sys.argv[2])
OUT.mkdir(parents=True, exist_ok=True)
genes = pd.read_csv(TAN / "genes.tsv.gz", sep="\t", dtype=str).fillna("")
fam = pd.read_csv(TAN / "families.tsv.gz", sep="\t", dtype=str).fillna("")
tot = genes[genes.og != ""].groupby("genome").size()
tot_tandem = genes[genes.arr_og10 != ""].groupby("genome").size()
rows = []
for f, x in fam.groupby("family"):
    r = {"family": f}
    for gn in ("own", "dabbi", "curvula"):
        y = x[x.genome == gn]
        r[f"{gn}_genes"] = len(y)
        if gn != "curvula":
            r[f"{gn}_A"] = int((y["sub"] == "A").sum())
            r[f"{gn}_B"] = int((y["sub"] == "B").sum())
        for c in ("arr_fam10", "arr_fam50k"):
            r[f"{gn}_tandem_{c}"] = int((y[c] != "").sum())
        r[f"{gn}_arrays_fam10"] = y.loc[y.arr_fam10 != "", "arr_fam10"].nunique()
        r[f"{gn}_max_array_fam10"] = int(y.loc[y.arr_fam10 != ""].groupby("arr_fam10").size().max()) if (y.arr_fam10 != "").any() else 0
    for other in ("dabbi", "curvula"):
        p0 = tot["own"] / (tot["own"] + tot[other])
        n = r["own_genes"] + r[f"{other}_genes"]
        r[f"own_vs_{other}_ratio_norm"] = (r["own_genes"] / tot["own"]) / max(r[f"{other}_genes"] / tot[other], 1e-9)
        r[f"own_vs_{other}_p"] = binomtest(r["own_genes"], n, p0).pvalue if n else np.nan
        # tandem copies: same binomial on tandem-family genes, null = genome-wide tandem ratio (arr_og10)
        p0t = tot_tandem["own"] / (tot_tandem["own"] + tot_tandem[other])
        nt = r["own_tandem_arr_fam10"] + r[f"{other}_tandem_arr_fam10"]
        r[f"own_vs_{other}_tandem_p"] = binomtest(r["own_tandem_arr_fam10"], nt, p0t).pvalue if nt else np.nan
    rows.append(r)
d = pd.DataFrame(rows)
for other in ("dabbi", "curvula"):
    for c in (f"own_vs_{other}_p", f"own_vs_{other}_tandem_p"):
        d[c.replace("_p", "_padj")] = L.bh(d[c])
d.to_csv(OUT / "q3b_family_copy_number.tsv", sep="\t", index=False, float_format="%.4g")
with open(OUT / "q3b_report.txt", "w") as fh:
    print("genome-wide OG genes:", tot.to_dict(), "tandem (arr_og10):", tot_tandem.to_dict(), file=fh)
    cols = ["family", "own_genes", "own_A", "own_B", "dabbi_genes", "curvula_genes", "own_tandem_arr_fam10",
            "dabbi_tandem_arr_fam10", "curvula_tandem_arr_fam10", "own_max_array_fam10", "own_vs_dabbi_ratio_norm",
            "own_vs_dabbi_padj", "own_vs_dabbi_tandem_padj", "own_vs_curvula_ratio_norm", "own_vs_curvula_padj", "own_vs_curvula_tandem_padj"]
    print(d[cols].round(3).to_string(index=False), file=fh)
print(open(OUT / "q3b_report.txt").read())
