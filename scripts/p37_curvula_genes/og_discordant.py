#!/usr/bin/env python3
"""Q3a follow-up: in the orthogroup framework, are P37-shared genes more often tandem than D- (or P55-) shared genes?

Paired on genes: among hap1 genes tested in both genotypes, compare the tandem rate of genes shared with curvula
in P37 but not in the other genotype versus shared in the other genotype but not P37 (Fisher exact; CMH over
P37 baseMean deciles). Usage: og_discordant.py <shared_dir>
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

sys.path.insert(0, str(Path(__file__).resolve().parent))
import p37cur_lib as L  # noqa: E402

S = Path(sys.argv[1])
d = {g: pd.read_csv(S / f"q3a_og_framework_{g}_T3.tsv.gz", sep="\t").set_index("gene") for g in L.GENOTYPES}
rows = []
for o in ("D", "P55"):
    j = d["P37"][["baseMean", "shared", "arr_og10", "arr_og50k"]].join(d[o][["shared"]], rsuffix="_o", how="inner")
    dec = L.decile(j.baseMean.to_numpy())
    a_side = j.shared & ~j.shared_o
    b_side = j.shared_o & ~j.shared
    for c in ("arr_og10", "arr_og50k"):
        y = j[c].fillna("").ne("").to_numpy()
        a1, a0 = int((a_side & y).sum()), int((a_side & ~y).sum())
        b1, b0 = int((b_side & y).sum()), int((b_side & ~y).sum())
        orr, p = fisher_exact([[a1, a0], [b1, b0]])
        tabs = [(int((a_side & y & (dec == s)).sum()), int((a_side & ~y & (dec == s)).sum()),
                 int((b_side & y & (dec == s)).sum()), int((b_side & ~y & (dec == s)).sum())) for s in range(10)]
        omh, pmh = L.cmh(tabs)
        o_, lo, hi = L.odds_ratio_ci(a1, a0, b1, b0)
        rows.append(dict(contrast=f"P37_not_{o} vs {o}_not_P37", array_def=c, P37side=a1 + a0, P37side_tandem=a1,
                         otherside=b1 + b0, otherside_tandem=b1, rate_P37side=a1 / max(a1 + a0, 1),
                         rate_otherside=b1 / max(b1 + b0, 1), OR=orr, OR_lo=lo, OR_hi=hi, p_fisher=p, OR_MH=omh, p_CMH=pmh))
out = pd.DataFrame(rows)
out.to_csv(S / "q3a_og_discordant.tsv", sep="\t", index=False, float_format="%.4g")
print(out.round(4).to_string(index=False))

# ---- per-family view in the orthogroup framework (all hap1 family members, not only syntenic triplets)
if len(sys.argv) > 2:
    fam = pd.read_csv(Path(sys.argv[2]) / "families.tsv.gz", sep="\t")
    fam = fam[fam.genome == "own"]
    tri = pd.read_csv(S / "triplet_table.tsv.gz", sep="\t", usecols=["teffA", "teffB"])
    in_tri = set(tri.teffA) | set(tri.teffB)
    rows = []
    allg = d["P37"].index
    for f, x in fam.groupby("family"):
        mem = set(x.gene)
        r = dict(family=f, hap1_genes=len(mem), in_triplets=len(mem & in_tri))
        for g in L.GENOTYPES:
            y = d[g][d[g].index.isin(mem)]
            r[f"{g}_tested"] = len(y)
            r[f"{g}_sig"] = int(y.sig.sum())
            r[f"{g}_shared"] = int(y.shared.sum())
            r[f"{g}_shared_up"] = int((y.shared & (y.lfc_T3 > 0)).sum())
            r[f"{g}_shared_tandem"] = int((y.shared & y.arr_og10.fillna("").ne("")).sum())
        j = d["P37"][["shared"]].join(d["D"][["shared"]], rsuffix="_D", how="inner")
        j = j[j.index.isin(mem)]
        r["P37_not_D"] = int((j.shared & ~j.shared_D).sum())
        r["D_not_P37"] = int((j.shared_D & ~j.shared).sum())
        rows.append(r)
    ft = pd.DataFrame(rows)
    ft.to_csv(S / "q2_family_og_framework.tsv", sep="\t", index=False)
    print(ft.to_string(index=False))
