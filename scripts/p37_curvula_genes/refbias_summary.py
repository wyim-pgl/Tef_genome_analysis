#!/usr/bin/env python3
"""Summarise refbias_nm.py outputs: does mapping D / P55 RNA to the P37 hap1 reference cost more at tandem-array genes?

Per gene and genotype (2 T0 control libraries each): mean mismatches per uniquely mapped read-1 (STAR nM) and the
multi-mapping read share. Difference-in-differences (D or P55 minus P37, arrays minus singletons) within deciles
of P37 unique read count, gene bootstrap 95 % CI. Usage: refbias_summary.py <nm_dir> <out_tsv>
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import p37cur_lib as L  # noqa: E402

NM = Path(sys.argv[1])
libs = {"D": ["DC_0_Rep1", "DC_0_Rep2"], "P37": ["P37C_0_Rep1", "P37C_0_Rep2"], "P55": ["P55C_0_Rep1", "P55C_0_Rep2"]}
per = {}
for g, ls in libs.items():
    x = [pd.read_csv(NM / f"{l}.tsv", sep="\t").set_index("gene") for l in ls]
    u = sum(y.unique_r1 for y in x)
    m = sum(y.multi_r1 for y in x)
    nm = sum(y.mean_nM_unique.fillna(0) * y.unique_r1 for y in x) / u.replace(0, np.nan)
    per[g] = pd.DataFrame(dict(u=u, m=m, nm=nm, mm=m / (u + m).replace(0, np.nan), in_array=x[0].in_array))
base = per["P37"]
keep = (base.u >= 20) & (per["D"].u >= 20) & (per["P55"].u >= 20)
dec = pd.Series(L.decile(np.log1p(base.u[keep].to_numpy())), index=base.index[keep])
arr = base.in_array[keep].astype(bool)
rng = np.random.default_rng(5)
rows = []
for g in ("D", "P55", "P37"):
    for met in ("nm", "mm"):
        v = per[g][met][keep]
        rows.append(dict(genotype=g, metric=met, array_mean=v[arr].mean(), singleton_mean=v[~arr].mean(), n_array=int(arr.sum()), n_single=int((~arr).sum())))
        if g == "P37":
            continue
        dlt = (per[g][met] - base[met])[keep]

        def did(idx_a, idx_s):
            ds, ws = [], []
            for s in range(10):
                a = idx_a[dec[idx_a.index] == s] if len(idx_a) else idx_a
                b = idx_s[dec[idx_s.index] == s] if len(idx_s) else idx_s
                if len(a) and len(b):
                    ds.append(np.nanmean(a) - np.nanmean(b))
                    ws.append(len(a))
            return np.average(ds, weights=ws)

        da, ds_ = dlt[arr], dlt[~arr]
        est = did(da, ds_)
        bt = [did(da.sample(len(da), replace=True, random_state=int(rng.integers(1e9))),
                  ds_.sample(len(ds_), replace=True, random_state=int(rng.integers(1e9)))) for _ in range(500)]
        rows[-1].update(minus_P37_array=dlt[arr].mean(), minus_P37_single=dlt[~arr].mean(), DiD_matched=est,
                        DiD_lo=np.percentile(bt, 2.5), DiD_hi=np.percentile(bt, 97.5))
out = pd.DataFrame(rows)
out.to_csv(sys.argv[2], sep="\t", index=False, float_format="%.4g")
print(out.round(4).to_string(index=False))
