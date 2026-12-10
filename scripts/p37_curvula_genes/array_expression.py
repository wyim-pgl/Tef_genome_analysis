#!/usr/bin/env python3
"""Q3c: tandem-array expression, multi-mapping under-counting and reference-bias checks (PLAN.md Q3c).

Usage: array_expression.py <workdir> <shared_response_out> <out_dir> [n_boot]
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import p37cur_lib as L  # noqa: E402

W = Path(sys.argv[1])
SR = Path(sys.argv[2])
OUT = Path(sys.argv[3])
NB = int(sys.argv[4]) if len(sys.argv) > 4 else 2000
OUT.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(271027)
rep = open(OUT / "array_report.txt", "w")


def say(*a):
    print(*a)
    print(*a, file=rep, flush=True)


genes = pd.read_csv(W / "tandem/genes.tsv.gz", sep="\t", dtype={"arr_og10": str, "arr_og50k": str}).fillna({"arr_og10": "", "arr_og50k": ""})
fams = pd.read_csv(W / "tandem/families.tsv.gz", sep="\t")
excl = set(open(W.parent / "v2_reruns_20261004/scripts/excluded_v2_genes.txt").read().split())


def load(sp):
    u = pd.read_csv(W / f"recount/{sp}_unique.tsv", sep="\t", index_col=0)
    f = pd.read_csv(W / f"recount/{sp}_fraction.tsv", sep="\t", index_col=0)
    u = u.loc[~u.index.isin(excl)]
    f = f.loc[u.index]
    if sp == "tef":
        u = u.drop(columns="P37C_1_Rep3")
        f = f.drop(columns="P37C_1_Rep3")
    sf = L.size_factors(u.to_numpy())
    return u, f, u / sf, f / sf


def meta(cols):
    return pd.DataFrame([L.parse_library(c) for c in cols]).set_index("library")


summ_rows = []
gene_tabs = {}
for sp, gn in (("tef", "own"), ("curvula", "curvula")):
    u, f, nu, nf = load(sp)
    md = meta(u.columns)
    g = genes[genes.genome == gn].set_index("gene")
    d = pd.DataFrame(index=u.index)
    d["sum_u"] = u.sum(axis=1)
    d["sum_f"] = f.sum(axis=1)
    d["mm_share"] = L.multimap_share(d.sum_u, d.sum_f)
    d["mean_norm_f"] = nf.mean(axis=1)
    d["mean_norm_u"] = nu.mean(axis=1)
    for gt in sorted(md.genotype.unique()):
        cols = md.index[md.genotype == gt]
        d[f"mm_share_{gt}"] = L.multimap_share(u[cols].sum(axis=1), f[cols].sum(axis=1))
        for cond in ("control", "drought"):
            c3 = md.index[(md.genotype == gt) & (md.condition == cond) & (md.time == 3)]
            d[f"{gt}_{cond}_T3_u"] = nu[c3].mean(axis=1)
            d[f"{gt}_{cond}_T3_f"] = nf[c3].mean(axis=1)
            call = md.index[(md.genotype == gt) & (md.condition == cond)]
            d[f"{gt}_{cond}_all_u"] = nu[call].mean(axis=1)
    for c in ("arr_og10", "arr_og50k", "og"):
        d[c] = g[c].reindex(d.index).fillna("" if c != "og" else np.nan)
    d["in_array"] = d["arr_og10"] != ""
    gene_tabs[sp] = (d, u, f, nu, nf, md)
    expressed = d.sum_f >= 10
    for c in ("arr_og10", "arr_og50k"):
        ia = (d[c] != "") & expressed
        sg = (d[c] == "") & expressed & d.og.notna()
        # expression-matched comparison of multi-mapping share (deciles of mean fraction-normalised count)
        dec = pd.Series(L.decile(np.log1p(d.loc[expressed, "mean_norm_f"].to_numpy())), index=d.index[expressed])
        diffs, ws = [], []
        for s in range(10):
            a = d.loc[ia & (dec.reindex(d.index) == s), "mm_share"]
            b = d.loc[sg & (dec.reindex(d.index) == s), "mm_share"]
            if len(a) and len(b):
                diffs.append(a.mean() - b.mean())
                ws.append(len(a))
        est = np.average(diffs, weights=ws)
        # bootstrap over genes within decile
        bt = []
        A = {s: d.loc[ia & (dec.reindex(d.index) == s), "mm_share"].to_numpy() for s in range(10)}
        B = {s: d.loc[sg & (dec.reindex(d.index) == s), "mm_share"].to_numpy() for s in range(10)}
        for _ in range(NB):
            dd, ww = [], []
            for s in range(10):
                if len(A[s]) and len(B[s]):
                    dd.append(rng.choice(A[s], len(A[s])).mean() - rng.choice(B[s], len(B[s])).mean())
                    ww.append(len(A[s]))
            bt.append(np.average(dd, weights=ww))
        lo, hi = np.percentile(bt, [2.5, 97.5])
        summ_rows.append(dict(species=sp, array_def=c, n_array_genes=int(ia.sum()), n_singletons=int(sg.sum()),
                              mm_share_array_mean=d.loc[ia, "mm_share"].mean(), mm_share_array_median=d.loc[ia, "mm_share"].median(),
                              mm_share_single_mean=d.loc[sg, "mm_share"].mean(), mm_share_single_median=d.loc[sg, "mm_share"].median(),
                              array_genes_mm_gt_0p1=int((d.loc[ia, "mm_share"] > 0.1).sum()),
                              array_genes_mm_gt_0p5=int((d.loc[ia, "mm_share"] > 0.5).sum()),
                              singles_mm_gt_0p1=int((d.loc[sg, "mm_share"] > 0.1).sum()),
                              matched_mean_diff=est, diff_lo=lo, diff_hi=hi,
                              fraction_of_all_mm_in_arrays=(d.loc[d[c] != "", "sum_f"] - d.loc[d[c] != "", "sum_u"]).sum() / (d.sum_f - d.sum_u).sum()))
mm = pd.DataFrame(summ_rows)
mm.to_csv(OUT / "q3c_multimap_share_summary.tsv", sep="\t", index=False, float_format="%.4g")
say("Multi-mapping share, array genes vs expression-matched singletons:\n" + mm.round(4).to_string(index=False))

# ------------------------------------------------------------------ array-level table (own hap1, arr_og10 primary)
d, u, f, nu, nf, md = gene_tabs["tef"]
fam_own = fams[fams.genome == "own"].groupby("gene")["family"].agg(lambda s: ";".join(sorted(set(s)))).to_dict()
d["family"] = [fam_own.get(x, "") for x in d.index]
og_fw = pd.read_csv(SR / "q3a_og_framework_P37_T3.tsv.gz", sep="\t").set_index("gene")
d["P37_shared_T3"] = og_fw["shared"].reindex(d.index).fillna(False).astype(bool)
# P37_shared_T3 is the orthogroup-framework flag: False also when the orthogroup has no curvula gene with a
# finite padj (e.g. the dehydrin orthogroups, whose curvula members are Cook's-filtered; quarantine Q29.11).
# P37_sig_T3 is P37 DE status from the canonical table (padj < 0.05, |LFC| >= 1), independent of curvula.
p37de = pd.read_csv(W / "repo/analysis/rna_v2/de_simple_v2/DE_simple_P37.csv").set_index("gene")
d["P37_sig_T3"] = pd.Series(L.is_sig(p37de.padj_T3, p37de.lfc_T3), index=p37de.index).reindex(d.index).fillna(False).astype(bool)
trip = pd.read_csv(SR / "q1_curvula_sig_triplets_T3.tsv", sep="\t")
trip_hit = set(trip.loc[trip.hit_P37, "teffA"]) | set(trip.loc[trip.hit_P37, "teffB"])
d["P37_triplet_hit_T3"] = d.index.isin(trip_hit)
d.to_csv(OUT / "q3c_gene_table_tef.tsv.gz", sep="\t", float_format="%.4g")

units = []
for c in ("arr_og10", "arr_og50k"):
    unit = np.where(d[c] != "", d[c], d.index)
    cu, cf = u.groupby(unit).sum(), f.groupby(unit).sum()
    sf = L.size_factors(u.to_numpy())
    ncu, ncf = cu / sf, cf / sf
    ia = pd.Series([x.startswith("own:") for x in cu.index], index=cu.index)
    for gt in ("D", "P37", "P55"):
        for cond in ("drought", "control"):
            c3 = md.index[(md.genotype == gt) & (md.condition == cond) & (md.time == 3)]
            ncf[f"__{gt}_{cond}"] = ncf[c3].mean(axis=1)
            ncu[f"__{gt}_{cond}"] = ncu[c3].mean(axis=1)
    pct = ncf["__P37_drought"].rank(pct=True)
    tab = pd.DataFrame({
        "array_def": c, "unit": cu.index, "is_array": ia.to_numpy(),
        "n_copies": pd.Series(unit).value_counts().reindex(cu.index).to_numpy(),
        "P37_T3_drought_f": ncf["__P37_drought"].to_numpy(), "P37_T3_drought_u": ncu["__P37_drought"].to_numpy(),
        "P37_T3_control_f": ncf["__P37_control"].to_numpy(), "P37_T3_control_u": ncu["__P37_control"].to_numpy(),
        "D_T3_drought_f": ncf["__D_drought"].to_numpy(), "P55_T3_drought_f": ncf["__P55_drought"].to_numpy(),
        "D_T3_control_f": ncf["__D_control"].to_numpy(), "P55_T3_control_f": ncf["__P55_control"].to_numpy(),
        "pct_P37_T3_drought_f": pct.to_numpy(),
        "mm_share": L.multimap_share(cu.drop(columns=[x for x in cu.columns if x.startswith("__")]).sum(axis=1),
                                     cf.drop(columns=[x for x in cf.columns if x.startswith("__")]).sum(axis=1)),
    })
    tab["log2FC_P37_T3_f"] = np.log2((tab.P37_T3_drought_f + 1) / (tab.P37_T3_control_f + 1))
    tab["log2FC_P37_T3_u"] = np.log2((tab.P37_T3_drought_u + 1) / (tab.P37_T3_control_u + 1))
    grp = pd.Series(unit, index=d.index)
    for flagc in ("P37_shared_T3", "P37_triplet_hit_T3", "P37_sig_T3"):
        tab[flagc] = d[flagc].groupby(grp).any().reindex(cu.index).to_numpy()
    tab["family"] = d["family"].groupby(grp).agg(lambda s: ";".join(sorted({x for v in s for x in v.split(";") if x}))).reindex(cu.index).to_numpy()
    tab["members"] = pd.Series(d.index, index=d.index).groupby(grp).agg(",".join).reindex(cu.index).to_numpy()
    units.append(tab)
units = pd.concat(units, ignore_index=True)
arr = units[units.is_array]
arr.sort_values(["array_def", "P37_T3_drought_f"], ascending=[True, False]).to_csv(
    OUT / "q3c_arrays_tef.tsv", sep="\t", index=False, float_format="%.4g")

# summaries: are arrays highly expressed? arrays vs singletons; hit arrays
rows = []
for c, x in units.groupby("array_def"):
    expd = x[(x.P37_T3_drought_f + x.P37_T3_control_f) > 0]
    for lab, m in (("all_arrays", expd.is_array), ("singletons", ~expd.is_array),
                   ("arrays_with_P37_shared_T3", expd.is_array & expd.P37_shared_T3),
                   ("singletons_P37_shared_T3", ~expd.is_array & expd.P37_shared_T3),
                   ("arrays_drought_family", expd.is_array & (expd.family != "")),
                   ("arrays_P37_shared_and_family", expd.is_array & expd.P37_shared_T3 & (expd.family != ""))):
        y = expd[m]
        rows.append(dict(array_def=c, group=lab, n=len(y), median_pct_P37_T3_drought=y.pct_P37_T3_drought_f.median(),
                         share_top5pct=(y.pct_P37_T3_drought_f >= 0.95).mean(), share_top1pct=(y.pct_P37_T3_drought_f >= 0.99).mean(),
                         median_mm_share=y.mm_share.median(), mean_mm_share=y.mm_share.mean(),
                         median_log2FC_f=y.log2FC_P37_T3_f.median(),
                         median_abs_dlog2FC_f_minus_u=(y.log2FC_P37_T3_f - y.log2FC_P37_T3_u).abs().median(),
                         n_mm_gt_0p25=int((y.mm_share > 0.25).sum())))
asum = pd.DataFrame(rows)
asum.to_csv(OUT / "q3c_array_expression_summary.tsv", sep="\t", index=False, float_format="%.4g")
say("\nArray-level expression (P37 T3, fraction counts, percentile among expression units):\n" + asum.round(3).to_string(index=False))

# per-copy: mean normalised expression per member vs singleton genes (P37 T3 drought, fraction)
d10 = d[d.sum_f >= 10]
pc = pd.DataFrame(dict(group=["array_member", "singleton_in_OG"],
                       n=[int(d10.in_array.sum()), int((~d10.in_array & d10.og.notna()).sum())],
                       median_P37_T3_drought_f=[d10.loc[d10.in_array, "P37_drought_T3_f"].median(),
                                                d10.loc[~d10.in_array & d10.og.notna(), "P37_drought_T3_f"].median()]))
pc.to_csv(OUT / "q3c_per_copy_expression.tsv", sep="\t", index=False, float_format="%.4g")
say("\nPer-copy expression:\n" + pc.to_string(index=False))

# under-counting at P37-shared drought arrays: top arrays by unique->fraction change
a10 = arr[arr.array_def == "arr_og10"].copy()
a10["undercount_fold"] = (a10.P37_T3_drought_f + 1) / (a10.P37_T3_drought_u + 1)
say("\nArrays with P37 shared T3 response, top 15 by P37 T3 drought expression:\n" +
    a10[a10.P37_shared_T3].sort_values("P37_T3_drought_f", ascending=False).head(15)[
        ["unit", "n_copies", "family", "P37_T3_drought_u", "P37_T3_drought_f", "undercount_fold", "mm_share",
         "log2FC_P37_T3_u", "log2FC_P37_T3_f", "pct_P37_T3_drought_f"]].round(3).to_string(index=False))
say("\nArrays with mm_share > 0.25 (arr_og10): %d of %d expressed arrays; of these with P37 shared T3: %d" % (
    (a10.mm_share > 0.25).sum(), a10.mm_share.notna().sum(), ((a10.mm_share > 0.25) & a10.P37_shared_T3).sum()))

# ------------------------------------------------------------------ reference bias: D / P55 vs P37
rb = []
d_e = d[(d.sum_f >= 10) & d.og.notna()].copy()
dec = L.decile(np.log1p(d_e["P37_control_all_u"].to_numpy()))
for gt in ("D", "P55"):
    lr = np.log2((d_e[f"{gt}_control_all_u"] + 1) / (d_e["P37_control_all_u"] + 1))
    dm = d_e[f"mm_share_{gt}"] - d_e["mm_share_P37"]
    for name, v in (("log2_control_expr_vs_P37", lr), ("mm_share_minus_P37", dm)):
        diffs, ws = [], []
        for s in range(10):
            a = v[(dec == s) & d_e.in_array.to_numpy()]
            b = v[(dec == s) & ~d_e.in_array.to_numpy()]
            if len(a) and len(b):
                diffs.append(np.nanmedian(a) - np.nanmedian(b))
                ws.append(len(a))
        rb.append(dict(genotype=gt, metric=name, array_median=np.nanmedian(v[d_e.in_array]),
                       singleton_median=np.nanmedian(v[~d_e.in_array]), matched_median_diff=np.average(diffs, weights=ws)))
rb = pd.DataFrame(rb)
rb.to_csv(OUT / "q3c_reference_bias_expression.tsv", sep="\t", index=False, float_format="%.4g")
say("\nReference-bias check (control libraries, all times):\n" + rb.round(4).to_string(index=False))
