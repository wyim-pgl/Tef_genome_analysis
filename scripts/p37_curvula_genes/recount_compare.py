#!/usr/bin/env python3
"""Q3c sensitivity: does counting multi-mapping fragments change the DE calls and the P37/D/P55 x curvula hits?

Usage: recount_compare.py <repo_root> <workdir> <out_dir>
DE refits (de_recount.R, same stack) in <workdir>/recount/de_{unique,fraction,collapsed_fraction}/.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import p37cur_lib as L  # noqa: E402

R, W, OUT = (Path(x) for x in sys.argv[1:4])
G = list(L.GENOTYPES)
rep = open(OUT / "recount_report.txt", "w")


def say(*a):
    print(*a)
    print(*a, file=rep, flush=True)


def de(kind):
    d = {g: pd.read_csv(W / f"recount/de_{kind}/DE_simple_{g}.csv") for g in G}
    return d, pd.read_csv(W / f"recount/de_{kind}/DE_simple_Ecurvula.csv")


canon = {g: pd.read_csv(R / f"analysis/rna_v2/de_simple_v2/DE_simple_{g}.csv") for g in G}
canon_e = pd.read_csv(R / "analysis/ecurv/DE_simple_Ecurvula.csv")
du, eu = de("unique")
dfr, efr = de("fraction")
tri = pd.read_csv(R / "analysis/ecurv/triplets.tsv", sep="\t")
genes = pd.read_csv(W / "tandem/genes.tsv.gz", sep="\t", dtype=str).fillna("")
own_arr = genes[genes.genome == "own"].set_index("gene")["arr_og10"]

# 1. reproduction of the canonical calls by the unique-count rerun (stack check)
rows = []
for g in G + ["Ecurvula"]:
    a = canon[g] if g != "Ecurvula" else canon_e
    b = du[g] if g != "Ecurvula" else eu
    m = a.merge(b, on="gene", suffixes=("_c", "_r"))
    for k in ("T2", "T3"):
        sa = L.is_sig(m[f"padj_{k}_c"], m[f"lfc_{k}_c"])
        sb = L.is_sig(m[f"padj_{k}_r"], m[f"lfc_{k}_r"])
        rows.append(dict(genotype=g, time=k, genes_canon=len(a), genes_rerun=len(b), sig_canon=int(L.is_sig(a[f"padj_{k}"], a[f"lfc_{k}"]).sum()),
                         sig_rerun=int(L.is_sig(b[f"padj_{k}"], b[f"lfc_{k}"]).sum()), discordant=int((sa != sb).sum()),
                         max_abs_dlfc=float(np.nanmax(np.abs(m[f"lfc_{k}_c"] - m[f"lfc_{k}_r"])))))
rp = pd.DataFrame(rows)
rp.to_csv(OUT / "q3c_recount_reproduction.tsv", sep="\t", index=False, float_format="%.4g")
say("Unique-count rerun vs canonical:\n" + rp.to_string(index=False))

# 2. fraction vs unique (same stack): sig changes overall and in arrays
rows = []
for g in G + ["Ecurvula"]:
    a = du[g] if g != "Ecurvula" else eu
    b = dfr[g] if g != "Ecurvula" else efr
    m = a.merge(b, on="gene", how="outer", suffixes=("_u", "_f"))
    arr = m.gene.map(own_arr).fillna("") != "" if g != "Ecurvula" else m.gene.isin(set(genes.loc[(genes.genome == "curvula") & (genes.arr_og10 != ""), "gene"]))
    for k in ("T2", "T3"):
        su = L.is_sig(m[f"padj_{k}_u"], m[f"lfc_{k}_u"])
        sf = L.is_sig(m[f"padj_{k}_f"], m[f"lfc_{k}_f"])
        for lab, msk in (("all", np.ones(len(m), bool)), ("array_genes", arr.to_numpy()), ("non_array", ~arr.to_numpy())):
            rows.append(dict(genotype=g, time=k, subset=lab, n=int(msk.sum()), sig_unique=int((su & msk).sum()), sig_fraction=int((sf & msk).sum()),
                             gained=int((sf & ~su & msk).sum()), lost=int((su & ~sf & msk).sum()),
                             median_abs_dlfc=float(np.nanmedian(np.abs(m.loc[msk, f"lfc_{k}_f"] - m.loc[msk, f"lfc_{k}_u"])))))
fc = pd.DataFrame(rows)
fc.to_csv(OUT / "q3c_recount_de_changes.tsv", sep="\t", index=False, float_format="%.4g")
say("\nFraction (-M) vs unique DE calls:\n" + fc.to_string(index=False))

# 3. triplet hits with each count mode
rows = []
for kind, dd, ee in (("unique_rerun", du, eu), ("fraction", dfr, efr)):
    t = L.triplet_table(tri, ee, dd)
    tested = L.tested_mask(t)
    for k in ("T3", "T2"):
        hh = {g: L.homeolog_hits(t, g, k)["hit"] & tested for g in G}
        cls = L.overlap_class(hh)
        for g in G:
            rows.append(dict(count_mode=kind, time=k, genotype=g, tested=int(tested.sum()), hits=int(hh[g].sum()),
                             E_sig=int((L.is_sig(t[f"E_padj_{k}"], t[f"E_lfc_{k}"]) & tested).sum())))
        rows.append(dict(count_mode=kind, time=k, genotype="P37_only", tested=int(tested.sum()), hits=int((cls == "P37_only").sum())))
        rows.append(dict(count_mode=kind, time=k, genotype="all_three", tested=int(tested.sum()), hits=int((cls == "all_three").sum())))
th = pd.DataFrame(rows)
th.to_csv(OUT / "q3c_recount_triplet_hits.tsv", sep="\t", index=False)
say("\nTriplet hits by count mode:\n" + th.to_string(index=False))

# 4. array-level DE (collapsed fraction counts): arrays sig in P37 T3 vs member-level calls
ca = {g: pd.read_csv(W / f"recount/de_collapsed_fraction/DE_simple_{g}.csv") for g in G}
ca_e = pd.read_csv(W / "recount/de_collapsed_fraction/DE_simple_Ecurvula.csv")
rows = []
for g in G:
    a = ca[g][ca[g].gene.str.startswith("own:")]
    s = L.is_sig(a.padj_T3, a.lfc_T3)
    mem = du[g].assign(arr=du[g].gene.map(own_arr).fillna(""))
    mem = mem[mem.arr != ""]
    any_mem = mem.assign(s=L.is_sig(mem.padj_T3, mem.lfc_T3)).groupby("arr")["s"].any()
    j = a.assign(sig=s).merge(any_mem.rename("member_sig"), left_on="gene", right_index=True, how="left").fillna({"member_sig": False})
    rows.append(dict(genotype=g, arrays_tested=len(a), array_sig_T3=int(s.sum()), arrays_with_member_sig_unique=int(any_mem.sum()),
                     array_sig_without_member_sig=int((j.sig & ~j.member_sig.astype(bool)).sum()),
                     member_sig_without_array_sig=int((~j.sig & j.member_sig.astype(bool)).sum())))
a = ca_e[ca_e.gene.str.startswith("curvula:")]
rows.append(dict(genotype="Ecurvula", arrays_tested=len(a), array_sig_T3=int(L.is_sig(a.padj_T3, a.lfc_T3).sum())))
pd.DataFrame(rows).to_csv(OUT / "q3c_array_level_de.tsv", sep="\t", index=False)
say("\nArray-level DE (collapsed, fraction counts):\n" + pd.DataFrame(rows).to_string(index=False))

# 5. fairness metrics per count mode and Cook's-filter setting (hits, recall, precision, rank-matched precision)
modes = [("unique_rerun", "unique"), ("fraction", "fraction"), ("unique_nocook", "unique_nocook"), ("fraction_nocook", "fraction_nocook")]
rows = []
for lab, kind in modes:
    if not (W / f"recount/de_{kind}").exists():
        continue
    dd, ee = de(kind)
    t = L.triplet_table(tri, ee, dd)
    tested = L.tested_mask(t)
    tt = t[tested].reset_index(drop=True)
    for k in ("T3", "T2"):
        hh = {g: L.homeolog_hits(tt, g, k) for g in G}
        N = min(int(hh[g]["any_sig"].sum()) for g in G)
        esig = int(hh["D"]["E_sig"].sum())
        for g in G:
            h = hh[g]
            cand = np.flatnonzero(h["any_sig"])
            mp = L.min_padj(tt, g, k)[cand]
            sl = np.abs(np.nan_to_num(L.strongest_lfc(tt, g, k)[cand]))
            top = cand[np.lexsort((-sl, mp))][:N]
            rows.append(dict(mode=lab, time=k, genotype=g, tested=len(tt), E_sig=esig, any_sig=int(h["any_sig"].sum()),
                             hits=int(h["hit"].sum()), recall=h["hit"].sum() / max(esig, 1),
                             precision=h["hit"].sum() / max(h["any_sig"].sum(), 1), N_rank=N, prec_rankN=h["hit"][top].mean()))
fm = pd.DataFrame(rows)
fm.to_csv(OUT / "q3c_mode_fairness.tsv", sep="\t", index=False, float_format="%.4g")
say("\nFairness metrics by count mode / Cook's filter:\n" + fm.round(3).to_string(index=False))
