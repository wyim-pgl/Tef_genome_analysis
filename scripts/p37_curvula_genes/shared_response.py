#!/usr/bin/env python3
"""Q1, Q2, Q3a, Q4 of analysis/p37_curvula_genes/PLAN.md.

Usage: shared_response.py <repo_root> <tandem_dir> <out_dir> [n_perm] [n_boot]
Reads canonical DE tables from the repo copy and genes/families tables from build_tandem.py.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, hypergeom, chi2_contingency, spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parent))
import p37cur_lib as L  # noqa: E402

R = Path(sys.argv[1])
TAN = Path(sys.argv[2])
OUT = Path(sys.argv[3])
NPERM = int(sys.argv[4]) if len(sys.argv) > 4 else 2000
NBOOT = int(sys.argv[5]) if len(sys.argv) > 5 else 2000
OUT.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(20261027)
G = list(L.GENOTYPES)
rep = open(OUT / "report.txt", "w")


def say(*a):
    print(*a)
    print(*a, file=rep, flush=True)


# ------------------------------------------------------------------ inputs
tri = pd.read_csv(R / "analysis/ecurv/triplets.tsv", sep="\t")
ec = pd.read_csv(R / "analysis/ecurv/DE_simple_Ecurvula.csv")
tde = {g: pd.read_csv(R / f"analysis/rna_v2/de_simple_v2/DE_simple_{g}.csv") for g in G}
cts = pd.read_csv(R / "analysis/run_confounding/inputs/pronghorn__ecurv_quant__ecurv_counts_s0.tsv", sep="\t", index_col=0)
sf = L.size_factors(cts.to_numpy())
ec["baseMean"] = (cts / sf).mean(axis=1).reindex(ec["gene"]).to_numpy()
harvT = set(open(R / "analysis/sens_t2_diel/harvest_sensitive_T0DE_union.txt").read().split())
ann = pd.read_csv(R / "analysis/gene_model_evidence/inputs/hap1_annot.tsv", sep="\t", header=None,
                  names=["gene", "id", "desc"], quoting=3, dtype=str)
genes = pd.read_csv(TAN / "genes.tsv.gz", sep="\t", dtype={"arr_og10": str, "arr_og50k": str}).fillna({"arr_og10": "", "arr_og50k": ""})
fams = pd.read_csv(TAN / "families.tsv.gz", sep="\t").fillna({"arr_fam10": "", "arr_fam50k": ""})
LOO = R / "analysis/v09_reviewer_checks/refit/loo"


def build(tde_, ec_):
    t = L.triplet_table(tri, ec_, tde_)
    return t


t = build(tde, ec)
tested = L.tested_mask(t)
harvE = set(ec["gene"][L.is_sig(ec["padj_T0"], ec["lfc_T0"])])
flag = (t["teffA"].isin(harvT) | t["teffB"].isin(harvT) | t["ecurv"].isin(harvE)).to_numpy()

# gate: reproduce conserved_drought.R
for k, exp in (("T2", 286), ("T3", 1898)):
    hh = {g: L.homeolog_hits(t, g, k)["hit"] & tested for g in G}
    cons = sum(hh[g].astype(int) for g in G) >= 2
    say(f"gate {k}: conserved (>=2/3) {cons.sum()} (expected {exp}); tested {tested.sum()} (expected 11100)")
    assert cons.sum() == exp and tested.sum() == 11100

# annotation per triplet (A u B)
ipr = ann.groupby("gene")["id"].agg(set).to_dict()
desc = ann[ann["id"].str.startswith("IPR")].groupby("gene")["desc"].agg(lambda s: "; ".join(sorted(set(s)))).to_dict()
fam_own = fams[fams.genome == "own"].groupby("gene")["family"].agg(set).to_dict()
own = genes[genes.genome == "own"].set_index("gene")
cur = genes[genes.genome == "curvula"].set_index("gene")


def tget(series, keys, default=""):
    return [series.get(x, default) for x in keys]


t["fam"] = [";".join(sorted(fam_own.get(a, set()) | fam_own.get(b, set()))) for a, b in zip(t.teffA, t.teffB)]
t["desc"] = [desc.get(a, "") or desc.get(b, "") for a, b in zip(t.teffA, t.teffB)]
for c in ("arr_og10", "arr_og50k"):
    s = own[c].to_dict()
    t[f"A_{c}"] = tget(s, t.teffA)
    t[f"B_{c}"] = tget(s, t.teffB)
    t[f"tef_tandem_{c}"] = (np.array(t[f"A_{c}"]) != "") | (np.array(t[f"B_{c}"]) != "")
    t[f"E_tandem_{c}"] = np.array(tget(cur[c].to_dict(), t.ecurv)) != ""
t["harvest_flag"] = flag


# ------------------------------------------------------------------ Q1 core statistics
def tef_dir_sig(tt, g, k):
    """booleans: A-or-B up-sig, A-or-B down-sig."""
    up = np.zeros(len(tt), bool)
    dn = np.zeros(len(tt), bool)
    for h in ("A", "B"):
        l = tt[f"{g}_{h}_lfc_{k}"].to_numpy(float)
        s = L.is_sig(tt[f"{g}_{h}_padj_{k}"], l)
        up |= s & (l > 0)
        dn |= s & (l < 0)
    return up, dn


def strata_for(tt, g):
    tb = np.nanmean(np.vstack([tt[f"{g}_A_baseMean"].to_numpy(float), tt[f"{g}_B_baseMean"].to_numpy(float)]), axis=0)
    return L.decile(tt["E_baseMean"].to_numpy(float)) * 10 + L.decile(tb)


def expected_hits(eup, edn, tup, tdn, strata):
    e = 0.0
    for s in np.unique(strata):
        m = strata == s
        n = m.sum()
        e += (eup[m].sum() * tup[m].sum() + edn[m].sum() * tdn[m].sum()) / n
    return e


def core(tt, msk, k, n_perm=0, n_boot=0, label="baseline"):
    """Per-genotype hits, recall, precision, expression-matched enrichment, rank-matched precision."""
    tt = tt[msk].reset_index(drop=True)
    le = tt[f"E_lfc_{k}"].to_numpy(float)
    se = L.is_sig(tt[f"E_padj_{k}"], le)
    eup, edn = se & (le > 0), se & (le < 0)
    per = {}
    for g in G:
        tup, tdn = tef_dir_sig(tt, g, k)
        anyg = L.homeolog_hits(tt, g, k)["any_sig"]
        hit = (eup & tup) | (edn & tdn)
        st = strata_for(tt, g)
        per[g] = dict(tup=tup, tdn=tdn, anyg=anyg, hit=hit, st=st, mp=L.min_padj(tt, g, k),
                      sl=L.strongest_lfc(tt, g, k))
    N = min(per[g]["anyg"].sum() for g in G)

    def stats(idx):
        out = {}
        e_up, e_dn = eup[idx], edn[idx]
        ese = e_up | e_dn
        for g in G:
            p = per[g]
            tup, tdn, anyg, st = p["tup"][idx], p["tdn"][idx], p["anyg"][idx], p["st"][idx]
            hit = (e_up & tup) | (e_dn & tdn)
            exp = expected_hits(e_up, e_dn, tup, tdn, st)
            # rank-matched precision among the top-N any-sig triplets by min padj
            cand = np.flatnonzero(anyg)
            n_here = min(N, len(cand))
            order = cand[np.lexsort((-np.abs(np.nan_to_num(p["sl"][idx][cand])), p["mp"][idx][cand]))][:n_here]
            prec_n = hit[order].mean() if n_here else np.nan
            sl = p["sl"][idx][ese]
            same = np.sign(sl) == np.sign(le[idx][ese])
            out[g] = dict(hits=int(hit.sum()), E_sig=int(ese.sum()), any_sig=int(anyg.sum()),
                          recall=hit.sum() / max(ese.sum(), 1), precision=hit.sum() / max(anyg.sum(), 1),
                          expected=exp, enrich=hit.sum() / exp if exp > 0 else np.nan,
                          N_rank=n_here, prec_rankN=prec_n,
                          same_sign_Esig=np.nanmean(same) if len(sl) else np.nan)
        return out

    base_idx = np.arange(len(tt))
    obs = stats(base_idx)
    rows = []
    perm_null = {g: [] for g in G}
    if n_perm:
        lab = np.where(eup, 1, np.where(edn, -1, 0))
        for _ in range(n_perm):
            for g in G:
                pl = L.stratified_permutation(lab, per[g]["st"], rng)
                perm_null[g].append(int((((pl == 1) & per[g]["tup"]) | ((pl == -1) & per[g]["tdn"])).sum()))
    boots = []
    if n_boot:
        for _ in range(n_boot):
            idx = rng.integers(0, len(tt), len(tt))
            boots.append(stats(idx))
    for g in G:
        r = dict(variant=label, time=k, genotype=g, n_tested=len(tt), **obs[g])
        if n_perm:
            nl = np.array(perm_null[g])
            r.update(perm_mean=nl.mean(), perm_lo=np.percentile(nl, 2.5), perm_hi=np.percentile(nl, 97.5),
                     perm_p=(1 + (nl >= obs[g]["hits"]).sum()) / (1 + n_perm))
        if n_boot:
            for m in ("recall", "precision", "enrich", "prec_rankN", "same_sign_Esig"):
                v = np.array([b[g][m] for b in boots], float)
                r[f"{m}_lo"], r[f"{m}_hi"] = np.nanpercentile(v, [2.5, 97.5])
        rows.append(r)
    diffs = []
    if n_boot:
        for a, b in (("P37", "D"), ("P37", "P55"), ("P55", "D")):
            for m in ("recall", "precision", "enrich", "prec_rankN", "same_sign_Esig"):
                v = np.array([bb[a][m] - bb[b][m] for bb in boots], float)
                lo, hi = np.nanpercentile(v, [2.5, 97.5])
                diffs.append(dict(variant=label, time=k, contrast=f"{a}-{b}", metric=m,
                                  estimate=obs[a][m] - obs[b][m], lo=lo, hi=hi,
                                  boot_p_two_sided=min(1.0, 2 * min((v <= 0).mean(), (v >= 0).mean()))))
    return pd.DataFrame(rows), pd.DataFrame(diffs), per, tt


# ---- baseline T3 and T2 with nulls and bootstrap
summ, diffs = [], []
per_k = {}
for k in ("T3", "T2"):
    s, d, per, tt = core(t, tested, k, NPERM, NBOOT, "baseline")
    summ.append(s)
    diffs.append(d)
    per_k[k] = (per, tt)
    say(s[["time", "genotype", "E_sig", "any_sig", "hits", "recall", "precision", "expected", "enrich", "perm_p", "prec_rankN", "same_sign_Esig"]].round(3).to_string(index=False))
    s_nf, d_nf, _, _ = core(t, tested & ~flag, k, 0, NBOOT, "no_harvest_flag")
    summ.append(s_nf)
    diffs.append(d_nf)

# ---- T3 sensitivity: single-library omissions (71-library LOO refits)
def loo_frame(base, lib):
    f = LOO / f"T3_drop_{lib}.csv"
    d = pd.read_csv(f)
    out = base[["gene"] + [c for c in base.columns if c.endswith(("T2",)) or c == "baseMean"]].merge(d, on="gene", how="left")
    return out


libs_t3 = {g: [f"{g}{c}_3_Rep{r}" for c in ("", "C") for r in (1, 2, 3)] for g in G + ["E"]}
sens = []
for g, libs in libs_t3.items():
    for lib in libs:
        if g == "E":
            t2_ = L.triplet_table(tri, loo_frame(ec, lib), tde)
        else:
            tde2 = dict(tde)
            tde2[g] = loo_frame(tde[g], lib)
            t2_ = L.triplet_table(tri, ec, tde2)
        s, _, _, _ = core(t2_, L.tested_mask(t2_), "T3", 0, 0, f"drop_{lib}")
        sens.append(s)
# both flagged weak replicates together
tde2 = dict(tde)
tde2["P37"] = loo_frame(tde["P37"], "P37_3_Rep1")
t2_ = L.triplet_table(tri, loo_frame(ec, "E_3_Rep3"), tde2)
s_both, d_both, _, _ = core(t2_, L.tested_mask(t2_), "T3", 0, NBOOT, "drop_P37_3_Rep1+E_3_Rep3")
sens.append(s_both)
diffs.append(d_both)
for lib in ("P37_3_Rep1", "E_3_Rep3"):
    if lib.startswith("E"):
        t2_ = L.triplet_table(tri, loo_frame(ec, lib), tde)
    else:
        tde2 = dict(tde)
        tde2["P37"] = loo_frame(tde["P37"], lib)
        t2_ = L.triplet_table(tri, ec, tde2)
    _, d1, _, _ = core(t2_, L.tested_mask(t2_), "T3", 0, NBOOT, f"drop_{lib}")
    diffs.append(d1)
summary = pd.concat(summ + sens, ignore_index=True)
summary.to_csv(OUT / "q1_summary.tsv", sep="\t", index=False, float_format="%.5g")
pd.concat(diffs, ignore_index=True).to_csv(OUT / "q1_contrasts.tsv", sep="\t", index=False, float_format="%.5g")
say("\nT3 single-library omission ranges (hits / enrichment / rank-matched precision):")
ss = pd.concat(sens, ignore_index=True)
for g in G:
    x = ss[ss.genotype == g]
    say(f"  {g}: hits {x.hits.min()}-{x.hits.max()}  enrich {x.enrich.min():.2f}-{x.enrich.max():.2f}  precN {x.prec_rankN.min():.3f}-{x.prec_rankN.max():.3f}")
# ranking stability: is P37 first on enrichment / precN in every variant?
rank_rows = []
for v, x in ss.groupby("variant"):
    x = x.set_index("genotype")
    rank_rows.append(dict(variant=v, top_enrich=x["enrich"].idxmax(), top_precN=x["prec_rankN"].idxmax(),
                          P37_minus_D_enrich=x.loc["P37", "enrich"] - x.loc["D", "enrich"],
                          P37_minus_P55_enrich=x.loc["P37", "enrich"] - x.loc["P55", "enrich"],
                          P37_minus_D_precN=x.loc["P37", "prec_rankN"] - x.loc["D", "prec_rankN"],
                          P37_minus_P55_precN=x.loc["P37", "prec_rankN"] - x.loc["P55", "prec_rankN"]))
pd.DataFrame(rank_rows).to_csv(OUT / "q1_loo_ranking.tsv", sep="\t", index=False, float_format="%.4g")

# ------------------------------------------------------------------ overlap classes and gene lists
lists = []
for k in ("T3", "T2"):
    per, tt = per_k[k]
    cls = L.overlap_class({g: per[g]["hit"] for g in G})
    le = tt[f"E_lfc_{k}"].to_numpy(float)
    se = L.is_sig(tt[f"E_padj_{k}"], le)
    tab = pd.crosstab(pd.Series(cls[se], name="class"), pd.Series(np.where(le[se] > 0, "up", "down"), name="dir"))
    tab["total"] = tab.sum(axis=1)
    tab.insert(0, "time", k)
    lists.append(tab.reset_index())
    say(f"\n{k} overlap classes among {se.sum()} curvula-sig tested triplets:\n{tab.to_string()}")
    keep = tt[se].copy()
    keep["class"] = cls[se]
    keep["E_dir"] = np.where(le[se] > 0, "up", "down")
    for g in G:
        keep[f"hit_{g}"] = per[g]["hit"][se]
        hh = L.homeolog_hits(tt[se].reset_index(drop=True), g, k)
        keep[f"{g}_homeolog"] = np.select([hh["A_same"] & hh["B_same"], hh["A_same"], hh["B_same"]], ["AB", "A", "B"], "")
    cols = (["ecurv", "teffA", "teffB", "class", "E_dir", f"E_lfc_{k}", f"E_padj_{k}"]
            + [f"hit_{g}" for g in G] + [f"{g}_homeolog" for g in G]
            + [f"{g}_{h}_{m}_{k}" for g in G for h in "AB" for m in ("lfc", "padj")]
            + ["fam", "desc", "tef_tandem_arr_og10", "E_tandem_arr_og10", "A_arr_og10", "B_arr_og10", "harvest_flag"])
    keep[cols].sort_values(["class", "E_dir", f"E_padj_{k}"]).to_csv(
        OUT / f"q1_curvula_sig_triplets_{k}.tsv", sep="\t", index=False, float_format="%.4g")
pd.concat(lists).to_csv(OUT / "q1_overlap_classes.tsv", sep="\t", index=False)

# 199-set cross-reference (T2 D+P55 both)
per2, tt2 = per_k["T2"]
dp = per2["D"]["hit"] & per2["P55"]["hit"]
say(f"\nT2 D+P55 both set: {dp.sum()} (expected 199); of these P37-hit at T2: {(dp & per2['P37']['hit']).sum()}")
per3, tt3 = per_k["T3"]
m3 = dict(zip(tt3.ecurv, per3["P37"]["hit"]))
say(f"  of the T2 D+P55 199, P37-hit at T3: {sum(m3.get(e, False) for e in tt2.ecurv[dp])}")

# ------------------------------------------------------------------ Q4: homeolog source and timing
q4 = []
for k in ("T3", "T2"):
    per, tt = per_k[k]
    for g in G:
        hh = L.homeolog_hits(tt, g, k)
        h = hh["hit"]
        q4.append(dict(time=k, genotype=g, hits=int(h.sum()), A_only=int((h & hh["A_same"] & ~hh["B_same"]).sum()),
                       B_only=int((h & hh["B_same"] & ~hh["A_same"]).sum()), both=int((h & hh["A_same"] & hh["B_same"]).sum())))
q4 = pd.DataFrame(q4)
for k in ("T3", "T2"):
    x = q4[q4.time == k].set_index("genotype")[["A_only", "B_only", "both"]]
    for o in ("D", "P55"):
        c = chi2_contingency(x.loc[["P37", o]].to_numpy())
        say(f"Q4 {k} homeolog source P37 vs {o}: chi2 p {c[1]:.3g}")
q4["A_share_single"] = q4.A_only / (q4.A_only + q4.B_only)
# timing: T3 hits already hit at T2
tim = []
for g in G:
    h3 = per_k["T3"][0][g]["hit"]
    h2 = per_k["T2"][0][g]["hit"]
    e3 = per_k["T3"][1]["ecurv"].to_numpy()
    e2 = dict(zip(per_k["T2"][1]["ecurv"], h2))
    early = np.array([e2.get(e, False) for e in e3])
    tim.append(dict(genotype=g, T3_hits=int(h3.sum()), also_T2_hit=int((h3 & early).sum()),
                    share=(h3 & early).sum() / max(h3.sum(), 1), T2_hits=int(h2.sum()),
                    T2_hits_persisting_T3=int(sum(dict(zip(e3, h3)).get(e, False) for e in per_k["T2"][1]["ecurv"][h2]))))
tim = pd.DataFrame(tim)
say("\nQ4 homeolog source:\n" + q4.to_string(index=False))
say("\nQ4 timing:\n" + tim.round(3).to_string(index=False))
q4.to_csv(OUT / "q4_homeolog_source.tsv", sep="\t", index=False, float_format="%.4g")
tim.to_csv(OUT / "q4_timing.tsv", sep="\t", index=False, float_format="%.4g")

# ------------------------------------------------------------------ Q2: families and terms
FAMS = sorted({f for s in fam_own.values() for f in s})
fam_sets = {f: np.array([f in x.split(";") for x in t["fam"]]) for f in FAMS}
term_sets = {}
for a, b, i in zip(t.teffA, t.teffB, range(len(t))):
    for term in ipr.get(a, set()) | ipr.get(b, set()):
        term_sets.setdefault(term, []).append(i)
term_desc = ann.drop_duplicates("id").set_index("id")["desc"].to_dict()


def enrich(set_mask, bg_mask, sets, label, min_k=5):
    rows = []
    n = int((set_mask & bg_mask).sum())
    N = int(bg_mask.sum())
    for name, mem in sets.items():
        m = np.zeros(len(t), bool)
        m[mem] = True
        K = int((m & bg_mask).sum())
        if K < min_k:
            continue
        kk = int((m & set_mask & bg_mask).sum())
        p = hypergeom.sf(kk - 1, N, K, n) if kk > 0 else 1.0
        rows.append(dict(set=label, term=name, desc=term_desc.get(name, name), k=kk, n=n, K=K, N=N,
                         fold=(kk / n) / (K / N) if n and K else np.nan, p=p))
    d = pd.DataFrame(rows)
    if len(d):
        d["padj"] = L.bh(d["p"])
    return d


def full(per, tt, k):
    """map per-k hit arrays (on tested subset) back to full-t index."""
    idx = np.flatnonzero(tested)
    out = {}
    for g in G:
        h = np.zeros(len(t), bool)
        h[idx] = per[g]["hit"]
        out[g] = h
    le = t[f"E_lfc_{k}"].to_numpy(float)
    out["E_sig"] = L.is_sig(t[f"E_padj_{k}"], le) & tested
    out["E_up"] = out["E_sig"] & (le > 0)
    out["E_dn"] = out["E_sig"] & (le < 0)
    return out


fam_rows, term_rows, diff_rows = [], [], []
fam_member = {f: np.flatnonzero(v) for f, v in fam_sets.items()}
for k in ("T3", "T2"):
    H = full(*per_k[k], k)
    cls = L.overlap_class({g: H[g] for g in G})
    sets = {f"{g}_hit": H[g] for g in G}
    sets.update({"P37_only": cls == "P37_only", "all_three": cls == "all_three",
                 "P37_not_D": H["P37"] & ~H["D"], "D_not_P37": H["D"] & ~H["P37"],
                 "P37_not_P55": H["P37"] & ~H["P55"], "P55_not_P37": H["P55"] & ~H["P37"],
                 "curvula_sig": H["E_sig"]})
    for d in ("up", "down", "all"):
        dm = H["E_up"] if d == "up" else H["E_dn"] if d == "down" else H["E_sig"]
        for sname, sm in sets.items():
            if sname == "curvula_sig" and d != "all":
                continue
            for bgname, bg in (("tested", tested), ("curvula_sig", H["E_sig"])):
                if sname == "curvula_sig" and bgname == "curvula_sig":
                    continue
                lab = f"{k}|{d}|{sname}|bg={bgname}"
                fr = enrich(sm & dm, bg, fam_member, lab, min_k=3)
                fam_rows.append(fr)
                if bgname == "tested" and sname in ("P37_hit", "D_hit", "P55_hit", "P37_only", "all_three", "P37_not_D") and d != "all":
                    term_rows.append(enrich(sm & dm, bg, term_sets, lab, min_k=5))
    # P37 vs D / P55 discordant-hit family test (within curvula-sig)
    for o in ("D", "P55"):
        a_side = H["P37"] & ~H[o]
        b_side = H[o] & ~H["P37"]
        for f, mem in fam_sets.items():
            a1, b1 = int((a_side & mem).sum()), int((b_side & mem).sum())
            a0, b0 = int((a_side & ~mem).sum()), int((b_side & ~mem).sum())
            if a1 + b1 < 3:
                continue
            orr, p = fisher_exact([[a1, a0], [b1, b0]])
            diff_rows.append(dict(time=k, contrast=f"P37_not_{o} vs {o}_not_P37", family=f,
                                  fam_in_P37side=a1, P37side=a1 + a0, fam_in_otherside=b1, otherside=b1 + b0,
                                  odds_ratio=orr, p=p))
fam_df = pd.concat(fam_rows, ignore_index=True)
fam_df["padj_within_set"] = fam_df.groupby("set")["p"].transform(lambda p: L.bh(p))
fam_df.to_csv(OUT / "q2_family_enrichment.tsv", sep="\t", index=False, float_format="%.4g")
term_df = pd.concat(term_rows, ignore_index=True)
term_df[term_df.padj < 0.05].sort_values(["set", "p"]).to_csv(OUT / "q2_term_enrichment_sig.tsv", sep="\t", index=False, float_format="%.4g")
dd = pd.DataFrame(diff_rows)
dd["padj"] = dd.groupby(["time", "contrast"])["p"].transform(lambda p: L.bh(p))
dd.to_csv(OUT / "q2_family_P37_vs_other.tsv", sep="\t", index=False, float_format="%.4g")
say("\nQ2 family enrichment, T3 P37/D/P55 hits vs tested (padj_within_set<0.05):")
x = fam_df[fam_df.set.str.match(r"T3\|(up|down)\|(P37|D|P55)_hit\|bg=tested") & (fam_df.padj_within_set < 0.05)]
say(x[["set", "term", "k", "K", "fold", "padj_within_set"]].round(4).to_string(index=False))
say("\nQ2 P37-vs-other discordant family tests, padj<0.1:")
say(dd[dd.padj < 0.1].round(4).to_string(index=False) if (dd.padj < 0.1).any() else "  none")

# ------------------------------------------------------------------ Q3a tandem enrichment (triplets)
q3 = []
for k in ("T3", "T2"):
    H = full(*per_k[k], k)
    tb = {g: np.nanmean(np.vstack([t[f"{g}_A_baseMean"].to_numpy(float), t[f"{g}_B_baseMean"].to_numpy(float)]), axis=0) for g in G}
    for c in ("arr_og10", "arr_og50k"):
        for side, tand in (("tef", t[f"tef_tandem_{c}"].to_numpy(bool)), ("curvula", t[f"E_tandem_{c}"].to_numpy(bool))):
            for g in G:
                st = L.decile(tb[g][tested])
                h = H[g][tested]
                y = tand[tested]
                tabs = [(int((h & y & (st == s)).sum()), int((h & ~y & (st == s)).sum()),
                         int((~h & y & (st == s)).sum()), int((~h & ~y & (st == s)).sum())) for s in range(10)]
                orr, p = L.cmh(tabs)
                q3.append(dict(time=k, def_=c, side=side, genotype=g, hits=int(h.sum()), hits_tandem=int((h & y).sum()),
                               bg=int(len(h)), bg_tandem=int(y.sum()), rate_hits=(h & y).sum() / max(h.sum(), 1),
                               rate_bg=y.mean(), OR_MH=orr, p_CMH=p))
q3 = pd.DataFrame(q3).rename(columns={"def_": "array_def"})
q3.to_csv(OUT / "q3a_tandem_triplets.tsv", sep="\t", index=False, float_format="%.4g")
say("\nQ3a tandem enrichment among triplet hits (expression-decile CMH):\n" + q3.round(4).to_string(index=False))

# ------------------------------------------------------------------ Q3a orthogroup framework
gog = genes.dropna(subset=["og"])
own_og = gog[gog.genome == "own"].set_index("gene")
cur_og = gog[gog.genome == "curvula"][["gene", "og"]]
ecx = ec.merge(cur_og, on="gene", how="inner")
og_rows = []
for k in ("T3", "T2"):
    le = ecx[f"lfc_{k}"].to_numpy(float)
    s = L.is_sig(ecx[f"padj_{k}"], le)
    og_up = set(ecx.og[s & (le > 0)])
    og_dn = set(ecx.og[s & (le < 0)])
    og_tested = set(ecx.og[~ecx[f"padj_{k}"].isna()])
    for g in G:
        d = tde[g].merge(own_og[["og", "arr_og10", "arr_og50k"]], left_on="gene", right_index=True, how="inner")
        d = d[~d[f"padj_{k}"].isna() & d.og.isin(og_tested)].copy()
        l = d[f"lfc_{k}"].to_numpy(float)
        sg = L.is_sig(d[f"padj_{k}"], l)
        shared = (sg & (l > 0) & d.og.isin(og_up).to_numpy()) | (sg & (l < 0) & d.og.isin(og_dn).to_numpy())
        st = L.decile(d["baseMean"].to_numpy(float))
        for c in ("arr_og10", "arr_og50k"):
            y = (d[c] != "").to_numpy()
            for cname, case, ctrl in (("shared_vs_all", shared, ~shared), ("shared_vs_DEnotshared", shared, sg & ~shared),
                                      ("DE_vs_notDE", sg, ~sg)):
                tabs = []
                for s_ in range(10):
                    m = st == s_
                    tabs.append((int((case & y & m).sum()), int((case & ~y & m).sum()), int((ctrl & y & m).sum()), int((ctrl & ~y & m).sum())))
                orr, p = L.cmh(tabs)
                og_rows.append(dict(time=k, genotype=g, array_def=c, contrast=cname, n_case=int(case.sum()),
                                    case_tandem=int((case & y).sum()), n_ctrl=int(ctrl.sum()), ctrl_tandem=int((ctrl & y).sum()),
                                    rate_case=(case & y).sum() / max(case.sum(), 1), rate_ctrl=(ctrl & y).sum() / max(ctrl.sum(), 1),
                                    OR_MH=orr, p_CMH=p))
        if k == "T3":
            d.assign(shared=shared, sig=sg)[["gene", "og", "baseMean", f"lfc_{k}", f"padj_{k}", "sig", "shared", "arr_og10", "arr_og50k"]].to_csv(
                OUT / f"q3a_og_framework_{g}_{k}.tsv.gz", sep="\t", index=False, float_format="%.4g")
og_df = pd.DataFrame(og_rows)
og_df.to_csv(OUT / "q3a_tandem_og_framework.tsv", sep="\t", index=False, float_format="%.4g")
say("\nQ3a orthogroup framework (arr_og10):\n" + og_df[og_df.array_def == "arr_og10"].round(4).to_string(index=False))

# OG framework P37 vs D shared-tandem difference: tandem genes among shared, P37 vs D (gene sets overlap; descriptive)
t.to_csv(OUT / "triplet_table.tsv.gz", sep="\t", index=False, float_format="%.4g")
say("done")
