#!/usr/bin/env python3
"""P55 focus, steps 2-7 downstream of the pronghorn jobs (2026-10-07). Rules: analysis/p55_focus/CONTRASTS.md.

Inputs (analysis/p55_focus/jobs/, copied from pronghorn ~/scratch/data/Teff/p55_focus_20261007/out):
  joint/joint_{baseline,noharvest,dropoff,fcadj}.tsv.gz, joint/contrast_counts.tsv, heb/heb_interaction_T3.csv
Other inputs: analysis/rna_v2/de_simple_v2/DE_simple_*.csv, analysis/ecurv/{triplets.tsv,DE_simple_Ecurvula.csv,
  teff_marker.keep.tsv}, analysis/v09_reviewer_checks/refit/DE_dropE33_Ecurvula.csv,
  analysis/gene_model_evidence/inputs/hap1_annot.tsv, analysis/sens_t2_diel/harvest_sensitive_T0DE_union.txt,
  analysis/p55_focus/inputs/T10_P37_stable_genes.csv (diel 1,423), analysis/heb_inputs/P3_simple_*.csv
Outputs: analysis/p55_focus/*.tsv and report.txt
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom, rankdata, spearmanr

R = Path(__file__).resolve().parents[2]
OUT = R / "analysis/p55_focus"
JOB = OUT / "jobs"
GEN = ["D", "P37", "P55"]
FLOOR = 0.5
SEED = 20261007
N_BOOT = 2000
log = []


def say(s=""):
    log.append(s)
    print(s)


# ---------------------------------------------------------------- pure helpers (tested)
def bh(p):
    """Benjamini-Hochberg adjusted p-values (NaN kept as NaN)."""
    p = np.asarray(p, float)
    out = np.full(p.shape, np.nan)
    ok = ~np.isnan(p)
    q = p[ok]
    n = len(q)
    if n == 0:
        return out
    o = np.argsort(q)
    r = q[o] * n / np.arange(1, n + 1)
    r = np.minimum.accumulate(r[::-1])[::-1]
    adj = np.empty(n)
    adj[o] = np.minimum(r, 1)
    out[ok] = adj
    return out


def classify(e, r, floor=FLOOR):
    """P55-specific class from the P55 effect e and the reference effect r (CONTRASTS.md).

    opposite   : signs differ and both |e|, |r| >= floor
    amplified  : otherwise |e| > |r|
    attenuated : otherwise |e| <= |r|
    """
    e = np.asarray(e, float)
    r = np.asarray(r, float)
    opp = (np.sign(e) != np.sign(r)) & (np.abs(e) >= floor) & (np.abs(r) >= floor)
    return np.where(opp, "opposite", np.where(np.abs(e) > np.abs(r), "amplified", "attenuated"))


def dominant_direction(cls, e, r):
    """'up'/'down' = sign of the dominant drought response: e for amplified/opposite, r for attenuated."""
    v = np.where(np.asarray(cls) == "attenuated", np.asarray(r, float), np.asarray(e, float))
    return np.where(v > 0, "up", "down")


def enrich(set_genes, bg_genes, ann, min_k=5):
    """One-sided hypergeometric P(X >= k) per term with K >= min_k background genes; BH within the call."""
    bg = set(bg_genes)
    s = set(set_genes) & bg
    a = ann[ann["gene"].isin(bg)].drop_duplicates(["gene", "id"])
    N, n = len(bg), len(s)
    rows = []
    desc = a.groupby("id")["desc"].first()
    for term, genes in a.groupby("id")["gene"]:
        K = len(genes)
        if K < min_k:
            continue
        k = int(genes.isin(s).sum())
        rows.append(dict(id=term, desc=desc[term], k=k, K=K, n=n, N=N,
                         fold=(k / n) / (K / N) if n else np.nan,
                         p=hypergeom.sf(k - 1, N, K, n) if n else 1.0))
    res = pd.DataFrame(rows, columns=["id", "desc", "k", "K", "n", "N", "fold", "p"])
    res["padj"] = bh(res["p"].to_numpy()) if len(res) else []
    return res.sort_values("p").reset_index(drop=True)


def tested_mask(le, pe, pairs):
    """Triplets with finite curvula LFC and padj and, for every genotype, finite A and B LFC and padj."""
    ok = np.isfinite(le) & ~np.isnan(pe)
    for la, pa, lb, pb in pairs:
        ok &= np.isfinite(la) & np.isfinite(lb) & ~np.isnan(pa) & ~np.isnan(pb)
    return ok


def _spearman_cols(x, Y):
    """Spearman rho of vector x with each column of Y (average ranks)."""
    rx = rankdata(x)
    rx = (rx - rx.mean()) / rx.std()
    out = []
    for j in range(Y.shape[1]):
        ry = rankdata(Y[:, j])
        ry = (ry - ry.mean()) / ry.std()
        out.append(float(np.mean(rx * ry)))
    return np.array(out)


def rho_table(le, lfc):
    """rho(curvula, A), rho(curvula, B) and their mean per genotype. lfc = {g: (A, B)}."""
    rows = {}
    for g, (la, lb) in lfc.items():
        ra, rb = _spearman_cols(le, np.c_[la, lb])
        rows[g] = (ra, rb, (ra + rb) / 2)
    return rows


def bootstrap_rho_diff(le, lfc, focal="P55", n_boot=N_BOOT, seed=SEED):
    """Paired triplet bootstrap: same resampled triplet indices for every genotype.

    Returns {(other, stat): (observed diff, lo, hi, boot array)} with stat in A, B, mean and
    diff = rho(focal) - rho(other); percentile 95 % CI."""
    rng = np.random.default_rng(seed)
    n = len(le)
    obs = rho_table(le, lfc)
    others = [g for g in lfc if g != focal]
    boots = {(o, s): np.empty(n_boot) for o in others for s in range(3)}
    for b in range(n_boot):
        i = rng.integers(0, n, n)
        t = rho_table(le[i], {g: (a[i], bb[i]) for g, (a, bb) in lfc.items()})
        for o in others:
            for s in range(3):
                boots[(o, s)][b] = t[focal][s] - t[o][s]
    names = ["A", "B", "mean"]
    out = {}
    for (o, s), arr in boots.items():
        d = obs[focal][s] - obs[o][s]
        lo, hi = np.percentile(arr, [2.5, 97.5])
        out[(o, names[s])] = (d, lo, hi, arr)
    return obs, out


def origin_slope(y, x):
    """Least-squares slope of y on x through the origin (global response scaling)."""
    y = np.asarray(y, float); x = np.asarray(x, float)
    return float(np.sum(x * y) / np.sum(x * x))


def concordance(beta, padj_joint, lfc, padj_pg):
    """Joint vs per-genotype: n shared, Spearman rho of LFC, same-sign share among genes padj<0.05 in both."""
    ok = np.isfinite(beta) & np.isfinite(lfc)
    rho = spearmanr(beta[ok], lfc[ok])[0]
    both = ok & (padj_joint < 0.05) & (padj_pg < 0.05)
    same = float(np.mean(np.sign(beta[both]) == np.sign(lfc[both]))) if both.any() else np.nan
    return int(ok.sum()), float(rho), int(both.sum()), same


# ---------------------------------------------------------------- analysis
def load_joint(v):
    return pd.read_csv(JOB / f"joint/joint_{v}.tsv.gz", sep="\t").set_index("gene")


def annotate_contrast_assessments(counts):
    """Separate the frozen plan from the study's review adjudication (Q27.5).

    These recorded decisions are not a newly invented numeric gate. The
    off-flowcell omission changes both replicate composition and run layout.
    """
    planned = {("T2", "a"): "usable with caveat", ("T2", "b"): "confounded", ("T2", "c"): "confounded",
               ("T3", "a"): "usable contrast", ("T3", "b"): "usable contrast", ("T3", "c"): "usable contrast"}
    final = {**planned, ("T2", "a"): "descriptive; harvest/run sensitive",
             ("T3", "b"): "baseline, replicate-sensitive estimate",
             ("T3", "c"): "baseline, replicate-sensitive estimate"}
    verdict = {("T2", "a"): "not robust", ("T2", "b"): "not interpretable; run-confounded",
               ("T2", "c"): "not interpretable; run-confounded",
               ("T3", "a"): "passed; single-library-omission sensitive",
               ("T3", "b"): "failed", ("T3", "c"): "failed"}
    result = counts.copy()
    keys = list(zip(result["time"], result["contrast"]))
    result["category"] = [final[k] for k in keys]
    result["planned_category"] = [planned[k] for k in keys]
    result["dropoff_robustness"] = [verdict[k] for k in keys]
    return result


def main():
    ann = pd.read_csv(R / "analysis/gene_model_evidence/inputs/hap1_annot.tsv", sep="\t", header=None,
                      names=["gene", "id", "desc"], quoting=3)
    harv = set((R / "analysis/sens_t2_diel/harvest_sensitive_T0DE_union.txt").read_text().split())
    diel = set(pd.read_csv(OUT / "inputs/T10_P37_stable_genes.csv")["gene"])
    assert len(harv) == 6193 and len(diel) == 1423   # rev2: harvest set re-derived on 71 libraries (6,152 on 72); 1,423 fixed (Q28.5)
    J = {v: load_joint(v) for v in ["baseline", "noharvest", "dropoff", "fcadj"] if (JOB / f"joint/joint_{v}.tsv.gz").exists()}
    jb = J["baseline"]
    pg = {g: pd.read_csv(R / f"analysis/rna_v2/de_simple_v2/DE_simple_{g}.csv").set_index("gene") for g in GEN}

    # ---- concordance gate
    say("== concordance: joint beta vs per-genotype de_simple_v2 (gate: rho >= 0.90 and same sign >= 95 % at T2/T3) ==")
    rows, gate = [], True
    for g in GEN:
        p = pg[g].reindex(jb.index)
        for k in range(4):
            n, rho, nb, same = concordance(jb[f"beta_{g}_T{k}"].to_numpy(), jb[f"padj_{g}_T{k}"].to_numpy(),
                                           p[f"lfc_T{k}"].to_numpy(), p[f"padj_T{k}"].to_numpy())
            sj = ((jb[f"padj_{g}_T{k}"] < 0.05) & (jb[f"beta_{g}_T{k}"].abs() >= 1)).sum()
            sp = ((p[f"padj_T{k}"] < 0.05) & (p[f"lfc_T{k}"].abs() >= 1)).sum()
            passed = (rho >= 0.90 and same >= 0.95) if k >= 2 else None
            if passed is False:
                gate = False
            rows.append(dict(genotype=g, time=f"T{k}", n=n, rho=rho, n_sig_both=nb, same_sign=same,
                             DE_joint=int(sj), DE_pergenotype=int(sp), gate=passed))
            say(f"  {g:4s} T{k} n {n} rho {rho:.3f} | sig in both {nb} same sign {same:.4f} | "
                f"DE (padj<0.05 & |LFC|>=1) joint {sj} vs per-genotype {sp}" + ("" if passed is None else f" | gate {'PASS' if passed else 'FAIL'}"))
    pd.DataFrame(rows).to_csv(OUT / "concordance_joint_vs_pergenotype.tsv", sep="\t", index=False, float_format="%.4f")
    disp = pd.read_csv(JOB / "joint/pergenotype_dispersions.tsv.gz", sep="\t").set_index("gene")
    dj = jb["dispersion"].reindex(disp.index)
    say("  dispersion median: joint {:.4f} | per-genotype D {:.4f} P37 {:.4f} P55 {:.4f}".format(
        dj.median(), *[disp[f"disp_{g}"].median() for g in GEN]))
    for g in GEN:
        say(f"    log2(joint / {g}) dispersion: median {np.nanmedian(np.log2(dj / disp[f'disp_{g}'])):+.3f}")
    if not gate:
        say("\n!! concordance gate FAILED -> stop; downstream not reported")
        (OUT / "report.txt").write_text("\n".join(log) + "\n")
        return 1

    # ---- contrast counts + diel overlap
    cc = pd.read_csv(JOB / "joint/contrast_counts.tsv", sep="\t")
    say("\n== contrast counts (padj<0.05 Wald | lfcThreshold=1) ==")
    diel_rows = []
    for v, t in J.items():
        for k in (2, 3):
            for c in "abc":
                tag = f"{c}_T{k}"
                s = t[f"padj_{tag}"] < 0.05
                diel_rows.append(dict(variant=v, contrast=c, time=f"T{k}", n_padj=int(s.sum()),
                                      in_diel=int((s & t.index.isin(diel)).sum()),
                                      in_harvest=int((s & t.index.isin(harv)).sum()),
                                      n_padj_excl_diel=int((s & ~t.index.isin(diel)).sum())))
    dd = pd.DataFrame(diel_rows)
    cc = cc.merge(dd[["variant", "contrast", "time", "in_diel", "n_padj_excl_diel"]], on=["variant", "contrast", "time"])
    cc = annotate_contrast_assessments(cc)
    cc.to_csv(OUT / "contrast_counts.tsv", sep="\t", index=False)
    for _, r in cc.iterrows():
        say(f"  {r.variant:9s} ({r.contrast}) {r.time} tested {r.tested:6d} | padj {r.n_padj:5d} (up {r.up} / down {r.down}) | "
            f"lfcT1 {r.n_lfcThreshold1:4d} | in harvest {r.n_in_harvest} | in diel {r.in_diel} | {r.category}")

    # ---- global response scaling at T3 (descriptive): is P55's response a uniformly smaller copy?
    say("\n== T3 response scaling (genes padj<0.05 in both D and P37 joint betas; slope through origin) ==")
    sc_rows = []
    both = (jb["padj_D_T3"] < 0.05) & (jb["padj_P37_T3"] < 0.05)
    for v, t in J.items():
        b = (t["padj_D_T3"] < 0.05) & (t["padj_P37_T3"] < 0.05)
        ref = t.loc[b, ["beta_D_T3", "beta_P37_T3"]].mean(axis=1)
        row = dict(variant=v, n=int(b.sum()), slope_P55_on_ref=origin_slope(t.loc[b, "beta_P55_T3"], ref),
                   slope_D_on_P37=origin_slope(t.loc[b, "beta_D_T3"], t.loc[b, "beta_P37_T3"]),
                   slope_P37_on_D=origin_slope(t.loc[b, "beta_P37_T3"], t.loc[b, "beta_D_T3"]),
                   rho_P55_ref=spearmanr(t.loc[b, "beta_P55_T3"], ref)[0])
        sc_rows.append(row)
        say(f"  {v:9s} n {row['n']} | slope P55 on mean(D,P37) {row['slope_P55_on_ref']:.3f} | D on P37 {row['slope_D_on_P37']:.3f} | "
            f"P37 on D {row['slope_P37_on_D']:.3f} | rho P55~ref {row['rho_P55_ref']:.3f}")
    pd.DataFrame(sc_rows).to_csv(OUT / "response_scaling_T3.tsv", sep="\t", index=False, float_format="%.4f")

    # ---- P55-specific responders
    say("\n== P55-specific responders ==")
    sets = {}
    summ = []
    for lab, k, con, ref in [("T3_c", 3, "c", ["D", "P37"]), ("T2_a", 2, "a", ["D"])]:
        t = jb
        s = t[f"padj_{con}_T{k}"] < 0.05
        e = t[f"beta_P55_T{k}"]
        r = t[[f"beta_{g}_T{k}" for g in ref]].mean(axis=1)
        cls = classify(e[s], r[s])
        d = pd.DataFrame({"class": cls, "direction": dominant_direction(cls, e[s], r[s]),
                          "beta_P55": e[s], "beta_ref": r[s],
                          "beta_D": t.loc[s, f"beta_D_T{k}"], "beta_P37": t.loc[s, f"beta_P37_T{k}"],
                          "lfc_contrast": t.loc[s, f"lfc_{con}_T{k}"], "padj_contrast": t.loc[s, f"padj_{con}_T{k}"],
                          "padjLFC1_contrast": t.loc[s, f"padjLFC1_{con}_T{k}"]}, index=t.index[s])
        if con == "c":
            d["sig_a_and_b"] = (t.loc[s, f"padj_a_T{k}"] < 0.05) & (t.loc[s, f"padj_b_T{k}"] < 0.05)
            d["ref_same_sign"] = np.sign(d["beta_D"]) == np.sign(d["beta_P37"])
        d["harvest"] = d.index.isin(harv)
        d["diel"] = d.index.isin(diel)
        for v in ("noharvest", "dropoff", "fcadj"):
            if v in J:
                tv = J[v].reindex(d.index)
                d[f"sig_{v}"] = (tv[f"padj_{con}_T{k}"] < 0.05) & (np.sign(tv[f"lfc_{con}_T{k}"]) == np.sign(d["lfc_contrast"]))
        d.index.name = "gene"
        d.to_csv(OUT / f"p55_specific_{lab}.tsv", sep="\t", float_format="%.4g")
        sets[lab] = d
        for c in ["amplified", "attenuated", "opposite"]:
            for dr in ["up", "down"]:
                x = d[(d["class"] == c) & (d["direction"] == dr)]
                row = dict(set=lab, cls=c, direction=dr, n=len(x), harvest=int(x["harvest"].sum()), diel=int(x["diel"].sum()))
                for v in ("noharvest", "dropoff", "fcadj"):
                    if f"sig_{v}" in x:
                        row[f"kept_{v}"] = int(x[f"sig_{v}"].sum())
                if "sig_a_and_b" in x:
                    row["sig_a_and_b"] = int(x["sig_a_and_b"].sum())
                    row["ref_same_sign"] = int(x["ref_same_sign"].sum())
                summ.append(row)
        say(f"  {lab}: {len(d)} genes | " + ", ".join(f"{c} {int((d['class'] == c).sum())}" for c in ["amplified", "attenuated", "opposite"]))
    sm = pd.DataFrame(summ)
    sm.to_csv(OUT / "p55_specific_summary.tsv", sep="\t", index=False)
    say(sm.to_string(index=False))

    # ---- enrichment
    say("\n== enrichment of P55-specific sets (one-sided hypergeometric, K>=5, BH within set x direction) ==")
    bg_all = jb.index[jb["padj_c_T3"].notna()]
    en = []
    for lab, d in sets.items():
        con = "c" if lab == "T3_c" else "a"
        k = 3 if lab == "T3_c" else 2
        bg0 = jb.index[jb[f"padj_{con}_T{k}"].notna()]
        for c in ["amplified", "attenuated", "opposite"]:
            for dr in ["up", "down"]:
                genes = d.index[(d["class"] == c) & (d["direction"] == dr)]
                for bgl, bg, gs in [("all", bg0, genes), ("noHarvest", bg0[~bg0.isin(harv)], genes[~genes.isin(harv)])]:
                    if len(gs) == 0:
                        continue
                    e = enrich(gs, bg, ann)
                    e.insert(0, "background", bgl)
                    e.insert(0, "direction", dr)
                    e.insert(0, "cls", c)
                    e.insert(0, "set", lab)
                    en.append(e)
                    top = e[(e["padj"] < 0.05)].head(5)
                    say(f"  {lab} {c:10s} {dr:4s} {bgl:9s} n {len(set(gs) & set(bg)):4d} bg {len(bg)} | padj<0.05 terms {int((e['padj'] < 0.05).sum())}"
                        + "".join(f"\n      {x.id:11s} {str(x.desc)[:50]:50s} {x.k}/{x.K} x{x.fold:.1f} padj {x.padj:.2g}" for x in top.itertuples()))
    ent = pd.concat(en, ignore_index=True)
    ent.to_csv(OUT / "enrichment_p55_specific.tsv", sep="\t", index=False, float_format="%.4g")
    ent[ent["padj"] < 0.05].to_csv(OUT / "enrichment_p55_specific_sig.tsv", sep="\t", index=False, float_format="%.4g")
    say(f"  background T3 (c): {len(bg_all)} genes")

    # ---- curvula similarity
    say("\n== P55 vs E. curvula: T3 Spearman rho, paired triplet bootstrap (2,000, seed 20261007) ==")
    tri = pd.read_csv(R / "analysis/ecurv/triplets.tsv", sep="\t")
    rho_rows = []
    for elab, ef in [("with_E_3_Rep3", R / "analysis/ecurv/DE_simple_Ecurvula.csv"),
                     ("without_E_3_Rep3", R / "analysis/v09_reviewer_checks/refit/DE_dropE33_Ecurvula.csv")]:
        ec = pd.read_csv(ef).set_index("gene")
        le = ec["lfc_T3"].reindex(tri["ecurv"]).to_numpy(float)
        pe = ec["padj_T3"].reindex(tri["ecurv"]).to_numpy(float)
        arr = {g: [pg[g][c].reindex(tri[col]).to_numpy(float) for col in ("teffA", "teffB") for c in ("lfc_T3", "padj_T3")] for g in GEN}
        ok = tested_mask(le, pe, [(a[0], a[1], a[2], a[3]) for a in arr.values()])
        lfc = {g: (arr[g][0][ok], arr[g][2][ok]) for g in GEN}
        obs, bt = bootstrap_rho_diff(le[ok], lfc)
        say(f"  {elab}: identical triplets n {int(ok.sum())}")
        for g in GEN:
            say(f"    {g:4s} rho A {obs[g][0]:.3f} B {obs[g][1]:.3f} mean {obs[g][2]:.3f}")
            rho_rows.append(dict(curvula=elab, n=int(ok.sum()), genotype=g, rho_A=obs[g][0], rho_B=obs[g][1], rho_mean=obs[g][2]))
        for (o, s), (d, lo, hi, _) in bt.items():
            say(f"    rho(P55) - rho({o}) [{s}] {d:+.3f} [{lo:+.3f}, {hi:+.3f}]")
            rho_rows.append(dict(curvula=elab, n=int(ok.sum()), genotype=f"P55-{o}", stat=s, diff=d, ci_lo=lo, ci_hi=hi))
    pd.DataFrame(rho_rows).to_csv(OUT / "rho_curvula_bootstrap.tsv", sep="\t", index=False, float_format="%.4f")

    # ---- HEB interaction
    hf = JOB / "heb/heb_interaction_T3.csv"
    if hf.exists():
        say("\n== HEB genotype interaction at T3 (quasibinomial, clean pairs) ==")
        h = pd.read_csv(hf)
        hs = pd.read_csv(JOB / "heb/heb_interaction_summary.tsv", sep="\t")
        say(hs.to_string(index=False))
        hk = h[h["p_c_T3"].notna() & ~h["lost_v2"]].set_index("pair")
        for g in GEN:
            p3 = pd.read_csv(R / f"analysis/heb_inputs/P3_simple_{g}.csv").set_index("pair")["coef_T3"].reindex(hk.index)
            ok = p3.notna()
            say(f"  joint beta_{g}_T3 vs P3_simple coef_T3: n {int(ok.sum())} rho {spearmanr(hk.loc[ok, f'beta_{g}_T3'], p3[ok])[0]:.3f}")
        hs.to_csv(OUT / "heb_interaction_summary.tsv", sep="\t", index=False, float_format="%.4f")

    # ---- marker sanity (rule 4)
    say("\n== marker sanity, joint model T3 beta (median per family) ==")
    mk = pd.read_csv(R / "analysis/ecurv/teff_marker.keep.tsv", sep="\t", header=None, names=["gene", "family", "pid", "cov"])
    dehyd = set(ann.loc[ann["id"].str.contains("IPR000167") | ann["desc"].astype(str).str.contains("Dehydrin"), "gene"])
    fams = {"dehydrin": (dehyd, "up"), "P5CS": (set(mk.loc[mk.family == "P5CS", "gene"]), "up"),
            "RBCS": (set(mk.loc[mk.family == "RBCS", "gene"]), "down")}
    mrows, allpass = [], True
    for v in ("baseline", "dropoff"):
        if v not in J:
            continue
        t = J[v]
        for f, (genes, exp) in fams.items():
            gi = [x for x in genes if x in t.index]
            for g in GEN:
                med = float(np.nanmedian(t.loc[gi, f"beta_{g}_T3"]))
                ok = med > 0 if exp == "up" else med < 0
                if f in ("dehydrin", "RBCS") and v == "baseline" and not ok:
                    allpass = False
                mrows.append(dict(variant=v, family=f, expected=exp, n_genes=len(gi), genotype=g, median_beta_T3=med, pass_=ok))
                say(f"  {v:9s} {f:8s} ({exp}, n {len(gi)}) {g:4s} median {med:+.2f} {'PASS' if ok else 'FAIL'}")
    pd.DataFrame(mrows).rename(columns={"pass_": "pass"}).to_csv(OUT / "marker_check.tsv", sep="\t", index=False, float_format="%.3f")
    say(f"  marker check (dehydrin up, RBCS down, all genotypes, baseline): {'PASS' if allpass else 'FAIL'}")
    (OUT / "report.txt").write_text("\n".join(log) + "\n")
    return 0


if __name__ == "__main__":
    import sys
    if sys.argv[1:] == ["--refresh-assessments"]:
        path = OUT / "contrast_counts.tsv"
        annotate_contrast_assessments(pd.read_csv(path, sep="\t")).to_csv(path, sep="\t", index=False)
    else:
        raise SystemExit(main())
