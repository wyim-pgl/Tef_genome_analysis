#!/usr/bin/env python3
"""P55 focus, review round rev1 (2026-10-07). Downstream of the rev1 pronghorn jobs; rules in
analysis/p55_focus/CONTRASTS.md (amendment "rev1") and README.md section "rev1".

Analyses (finding IDs of manuscript/review_rounds/v4.0-p55_log.md, section rev1):
  A    pairwise, selection-independent amplitude ratios at T3 (genes selected on the third genotype), gene bootstrap
       CIs, refit variants, per-genotype fits and single-library omission (LOO) ranges   -> rev1_amplitude_ratios.tsv
  B1   response scaling on an expression-defined universe: origin / intercept OLS, Deming (constant error ratio) and
       York (per-gene SE) errors-in-variables fits, all / induced / repressed            -> rev1_scaling_fits.tsv
       gene-level residual tests after scaling (both genotypes' SEs and the slope variance), BH
                                                                                         -> rev1_scaling_residuals.tsv.gz,
                                                                                            rev1_residual_summary.tsv
  B13  slope sensitivity with a fixed universe and with a reselected universe            -> rev1_slope_sensitivity.tsv
  B5   genotype-specific dispersion: per-genotype fits combined by a Wald z, and two-genotype DESeq2 fits
                                                                                         -> rev1_dispersion_sensitivity.tsv
  C1   single-library omission at T3 for contrasts a/b/c                                 -> rev1_loo_contrasts.tsv
  B9   single-library omission for the rho differences (24 v0.9 LOO refits)              -> rev1_rho_loo.tsv
  B10  HEB interaction diagnostics and robustness                                        -> rev1_heb_diagnostics.tsv,
                                                                                            rev1_heb_robustness.tsv
  B8/C6 amplified split, candidate evidence audit and priority                           -> rev1_candidates.tsv,
                                                                                            rev1_candidate_summary.tsv
  B11  category differences in scaling residuals (expression and reference effect as covariates; tandem blocks
       collapsed as a sensitivity)                                                       -> rev1_category_residuals.tsv
  C3   targeted T2 marker families (descriptive), per-library plot                       -> rev1_t2_markers.tsv,
                                                                                            rev1_t2_markers_libraries.tsv,
                                                                                            rev1_t2_markers.png
Inputs: analysis/p55_focus/jobs/joint/*.tsv.gz (job 6190714; rev2, 71 libraries: 6192407); analysis/p55_focus/jobs/rev1/ (jobs 6191693 per-genotype,
6191694 HEB, 6191695 LOO; rev2: 6192409, 6192410, 6192411; per-gene files git-ignored, sha256 in jobs/rev1/MANIFEST.tsv); see main() for the rest.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm, spearmanr

try:  # scipy >= 1.7
    from scipy.stats import binomtest as _binomtest

    def binom_test(k, n):
        return _binomtest(k, n).pvalue
except ImportError:  # pragma: no cover
    from scipy.stats import binom_test

R = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(R / "scripts/p55_focus"))
import p55_focus as pf  # noqa: E402

OUT = R / "analysis/p55_focus"
JOB = OUT / "jobs"
REV = JOB / "rev1"
GEN = ["D", "P37", "P55"]
SEED = 20261007
N_BOOT = 2000
PAIRS = [("P55", "D", "P37"), ("P55", "P37", "D"), ("D", "P37", "P55")]     # (numerator, denominator, selector)
DROP_OFF = ["DC_0_Rep3", "DC_3_Rep2", "P37_3_Rep1", "P37_3_Rep2", "P55_2_Rep1", "P55_2_Rep2"]
log = []


def say(s=""):
    log.append(str(s))
    print(s)


# ================================================================ pure helpers (tested in tests/test_p55_focus.py)
def amplitude_ratio(bx, by, bz, padj_z, lfc_min=1.0, direction="all"):
    """Ratio of mean sign-aligned responses of x and y over genes selected on a third genotype z.

    Selection: padj_z < 0.05 and |b_z| >= lfc_min; sign = sign(b_z) (so selection noise is independent of x and y).
    direction 'induced' / 'repressed' keeps genes with b_z > 0 / < 0. Returns (ratio, n, mean_x, mean_y, aligned x, y)."""
    bx, by, bz, pz = (np.asarray(v, float) for v in (bx, by, bz, padj_z))
    s = np.isfinite(bx) & np.isfinite(by) & np.isfinite(bz) & (pz < 0.05) & (np.abs(bz) >= lfc_min)
    if direction == "induced":
        s &= bz > 0
    elif direction == "repressed":
        s &= bz < 0
    sg = np.sign(bz[s])
    ax, ay = sg * bx[s], sg * by[s]
    mx, my = float(ax.mean()), float(ay.mean())
    return mx / my, int(s.sum()), mx, my, ax, ay


def bootstrap_ratio(ax, ay, n_boot=N_BOOT, seed=SEED):
    """Percentile 95 % CI of mean(ax) / mean(ay), resampling genes (paired)."""
    rng = np.random.default_rng(seed)
    n = len(ax)
    i = rng.integers(0, n, (n_boot, n))
    r = ax[i].mean(axis=1) / ay[i].mean(axis=1)
    lo, hi = np.percentile(r, [2.5, 97.5])
    return float(lo), float(hi)


def york_fit(x, y, sx, sy, intercept=True, tol=1e-10, max_iter=200):
    """York (2004) errors-in-variables straight line with per-point SEs (no x-y error correlation).

    Returns dict slope, intercept, se (analytic), mswd, se_scaled (= se * sqrt(max(mswd, 1))), n_iter.
    With intercept=False the line is forced through the origin (centring terms set to zero)."""
    x, y, sx, sy = (np.asarray(v, float) for v in (x, y, sx, sy))
    wx, wy = 1 / sx ** 2, 1 / sy ** 2
    b = float(np.polyfit(x, y, 1)[0]) if intercept else float(np.sum(x * y) / np.sum(x * x))
    for it in range(1, max_iter + 1):
        W = wx * wy / (wx + b * b * wy)
        X = np.sum(W * x) / np.sum(W) if intercept else 0.0
        Y = np.sum(W * y) / np.sum(W) if intercept else 0.0
        U, V = x - X, y - Y
        beta = W * (U / wy + b * V / wx)
        b_new = float(np.sum(W * beta * V) / np.sum(W * beta * U))
        if abs(b_new - b) < tol:
            b = b_new
            break
        b = b_new
    W = wx * wy / (wx + b * b * wy)
    X = np.sum(W * x) / np.sum(W) if intercept else 0.0
    Y = np.sum(W * y) / np.sum(W) if intercept else 0.0
    beta = W * ((x - X) / wy + b * (y - Y) / wx)
    xa = X + beta
    u = xa - (np.sum(W * xa) / np.sum(W) if intercept else 0.0)
    se = float(np.sqrt(1 / np.sum(W * u * u)))
    a = float(Y - b * X)
    dof = len(x) - (2 if intercept else 1)
    mswd = float(np.sum(W * (y - a - b * x) ** 2) / dof)
    return dict(slope=b, intercept=a, se=se, mswd=mswd, se_scaled=se * np.sqrt(max(mswd, 1.0)), n_iter=it)


def deming_fit(x, y, lam, intercept=True):
    """Deming regression with a constant error-variance ratio lam = var(err_y) / var(err_x)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    if intercept:
        xm, ym = x.mean(), y.mean()
    else:
        xm = ym = 0.0
    sxx = np.mean((x - xm) ** 2)
    syy = np.mean((y - ym) ** 2)
    sxy = np.mean((x - xm) * (y - ym))
    b = (syy - lam * sxx + np.sqrt((syy - lam * sxx) ** 2 + 4 * lam * sxy ** 2)) / (2 * sxy)
    return float(b), float(ym - b * xm)


def ols_fit(x, y, intercept=True):
    x, y = np.asarray(x, float), np.asarray(y, float)
    if intercept:
        b, a = np.polyfit(x, y, 1)
        return float(b), float(a)
    return float(np.sum(x * y) / np.sum(x * x)), 0.0


def scaling_residual_z(x, y, sx, sy, slope, var_slope):
    """Residual of y from slope * x (through the origin) with its SE: var = sy^2 + slope^2 sx^2 + x^2 var(slope)."""
    x, y, sx, sy = (np.asarray(v, float) for v in (x, y, sx, sy))
    res = y - slope * x
    se = np.sqrt(sy ** 2 + slope ** 2 * sx ** 2 + x ** 2 * var_slope)
    return res, se, res / se


def wald_diff(est, se):
    """Two-sided Wald p from an estimate and its SE."""
    return 2 * norm.sf(np.abs(np.asarray(est, float) / np.asarray(se, float)))


def greater_abs_p(est, se, thr=1.0):
    """DESeq2 altHypothesis = 'greaterAbs' p value for |est| > thr."""
    est, se = np.asarray(est, float), np.asarray(se, float)
    return np.minimum(1.0, 2 * norm.sf(np.abs(est), loc=thr, scale=se))


def amplified_subclass(e, r, b_d, b_p37):
    """Split of the frozen 'amplified' class: reference-discordant (D and P37 disagree in sign), else sub-floor sign
    reversal (P55 and reference differ in sign; not 'opposite' only because one is below the 0.5 floor), else
    same-direction amplification."""
    e, r, b_d, b_p37 = (np.asarray(v, float) for v in (e, r, b_d, b_p37))
    return np.where(np.sign(b_d) != np.sign(b_p37), "reference-discordant",
                    np.where(np.sign(e) != np.sign(r), "sub-floor sign reversal", "same-direction amplification"))


def tandem_blocks(seqid, start, gap=50_000):
    """Block id per gene: genes on the same sequence whose starts are <= gap bp apart (sorted) share a block."""
    df = pd.DataFrame({"seqid": np.asarray(seqid), "start": np.asarray(start, float)})
    order = df.sort_values(["seqid", "start"]).index
    blk = np.empty(len(df), int)
    cur, prev_s, prev_p = -1, None, None
    for i in order:
        s, p = df.at[i, "seqid"], df.at[i, "start"]
        if s != prev_s or p - prev_p > gap:
            cur += 1
        blk[i] = cur
        prev_s, prev_p = s, p
    return blk


def member_effect(z, member, covars):
    """OLS coefficient of a 0/1 member indicator on z with covariates; returns (coef, se, t, p, n_member)."""
    z = np.asarray(z, float)
    m = np.asarray(member, float)
    X = np.column_stack([np.ones(len(z)), m] + [np.asarray(c, float) for c in covars])
    beta, *_ = np.linalg.lstsq(X, z, rcond=None)
    res = z - X @ beta
    dof = len(z) - X.shape[1]
    s2 = float(res @ res / dof)
    cov = s2 * np.linalg.pinv(X.T @ X)
    se = float(np.sqrt(cov[1, 1]))
    t = float(beta[1] / se)
    return float(beta[1]), se, t, float(2 * norm.sf(abs(t))), int(m.sum())


def replicate_amplitude(lib_log2, ctrl_log2, bz, padj_z, lfc_min=1.0):
    """Amplitude of one drought library: mean over genes selected on genotype z (padj_z < 0.05, |b_z| >= lfc_min) of
    sign(b_z) * (log2 expression of the library - mean log2 expression of the matched controls)."""
    lib_log2, ctrl_log2, bz, pz = (np.asarray(v, float) for v in (lib_log2, ctrl_log2, bz, padj_z))
    s = np.isfinite(bz) & (pz < 0.05) & (np.abs(bz) >= lfc_min)
    return float(np.mean(np.sign(bz[s]) * (lib_log2[s] - ctrl_log2[s]))), int(s.sum())


# ================================================================ loaders
def load_joint(v):
    return pd.read_csv(JOB / f"joint/joint_{v}.tsv.gz", sep="\t").set_index("gene")


def load_loo():
    d = REV / "loo"
    out = {}
    for f in sorted(d.glob("joint_T3_drop_*.tsv.gz")):
        out[f.name[len("joint_T3_drop_"):-len(".tsv.gz")]] = pd.read_csv(f, sep="\t").set_index("gene")
    return out


def load_pg():
    d = REV / "pergenotype"
    pg = {g: pd.read_csv(d / f"pg_{g}.tsv.gz", sep="\t").set_index("gene") for g in GEN}
    pair = {c: pd.read_csv(d / f"pair_{c}.tsv.gz", sep="\t").set_index("gene") for c in "ab"}
    return pg, pair


def bh(p):
    return pf.bh(p)


# ================================================================ A: pairwise amplitudes
def amplitudes(sources, boot_sources):
    rows = []
    for src, t in sources.items():
        for x, y, z in PAIRS:
            for dr in ("all", "induced", "repressed"):
                ratio, n, mx, my, ax, ay = amplitude_ratio(t[f"beta_{x}_T3"], t[f"beta_{y}_T3"], t[f"beta_{z}_T3"],
                                                           t[f"padj_{z}_T3"], direction=dr)
                lo = hi = np.nan
                if src in boot_sources:
                    lo, hi = bootstrap_ratio(ax, ay)
                rows.append(dict(source=src, pair=f"{x}/{y}", selected_on=z, direction=dr, n=n, mean_num=mx,
                                 mean_den=my, ratio=ratio, ci_lo=lo, ci_hi=hi))
    return pd.DataFrame(rows)


# ================================================================ A (replicate level)
def load_counts(genes):
    cnt = pd.read_csv(R / "analysis/genome_publication/rna_annotation_impact/inputs/hap1_quant__teff_hap1_counts_s0.tsv",
                      sep="\t", index_col=0)
    return cnt.reindex(genes)


def replicate_amplitudes(jb, cnt, sizef):
    """Per T3 drought library: amplitude relative to the mean of its genotype's T3 controls, over genes selected on
    each genotype (joint-model padj < 0.05 and |beta| >= 1; own-genotype selection flagged as not independent)."""
    sf = sizef.set_index("library")["sizeFactor"]
    lx = np.log2(cnt[sf.index] / sf + 0.5)
    rows = []
    for g in GEN:
        ctrl = lx[[f"{g}C_3_Rep{r}" for r in (1, 2, 3)]].mean(axis=1)
        for r in (1, 2, 3):
            lib = f"{g}_3_Rep{r}"
            for z in GEN:
                amp, n = replicate_amplitude(lx[lib], ctrl, jb[f"beta_{z}_T3"], jb[f"padj_{z}_T3"])
                rows.append(dict(genotype=g, library=lib, selected_on=z, independent=z != g, n=n, amplitude=amp))
    df = pd.DataFrame(rows)
    say(df[df.independent].pivot_table(index=["genotype", "library"], columns="selected_on", values="amplitude")
        .round(3).to_string())
    return df


def library_amplitudes(ra, cnt, de_d, markers):
    """One row per T3 drought library (rev1b): the selection-independent amplitude (mean over the two other-genotype
    selections, DESeq2 size factors, log2(x + 0.5)) and, for reconciliation, the coordinator's definition (log2(CPM + 1),
    genes in the D per-genotype T3 DE set (20,412 on 72, 20,409 on 71 libraries), sign of the D log2FC; not independent for D libraries), with the
    family marker responses centred on the control mean."""
    ind = ra[ra.independent].groupby(["genotype", "library"])["amplitude"].mean().rename("amplitude_independent")
    lib = cnt.sum()
    lc = np.log2(cnt / lib * 1e6 + 1)
    sel = de_d[(de_d["padj_T3"] < 0.05) & (de_d["lfc_T3"].abs() >= 1)]
    sg = np.sign(sel["lfc_T3"])
    rows = []
    for (g, l), a in ind.items():
        ctrl = lc[[f"{g}C_3_Rep{r}" for r in (1, 2, 3)]].mean(axis=1)
        cpm = float((sg * (lc.loc[sel.index, l] - ctrl.loc[sel.index])).mean())
        mrow = markers[(markers.library == l)].set_index("family")["centred_on_control"]
        rows.append(dict(genotype=g, library=l, amplitude_independent=a, amplitude_log2cpm1_Dselected=cpm,
                         n_Dselected=len(sel), Dselected_independent=g != "D",
                         dehydrin_centred=float(mrow.get("dehydrin", np.nan)), RBCS_centred=float(mrow.get("RBCS", np.nan)),
                         flagged_weak=l in ("P55_3_Rep3", "P37_3_Rep1")))
    df = pd.DataFrame(rows)
    say(df.to_string(index=False, float_format=lambda v: f"{v:.2f}"))
    return df

# ================================================================ B1: scaling fits and residuals
def universe(t, min_base=10.0):
    cols = [f"{p}_{g}_T3" for g in GEN for p in ("beta", "se")]
    ok = (t["baseMean"] >= min_base) & np.isfinite(t[cols]).all(axis=1) & (t[[f"se_{g}_T3" for g in GEN]] > 0).all(axis=1)
    return ok


def xy_for(t, pair):
    """x, y, sx, sy for a scaling pair: 'P55~ref' = P55 on mean(D, P37); 'X~Y' = X on Y."""
    if pair == "P55~ref":
        x = (t["beta_D_T3"] + t["beta_P37_T3"]) / 2
        sx = 0.5 * np.sqrt(t["se_D_T3"] ** 2 + t["se_P37_T3"] ** 2)
        return x.to_numpy(), t["beta_P55_T3"].to_numpy(), sx.to_numpy(), t["se_P55_T3"].to_numpy()
    yg, xg = pair.split("~")
    return (t[f"beta_{xg}_T3"].to_numpy(), t[f"beta_{yg}_T3"].to_numpy(), t[f"se_{xg}_T3"].to_numpy(),
            t[f"se_{yg}_T3"].to_numpy())


def fit_all(x, y, sx, sy):
    lam = float(np.median(sy ** 2) / np.median(sx ** 2))
    out = {}
    out["OLS_origin"] = dict(slope=ols_fit(x, y, False)[0], intercept=0.0)
    b, a = ols_fit(x, y, True)
    out["OLS_intercept"] = dict(slope=b, intercept=a)
    for ic in (False, True):
        b, a = deming_fit(x, y, lam, ic)
        out["Deming_" + ("intercept" if ic else "origin")] = dict(slope=b, intercept=a, lam=lam)
        yk = york_fit(x, y, sx, sy, ic)
        out["York_" + ("intercept" if ic else "origin")] = yk
    return out


def boot_york(x, y, sx, sy, intercept, n_boot=500, seed=SEED):
    rng = np.random.default_rng(seed)
    n = len(x)
    b = np.empty(n_boot)
    for k in range(n_boot):
        i = rng.integers(0, n, n)
        b[k] = york_fit(x[i], y[i], sx[i], sy[i], intercept)["slope"]
    lo, hi = np.percentile(b, [2.5, 97.5])
    return float(lo), float(hi), float(b.std(ddof=1))


def scaling(jb):
    rows = []
    uni = universe(jb)
    sel = (jb["padj_D_T3"] < 0.05) & (jb["padj_P37_T3"] < 0.05)
    say(f"  expression-defined universe: baseMean >= 10 and finite T3 beta/SE in all genotypes: {int(uni.sum())} genes "
        f"(selected-set comparison: {int(sel.sum())})")
    boot_store = {}
    for ulab, u in (("expression", uni), ("selected_DP37_sig", sel & uni)):
        t = jb[u]
        for pair in ("P55~ref", "P55~D", "P55~P37", "D~P37"):
            x, y, sx, sy = xy_for(t, pair)
            for dr in ("all", "induced", "repressed"):
                m = np.ones(len(x), bool) if dr == "all" else (x > 0 if dr == "induced" else x < 0)
                fits = fit_all(x[m], y[m], sx[m], sy[m])
                for meth, f in fits.items():
                    row = dict(universe=ulab, pair=pair, direction=dr, method=meth, n=int(m.sum()),
                               slope=f["slope"], intercept=f.get("intercept", 0.0), se_analytic=f.get("se", np.nan),
                               se_scaled=f.get("se_scaled", np.nan), mswd=f.get("mswd", np.nan),
                               deming_lambda=f.get("lam", np.nan), ci_lo=np.nan, ci_hi=np.nan, se_boot=np.nan)
                    if meth.startswith("York") and pair == "P55~ref":
                        lo, hi, sb = boot_york(x[m], y[m], sx[m], sy[m], meth.endswith("intercept"))
                        row.update(ci_lo=lo, ci_hi=hi, se_boot=sb)
                        boot_store[(ulab, dr, meth)] = (f["slope"], sb)
                    rows.append(row)
    fits = pd.DataFrame(rows)
    for _, r in fits[(fits.pair == "P55~ref") & fits.method.isin(["OLS_origin", "York_origin", "York_intercept",
                                                                  "Deming_origin"])].iterrows():
        say(f"  {r.universe:18s} {r.direction:9s} {r.method:15s} n {r.n:6d} slope {r.slope:.3f}"
            + (f" [{r.ci_lo:.3f}, {r.ci_hi:.3f}] mswd {r.mswd:.1f}" if np.isfinite(r.ci_lo) else ""))
    return fits, uni, boot_store


def residuals(jb, uni, boot_store, classes):
    t = jb[uni]
    x, y, sx, sy = xy_for(t, "P55~ref")
    out = pd.DataFrame({"baseMean": t["baseMean"], "ref_beta": x, "ref_se": sx, "P55_beta": y, "P55_se": sy,
                        "direction": np.where(x > 0, "induced", "repressed")}, index=t.index)
    # primary: direction-specific York slope through the origin; secondary: one global York slope
    for lab, keys in (("dir", {"induced": ("expression", "induced", "York_origin"),
                               "repressed": ("expression", "repressed", "York_origin")}),
                      ("global", {"induced": ("expression", "all", "York_origin"),
                                  "repressed": ("expression", "all", "York_origin")})):
        b = np.where(x > 0, boot_store[keys["induced"]][0], boot_store[keys["repressed"]][0])
        vb = np.where(x > 0, boot_store[keys["induced"]][1], boot_store[keys["repressed"]][1]) ** 2
        res, se, z = scaling_residual_z(x, y, sx, sy, b, vb)
        out[f"slope_{lab}"] = b
        out[f"resid_{lab}"] = res
        out[f"z_{lab}"] = z
        out[f"padj_{lab}"] = bh(2 * norm.sf(np.abs(z)))
    out["class_826"] = classes.reindex(out.index).fillna("")
    out.index.name = "gene"
    rows = []
    for lab in ("dir", "global"):
        s = out[f"padj_{lab}"] < 0.05
        for dr in ("induced", "repressed"):
            d = out["direction"] == dr
            # "stronger" = P55 response larger in magnitude than scaling predicts (resid sign = response sign)
            sgn = 1 if dr == "induced" else -1
            stronger = s & d & (np.sign(out[f"resid_{lab}"]) == sgn)
            weaker = s & d & (np.sign(out[f"resid_{lab}"]) == -sgn)
            rows.append(dict(slope_model=lab, direction=dr, n_universe=int(d.sum()), n_padj=int((s & d).sum()),
                             P55_stronger_than_scaled=int(stronger.sum()), P55_weaker_than_scaled=int(weaker.sum())))
        for c in ("attenuated", "amplified", "opposite"):
            m = out["class_826"] == c
            rows.append(dict(slope_model=lab, direction=f"class:{c}", n_universe=int(m.sum()),
                             n_padj=int((s & m).sum()), P55_stronger_than_scaled=np.nan, P55_weaker_than_scaled=np.nan))
    summ = pd.DataFrame(rows)
    say(summ.to_string(index=False))
    return out, summ


# ================================================================ B13: slope sensitivity
def slope_sensitivity(J, base_sel):
    rows = []
    for v, t in J.items():
        resel = (t["padj_D_T3"] < 0.05) & (t["padj_P37_T3"] < 0.05)
        for ulab, u in (("fixed_baseline", t.index.isin(base_sel)), ("reselected_in_variant", resel.to_numpy())):
            tt = t[u]
            ref = tt[["beta_D_T3", "beta_P37_T3"]].mean(axis=1)
            e = tt["beta_P55_T3"]
            row = dict(variant=v, universe=ulab, n=int(len(tt)), slope_all=pf.origin_slope(e, ref),
                       slope_induced=pf.origin_slope(e[ref > 0], ref[ref > 0]),
                       slope_repressed=pf.origin_slope(e[ref < 0], ref[ref < 0]),
                       slope_D_on_P37=pf.origin_slope(tt["beta_D_T3"], tt["beta_P37_T3"]))
            rows.append(row)
    df = pd.DataFrame(rows)
    say(df.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
    return df


# ================================================================ B5: dispersion sensitivity
def dispersion_sensitivity(jb, pg, pair):
    rows = []
    W = {"a": {"P55": 1, "D": -1, "P37": 0}, "b": {"P55": 1, "D": 0, "P37": -1}, "c": {"P55": 1, "D": -0.5, "P37": -0.5}}
    for k in (2, 3):
        for c in "abc":
            j_est, j_se, j_padj = (jb[f"{p}_{c}_T{k}"] for p in ("lfc", "se", "padj"))
            sig_j = (j_padj < 0.05)
            # per-genotype fits (genotype-specific dispersion) combined by a Wald z; BH over genes with finite values
            est = sum(w * pg[g][f"beta_T{k}"].reindex(jb.index) for g, w in W[c].items() if w)
            se = np.sqrt(sum((w ** 2) * pg[g][f"se_T{k}"].reindex(jb.index) ** 2 for g, w in W[c].items() if w))
            ok = np.isfinite(est) & np.isfinite(se) & (se > 0)
            p = pd.Series(np.nan, index=jb.index)
            p[ok] = wald_diff(est[ok], se[ok])
            padj = pd.Series(bh(p.to_numpy()), index=jb.index)
            p1 = pd.Series(np.nan, index=jb.index)
            p1[ok] = greater_abs_p(est[ok], se[ok])
            padj1 = pd.Series(bh(p1.to_numpy()), index=jb.index)
            variants = [("joint_shared_dispersion", j_est, j_se, j_padj, jb[f"padjLFC1_{c}_T{k}"]),
                        ("pergenotype_wald_z", est, se, padj, padj1)]
            if c in pair:
                tp = pair[c].reindex(jb.index)
                variants.append((f"two_genotype_deseq2_{'D+P55' if c == 'a' else 'P37+P55'}",
                                 tp[f"lfc_{c}_T{k}"], tp[f"se_{c}_T{k}"], tp[f"padj_{c}_T{k}"], tp[f"padjLFC1_{c}_T{k}"]))
            for lab, e, s, q, q1 in variants:
                sig = q < 0.05
                both = np.isfinite(e) & np.isfinite(j_est)
                kept = sig_j & sig & (np.sign(e) == np.sign(j_est))
                rows.append(dict(contrast=c, time=f"T{k}", method=lab, tested=int(np.isfinite(q).sum()),
                                 n_padj=int(sig.sum()), n_lfcThreshold1=int((q1 < 0.05).sum()),
                                 joint_hits_retained=int(kept.sum()), joint_hits=int(sig_j.sum()),
                                 new_vs_joint=int((sig & ~sig_j).sum()),
                                 spearman_beta_vs_joint=float(spearmanr(e[both], j_est[both])[0]),
                                 median_beta_abs_diff=float(np.nanmedian(np.abs(e[both] - j_est[both]))),
                                 median_se_ratio_vs_joint=float(np.nanmedian((s / j_se)[both]))))
    df = pd.DataFrame(rows)
    say(df.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
    return df


# ================================================================ rev1b: statistics without one weak replicate
def without_library(jb, loo, libs=("P55_3_Rep3", "P37_3_Rep1")):
    """Direction-specific amplitudes, York EIV slopes, residual counts and class counts in the joint refit that omits one
    library, beside the baseline (rev1b, 2026-10-07)."""
    rows = []
    for lab, t in [("baseline", jb)] + [(f"without_{l}", loo[l]) for l in libs]:
        row = dict(fit=lab)
        for x, y, z in PAIRS:
            for dr in ("all", "induced", "repressed"):
                r, n, *_ = amplitude_ratio(t[f"beta_{x}_T3"], t[f"beta_{y}_T3"], t[f"beta_{z}_T3"], t[f"padj_{z}_T3"],
                                           direction=dr)
                row[f"amp_{x}/{y}_{dr}"] = r
        u = universe(t)
        tt = t[u]
        x_, y_, sx, sy = xy_for(tt, "P55~ref")
        row["n_universe"] = int(u.sum())
        sl = {}
        for dr, m in (("all", np.ones(len(x_), bool)), ("induced", x_ > 0), ("repressed", x_ < 0)):
            f = york_fit(x_[m], y_[m], sx[m], sy[m], intercept=False)
            row[f"york_origin_{dr}"] = f["slope"]
            row[f"ols_origin_{dr}"] = ols_fit(x_[m], y_[m], False)[0]
            lo, hi, sb = boot_york(x_[m], y_[m], sx[m], sy[m], False, n_boot=200)
            sl[dr] = (f["slope"], sb)
        b = np.where(x_ > 0, sl["induced"][0], sl["repressed"][0])
        vb = np.where(x_ > 0, sl["induced"][1], sl["repressed"][1]) ** 2
        res, se, z = scaling_residual_z(x_, y_, sx, sy, b, vb)
        q = bh(2 * norm.sf(np.abs(z)))
        row["resid_padj_lt05"] = int((q < 0.05).sum())
        row["resid_repressed_weaker"] = int(((q < 0.05) & (x_ < 0) & (res > 0)).sum())
        sig = t["padj_c_T3"] < 0.05
        e, r = t.loc[sig, "beta_P55_T3"], t.loc[sig, ["beta_D_T3", "beta_P37_T3"]].mean(axis=1)
        cls = pf.classify(e, r)
        row["n_c"] = int(sig.sum())
        for c in ("attenuated", "amplified", "opposite"):
            row[f"n_{c}"] = int((cls == c).sum())
        row["n_attenuated_down"] = int(((cls == "attenuated") & (r < 0)).sum())
        rows.append(row)
    df = pd.DataFrame(rows)
    say(df.T.to_string(float_format=lambda v: f"{v:.3f}"))
    return df


# ================================================================ C1: LOO contrasts
def loo_contrasts(jb, loo):
    rows = []
    for lib, t in loo.items():
        t = t.reindex(jb.index)
        for c in "abc":
            s0 = jb[f"padj_{c}_T3"] < 0.05
            s = t[f"padj_{c}_T3"] < 0.05
            kept = s0 & s & (np.sign(t[f"lfc_{c}_T3"]) == np.sign(jb[f"lfc_{c}_T3"]))
            rows.append(dict(dropped=lib, contrast=c, n_padj=int(s.sum()), n_lfcThreshold1=int((t[f"padjLFC1_{c}_T3"] < 0.05).sum()),
                             baseline_hits=int(s0.sum()), baseline_retained_same_sign=int(kept.sum()),
                             retained_frac=float(kept.sum() / s0.sum()),
                             nonconverged=int((~t["betaConv"].astype(bool)).sum())))
    df = pd.DataFrame(rows)
    for c in "abc":
        x = df[df.contrast == c]
        say(f"  ({c}) LOO padj<0.05 {x.n_padj.min()}-{x.n_padj.max()} (baseline {x.baseline_hits.iloc[0]}); "
            f"lfcThreshold=1 {x.n_lfcThreshold1.min()}-{x.n_lfcThreshold1.max()}; baseline retained "
            f"{x.retained_frac.min():.3f}-{x.retained_frac.max():.3f} "
            f"(min at {x.loc[x.retained_frac.idxmin(), 'dropped']}, max count at {x.loc[x.n_padj.idxmax(), 'dropped']})")
    return df


# ================================================================ B9: rho LOO
def rho_loo(pgv2):
    tri = pd.read_csv(R / "analysis/ecurv/triplets.tsv", sep="\t")
    ec0 = pd.read_csv(R / "analysis/ecurv/DE_simple_Ecurvula.csv").set_index("gene")
    loo_dir = R / "analysis/v09_reviewer_checks/refit/loo"
    rows = []
    libs = [None] + sorted(p.stem[len("T3_drop_"):] for p in loo_dir.glob("T3_drop_*.csv"))
    for lib in libs:
        ec = ec0
        tef = {g: pgv2[g] for g in GEN}
        if lib is not None:
            f = pd.read_csv(loo_dir / f"T3_drop_{lib}.csv").set_index("gene")
            geno = lib.split("_")[0].rstrip("C")
            if geno == "E":
                ec = f
            else:
                tef = dict(tef)
                tef[geno] = f
        le = ec["lfc_T3"].reindex(tri["ecurv"]).to_numpy(float)
        pe = ec["padj_T3"].reindex(tri["ecurv"]).to_numpy(float)
        arr = {g: [tef[g][c].reindex(tri[col]).to_numpy(float) for col in ("teffA", "teffB") for c in ("lfc_T3", "padj_T3")]
               for g in GEN}
        ok = pf.tested_mask(le, pe, [(a[0], a[1], a[2], a[3]) for a in arr.values()])
        obs = pf.rho_table(le[ok], {g: (arr[g][0][ok], arr[g][2][ok]) for g in GEN})
        rows.append(dict(dropped=lib or "none", n=int(ok.sum()), rho_D=obs["D"][2], rho_P37=obs["P37"][2],
                         rho_P55=obs["P55"][2], diff_P55_D=obs["P55"][2] - obs["D"][2],
                         diff_P55_P37=obs["P55"][2] - obs["P37"][2]))
    df = pd.DataFrame(rows)
    x = df[df.dropped != "none"]
    say(f"  rho(P55)-rho(D) LOO {x.diff_P55_D.min():+.3f} to {x.diff_P55_D.max():+.3f} (baseline {df.diff_P55_D.iloc[0]:+.3f}); "
        f"rho(P55)-rho(P37) {x.diff_P55_P37.min():+.3f} to {x.diff_P55_P37.max():+.3f} (baseline {df.diff_P55_P37.iloc[0]:+.3f}); "
        f"P55-D < 0 in {int((x.diff_P55_D < 0).sum())}/{len(x)}, P55-P37 > 0 in {int((x.diff_P55_P37 > 0).sum())}/{len(x)}")
    return df


# ================================================================ B10: HEB
def heb(prev):
    base = pd.read_csv(REV / "heb/heb_rev1_baseline.csv")
    var = pd.read_csv(REV / "heb/heb_rev1_variants.tsv.gz", sep="\t", low_memory=False)
    old = pd.read_csv(prev).set_index("pair")
    tested = base["p_c_T3"].notna()
    keep = tested & ~base["lost_v2"]
    b = base.set_index("pair")
    # reproduction of the heb_interaction.R job (6190715; rev2 6192408)
    for c in "abc":
        d = (b.loc[keep.to_numpy(), f"p_{c}_T3"] - old.loc[b.index[keep.to_numpy()], f"p_{c}_T3"]).abs().max()
        assert d < 1e-8, (c, d)
    diag = []
    st = base.loc[tested, "status"].value_counts()
    wsel = base.loc[tested & (base["n_warn"] > 0), "warn"].dropna().astype(str)
    warn = wsel.str.split("; ").explode().value_counts() if len(wsel) else pd.Series(dtype=int)
    say(f"  baseline tested {int(tested.sum())}; status {st.to_dict()}")
    say(f"  warnings: {warn.to_dict()}")
    for c in "abc":
        s_all = keep & (base[f"padj_{c}_T3"] < 0.05)
        s_ok = keep & (base[f"padjOK_{c}_T3"] < 0.05)
        diag.append(dict(contrast=c, tested=int(keep.sum()), failed_fits=int((keep & (base["status"] != "ok")).sum()),
                         n_padj_all_fits=int(s_all.sum()), hits_with_failed_fit=int((s_all & (base["status"] != "ok")).sum()),
                         n_padj_failed_flagged_before_BH=int(s_ok.sum()),
                         toward_A_flagged=int((s_ok & (base[f"est_{c}_T3"] > 0)).sum()),
                         median_dispersion=float(base.loc[keep, "dispersion"].median()),
                         dispersion_q90=float(base.loc[keep, "dispersion"].quantile(0.9)),
                         median_se_hits=float(base.loc[s_all, f"se_{c}_T3"].median()),
                         median_se_all=float(base.loc[keep, f"se_{c}_T3"].median()),
                         nonconverged=int((keep & (base["converged"] == False)).sum()),  # noqa: E712
                         boundary=int((keep & (base["boundary"] == True)).sum())))  # noqa: E712
    diag = pd.DataFrame(diag)
    say(diag.to_string(index=False))
    # robustness of the baseline hits (BH over the fixed universe within each variant; same sign)
    rob = []
    bk = b[keep.to_numpy()]
    for c in "abc":
        hits = bk.index[bk[f"padj_{c}_T3"] < 0.05]
        sgn = np.sign(bk.loc[hits, f"est_{c}_T3"])
        for v, t in var.groupby("variant"):
            t = t.set_index("pair")
            tk = t[~t["lost_v2"]]
            kept = (tk.reindex(hits)[f"padj_{c}_T3"] < 0.05) & (np.sign(tk.reindex(hits)[f"est_{c}_T3"]) == sgn)
            n_all = int((tk[f"padj_{c}_T3"] < 0.05).sum())
            sv = tk[tk[f"padj_{c}_T3"] < 0.05]
            rob.append(dict(contrast=c, variant=v, tested=int(tk[f"p_{c}_T3"].notna().sum()), n_padj=n_all,
                            toward_A=int((sv[f"est_{c}_T3"] > 0).sum()),
                            pct_toward_A=float(100 * (sv[f"est_{c}_T3"] > 0).mean()) if len(sv) else np.nan,
                            binom_p_toward_A=float(binom_test(int((sv[f"est_{c}_T3"] > 0).sum()), len(sv))) if len(sv) else np.nan,
                            baseline_hits=len(hits), baseline_retained=int(kept.sum()),
                            failed_fits=int(tk["status"].isin(["failed", "error", "rank_deficient"]).sum()),
                            untestable_cell_filter=int((tk["status"] == "cell_filter").sum())))
    rob = pd.DataFrame(rob)
    for c in "abc":
        x = rob[(rob.contrast == c) & rob.variant.str.startswith("loo_")]
        y = rob[(rob.contrast == c) & ~rob.variant.str.startswith("loo_")]
        say(f"  ({c}) LOO padj {x.n_padj.min()}-{x.n_padj.max()}, baseline retained {x.baseline_retained.min()}-{x.baseline_retained.max()} "
            f"of {x.baseline_hits.iloc[0]}; toward A {x.pct_toward_A.min():.1f}-{x.pct_toward_A.max():.1f} % "
            f"(binomial P < 0.05 in {int((rob[rob.contrast == c].binom_p_toward_A < 0.05).sum())} of 20 variants) | "
            + "; ".join(f"{r.variant} {r.n_padj} (retained {r.baseline_retained})" for r in y.itertuples()))
    return diag, rob


# ================================================================ B8 / C6: candidates
def candidates(jb, J, loo, resid, disp_sig):
    d = pd.read_csv(OUT / "p55_specific_T3_c.tsv", sep="\t").set_index("gene")
    d["amp_subclass"] = ""
    am = d["class"] == "amplified"
    d.loc[am, "amp_subclass"] = amplified_subclass(d.loc[am, "beta_P55"], d.loc[am, "beta_ref"], d.loc[am, "beta_D"],
                                                   d.loc[am, "beta_P37"])
    d["p55_ref_sign_discordant"] = np.sign(d["beta_P55"]) != np.sign(d["beta_ref"])
    # LOO retention of contrast c (same sign, padj < 0.05) across the 18 omissions
    kept = np.zeros(len(d), int)
    for t in loo.values():
        tt = t.reindex(d.index)
        kept += ((tt["padj_c_T3"] < 0.05) & (np.sign(tt["lfc_c_T3"]) == np.sign(d["lfc_contrast"]))).to_numpy()
    d["loo_retained_of_18"] = kept
    d["pergenotype_dispersion_retained"] = d.index.isin(disp_sig)
    r = resid.reindex(d.index)
    d["resid_z_dir"] = r["z_dir"]
    d["resid_padj_dir"] = r["padj_dir"]
    d["in_scaling_universe"] = r["z_dir"].notna()
    ev = pd.read_csv(R / "analysis/gene_model_evidence/gene_evidence_all.tsv.gz", sep="\t",
                     usecols=["gene", "class", "reasons", "self_unique", "homolog", "helixer", "seqid", "gene_start"],
                     low_memory=False).set_index("gene")
    ev = ev.reindex(d.index)
    d["gene_model_class"] = ev["class"]
    d["gene_model_reasons"] = ev["reasons"]
    d["self_unique"] = ev["self_unique"]
    d["mappability_ok"] = ev["self_unique"] >= 0.9
    ok_model = d["gene_model_class"] != "contradicted"
    clean = ~d["harvest"] & ~d["diel"] & d["mappability_ok"].fillna(False) & ok_model
    ref_ok = d["ref_same_sign"]
    robust = d["sig_a_and_b"] & d["sig_noharvest"] & d["sig_dropoff"] & d["sig_fcadj"] & (d["loo_retained_of_18"] == 18)
    cand = (((d["class"] == "amplified") & (d["amp_subclass"] == "same-direction amplification"))
            | (d["class"] == "opposite"))
    tier = np.where(cand & ref_ok & clean & robust & (d["resid_padj_dir"] < 0.05), "1: priority",
                    np.where(cand & ref_ok & clean, "2: reference-consistent, not fully robust",
                             np.where(cand, "3: flagged (reference, harvest/diel, mappability or model)", "")))
    d["candidate_tier"] = tier
    d.index.name = "gene"
    summ = []
    for c in ("attenuated", "amplified", "opposite"):
        sub = d[d["class"] == c]
        groups = [("all", sub)]
        if c == "amplified":
            groups += [(s, sub[sub.amp_subclass == s]) for s in ("same-direction amplification", "sub-floor sign reversal",
                                                                 "reference-discordant")]
        for lab, x in groups:
            summ.append(dict(cls=c, subclass=lab, n=len(x), up=int((x.direction == "up").sum()),
                             down=int((x.direction == "down").sum()), ref_same_sign=int(x.ref_same_sign.sum()),
                             sig_a_and_b=int(x.sig_a_and_b.sum()), harvest=int(x.harvest.sum()), diel=int(x.diel.sum()),
                             robust_all_refits_and_loo=int((robust.reindex(x.index)).sum()),
                             loo_all18=int((x.loo_retained_of_18 == 18).sum()),
                             pergenotype_dispersion_retained=int(x.pergenotype_dispersion_retained.sum()),
                             resid_padj_dir_lt05=int((x.resid_padj_dir < 0.05).sum()),
                             contradicted_model=int((x.gene_model_class == "contradicted").sum()),
                             low_mappability=int((x.self_unique < 0.9).sum()),
                             tier1=int((x.candidate_tier == "1: priority").sum()),
                             tier2=int((x.candidate_tier == "2: reference-consistent, not fully robust").sum())))
    summ = pd.DataFrame(summ)
    say(summ.to_string(index=False))
    return d, summ


# ================================================================ B11: category residual test
def category_residuals(resid, sig_terms, ann, ev):
    u = resid.copy()
    z = u["z_dir"].to_numpy()
    covars = [np.log10(u["baseMean"].to_numpy()), u["ref_beta"].to_numpy(), np.abs(u["ref_beta"].to_numpy()),
              (u["ref_beta"] < 0).to_numpy().astype(float)]
    a = ann[ann["gene"].isin(u.index)].drop_duplicates(["gene", "id"])
    pos = ev.reindex(u.index)
    rows = []
    for term, desc in sig_terms:
        mem = u.index.isin(a.loc[a["id"] == term, "gene"])
        coef, se, t, p, nm = member_effect(z, mem, covars)
        # tandem-block sensitivity: members within 50 kb on the same sequence collapsed to one unit (mean z and
        # covariates); non-members stay single genes
        mi = np.where(mem)[0]
        blk = tandem_blocks(pos["seqid"].to_numpy()[mi], pos["gene_start"].to_numpy()[mi])
        bdf = pd.DataFrame({"blk": blk, "z": z[mi], **{f"c{k}": c[mi] for k, c in enumerate(covars)}}).groupby("blk").mean()
        zz = np.r_[z[~mem], bdf["z"].to_numpy()]
        cc = [np.r_[c[~mem], bdf[f"c{k}"].to_numpy()] for k, c in enumerate(covars)]
        mm = np.r_[np.zeros((~mem).sum()), np.ones(len(bdf))]
        coef2, se2, t2, p2, nb = member_effect(zz, mm, cc)
        rows.append(dict(id=term, desc=desc, n_genes=nm, coef=coef, se=se, p=p, n_blocks=nb, coef_blocks=coef2,
                         se_blocks=se2, p_blocks=p2, mean_z_members=float(z[mem].mean())))
    df = pd.DataFrame(rows)
    df["padj"] = bh(df["p"].to_numpy())
    df["padj_blocks"] = bh(df["p_blocks"].to_numpy())
    say(df[["id", "desc", "n_genes", "n_blocks", "coef", "padj", "coef_blocks", "padj_blocks"]].to_string(
        index=False, float_format=lambda v: f"{v:.3g}"))
    return df


# ================================================================ C3: T2 marker families
FAMILIES = {"dehydrin": ("IPR000167",), "LEA (groups 1, 3, 4, 5, SMP)": ("IPR005513", "IPR004926", "IPR004238", "IPR038956",
                                                                         "IPR007011"),
            "PP2C (PPM domain)": ("IPR001932",), "CAB": ("IPR022796",)}


def t2_markers(jb, ann, sizef):
    mk = pd.read_csv(R / "analysis/ecurv/teff_marker.keep.tsv", sep="\t", header=None, names=["gene", "family", "pid", "cov"])
    fam = {f: set(ann.loc[ann["id"].isin(ids), "gene"]) for f, ids in FAMILIES.items()}
    fam["dehydrin"] |= set(ann.loc[ann["desc"].astype(str).str.contains("Dehydrin"), "gene"])
    fam["LEA (groups 1, 3, 4, 5, SMP)"] -= fam["dehydrin"]
    fam["RBCS"] = set(mk.loc[mk.family == "RBCS", "gene"])
    rows = []
    for f, genes in fam.items():
        gi = [g for g in genes if g in jb.index]
        t = jb.loc[gi]
        for k in (2, 3):
            row = dict(family=f, time=f"T{k}", n_genes=len(gi))
            for g in GEN:
                row[f"median_beta_{g}"] = float(np.nanmedian(t[f"beta_{g}_T{k}"]))
                row[f"n_padj_{g}"] = int((t[f"padj_{g}_T{k}"] < 0.05).sum())
            row["median_P55_minus_D"] = float(np.nanmedian(t[f"lfc_a_T{k}"]))
            row["iqr_P55_minus_D"] = "{:.2f} to {:.2f}".format(*np.nanpercentile(t[f"lfc_a_T{k}"], [25, 75]))
            row["n_P55_minus_D_padj"] = int((t[f"padj_a_T{k}"] < 0.05).sum())
            row["n_P55_higher"] = int((t[f"lfc_a_T{k}"] > 0).sum())
            row["P37_T2_confounded"] = k == 2
            rows.append(row)
    df = pd.DataFrame(rows)
    say(df.to_string(index=False, float_format=lambda v: f"{v:.2f}"))
    # per-library: mean log2(normalised count + 1) over family genes, centred on the genotype x time control mean
    cnt = pd.read_csv(R / "analysis/genome_publication/rna_annotation_impact/inputs/hap1_quant__teff_hap1_counts_s0.tsv",
                      sep="\t", index_col=0)
    sf = sizef.set_index("library")["sizeFactor"]
    libs = [c for c in cnt.columns if c in sf.index]
    meta = pd.Series(libs).str.extract(r"^(D|P37|P55)(C?)_([0-3])_Rep([123])$")
    meta.columns = ["genotype", "C", "time", "rep"]
    meta.index = libs
    meta["condition"] = np.where(meta["C"] == "C", "control", "drought")
    lib_rows = []
    for f, genes in fam.items():
        gi = [g for g in genes if g in jb.index]
        lx = np.log2(cnt.loc[gi, libs] / sf[libs] + 1)
        for lib in libs:
            m = meta.loc[lib]
            if m.time not in ("2", "3"):
                continue
            lib_rows.append(dict(family=f, library=lib, genotype=m.genotype, condition=m.condition, time=f"T{m.time}",
                                 rep=m.rep, mean_log2_norm=float(lx[lib].mean())))
    lr = pd.DataFrame(lib_rows)
    ctrl = lr[lr.condition == "control"].groupby(["family", "genotype", "time"])["mean_log2_norm"].mean()
    lr["centred_on_control"] = lr["mean_log2_norm"] - [ctrl[(a, b, c)] for a, b, c in zip(lr.family, lr.genotype, lr.time)]
    return df, lr


def plot_t2(lr, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import seaborn as sns
    sns.set_theme(style="ticks", font_scale=0.9, rc={"font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8,
                                                      "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8})
    fams = list(dict.fromkeys(lr.family))
    fig, axes = plt.subplots(2, len(fams), figsize=(2.3 * len(fams), 4.6), sharey="col")
    for j, f in enumerate(fams):
        for i, t in enumerate(("T2", "T3")):
            ax = axes[i, j]
            x = lr[(lr.family == f) & (lr.time == t)]
            sns.stripplot(data=x, x="genotype", y="centred_on_control", hue="condition", order=GEN,
                          hue_order=["control", "drought"], dodge=True, size=4, palette=["#7f7f7f", "#c0392b"], ax=ax,
                          legend=(i == 0 and j == 0))
            ax.axhline(0, color="k", lw=0.5)
            ax.set_title(f"{f.split(' (')[0]} {t}" + (" (P37: run-confounded)" if t == "T2" else ""), fontsize=8)
            ax.set_xlabel("")
            ax.set_ylabel("family mean log2 norm. count\n(centred on control)" if j == 0 else "")
    fig.suptitle("Targeted marker families per library (descriptive; run aliased with time; P37 T2 confounded)", fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


# ================================================================ main
def main():
    ann = pd.read_csv(R / "analysis/gene_model_evidence/inputs/hap1_annot.tsv", sep="\t", header=None,
                      names=["gene", "id", "desc"], quoting=3)
    J = {v: load_joint(v) for v in ["baseline", "noharvest", "dropoff", "fcadj"]}
    jb = J["baseline"]
    loo = load_loo()
    pg, pair = load_pg()
    assert len(loo) == 18, len(loo)
    pgv2 = {g: pd.read_csv(R / f"analysis/rna_v2/de_simple_v2/DE_simple_{g}.csv").set_index("gene") for g in GEN}
    # reproduction checks: per-genotype refits = de_simple_v2; LOO baseline gene set
    for g in GEN:
        a, b = pg[g]["beta_T3"], pgv2[g]["lfc_T3"].reindex(pg[g].index)
        assert np.nanmax(np.abs(a - b)) < 1e-6, g
    say("per-genotype rev1 refits reproduce de_simple_v2 T3 log2FC (max |diff| < 1e-6)")

    say("\n== A. pairwise amplitude ratios at T3 (selected on the third genotype: padj < 0.05 and |beta| >= 1) ==")
    pg_as_joint = pd.DataFrame({**{f"beta_{g}_T3": pg[g]["beta_T3"] for g in GEN},
                                **{f"padj_{g}_T3": pg[g]["padj_T3"] for g in GEN}})
    sources = {"baseline": jb, "pergenotype_fits": pg_as_joint, "noharvest": J["noharvest"], "dropoff": J["dropoff"],
               "fcadj": J["fcadj"], **{f"loo_{k}": v for k, v in loo.items()}}
    amp = amplitudes(sources, {"baseline", "pergenotype_fits"})
    amp.to_csv(OUT / "rev1_amplitude_ratios.tsv", sep="\t", index=False, float_format="%.4f")
    for (pr, dr), x in amp.groupby(["pair", "direction"], sort=False):
        b0 = x[x.source == "baseline"].iloc[0]
        lo = x[x.source.str.startswith("loo_")]
        rv = x[x.source.isin(["noharvest", "dropoff", "fcadj"])]
        pgr = x[x.source == "pergenotype_fits"].iloc[0]
        say(f"  {pr:8s} {dr:9s} sel {b0.selected_on:4s} n {b0.n:6d} ratio {b0.ratio:.3f} [{b0.ci_lo:.3f}, {b0.ci_hi:.3f}] | "
            f"LOO {lo.ratio.min():.3f}-{lo.ratio.max():.3f} | refits {rv.ratio.min():.3f}-{rv.ratio.max():.3f} | "
            f"per-genotype fits {pgr.ratio:.3f} (n {pgr.n})")

    say("\n== A. replicate-level amplitudes (each T3 drought library vs its genotype's T3 control mean) ==")
    sizef = pd.read_csv(REV / "pergenotype/sizefactors_joint_baseline.tsv", sep="\t")
    ra = replicate_amplitudes(jb, load_counts(jb.index), sizef)
    ra.to_csv(OUT / "rev1_replicate_amplitudes.tsv", sep="\t", index=False, float_format="%.4f")

    say("\n== B1. response scaling, errors-in-variables fits ==")
    fits, uni, boot_store = scaling(jb)
    fits.to_csv(OUT / "rev1_scaling_fits.tsv", sep="\t", index=False, float_format="%.4f")
    classes = pd.read_csv(OUT / "p55_specific_T3_c.tsv", sep="\t").set_index("gene")["class"]
    say("\n== B1. residuals after scaling (York through origin; z with both SEs and slope variance; BH) ==")
    resid, rsum = residuals(jb, uni, boot_store, classes)
    resid.to_csv(OUT / "rev1_scaling_residuals.tsv.gz", sep="\t", float_format="%.5g", compression="gzip")
    rsum.to_csv(OUT / "rev1_residual_summary.tsv", sep="\t", index=False)

    say("\n== B13. slope through origin: fixed vs reselected universe ==")
    base_sel = jb.index[(jb["padj_D_T3"] < 0.05) & (jb["padj_P37_T3"] < 0.05)]
    ss = slope_sensitivity(J, set(base_sel))
    ss.to_csv(OUT / "rev1_slope_sensitivity.tsv", sep="\t", index=False, float_format="%.4f")

    say("\n== B5. genotype-specific dispersion ==")
    ds = dispersion_sensitivity(jb, pg, pair)
    ds.to_csv(OUT / "rev1_dispersion_sensitivity.tsv", sep="\t", index=False, float_format="%.4f")
    pc = pg["P55"]["beta_T3"].reindex(jb.index) - 0.5 * (pg["D"]["beta_T3"].reindex(jb.index) + pg["P37"]["beta_T3"].reindex(jb.index))
    pse = np.sqrt(pg["P55"]["se_T3"].reindex(jb.index) ** 2 + 0.25 * (pg["D"]["se_T3"].reindex(jb.index) ** 2
                                                                      + pg["P37"]["se_T3"].reindex(jb.index) ** 2))
    pp = pd.Series(np.nan, index=jb.index)
    ok = np.isfinite(pc) & np.isfinite(pse)
    pp[ok] = wald_diff(pc[ok], pse[ok])
    pq = pd.Series(bh(pp.to_numpy()), index=jb.index)
    disp_sig = set(jb.index[(pq < 0.05) & (np.sign(pc) == np.sign(jb["lfc_c_T3"]))])

    say("\n== C1. single-library omission at T3 (joint model, 18 refits) ==")
    lc = loo_contrasts(jb, loo)
    lc.to_csv(OUT / "rev1_loo_contrasts.tsv", sep="\t", index=False, float_format="%.4f")

    say("\n== rev1b. baseline vs without P55_3_Rep3 / P37_3_Rep1 (joint refits) ==")
    wl = without_library(jb, loo)
    wl.to_csv(OUT / "rev1_without_weak_replicate.tsv", sep="\t", index=False, float_format="%.4f")

    say("\n== B9. rho differences, single-library omission (24 v0.9 LOO refits; mean of A and B rho) ==")
    rl = rho_loo(pgv2)
    rl.to_csv(OUT / "rev1_rho_loo.tsv", sep="\t", index=False, float_format="%.4f")

    say("\n== B10. HEB interaction: diagnostics and robustness ==")
    hd, hr = heb(JOB / "heb/heb_interaction_T3.csv")
    hd.to_csv(OUT / "rev1_heb_diagnostics.tsv", sep="\t", index=False, float_format="%.4f")
    hr.to_csv(OUT / "rev1_heb_robustness.tsv", sep="\t", index=False, float_format="%.2f")

    say("\n== B8 / C6. amplified split, candidate evidence audit ==")
    cand, csum = candidates(jb, J, loo, resid, disp_sig)
    cand.to_csv(OUT / "rev1_candidates.tsv", sep="\t", float_format="%.4g")
    csum.to_csv(OUT / "rev1_candidate_summary.tsv", sep="\t", index=False)
    pri = cand[cand.candidate_tier == "1: priority"]
    say(f"  tier 1 candidates: {len(pri)}")
    if len(pri):
        top = ann[ann.gene.isin(pri.index)].groupby("gene")["desc"].apply(lambda s: "; ".join(sorted(set(map(str, s)))[:2]))
        for g, r in pri.sort_values("padj_contrast").iterrows():
            say(f"    {g} {r['class']:9s} {r.direction:4s} P55 {r.beta_P55:+.2f} D {r.beta_D:+.2f} P37 {r.beta_P37:+.2f} "
                f"model {r.gene_model_class} | {str(top.get(g, ''))[:70]}")

    say("\n== B11. category differences in scaling residuals (attenuated-down enriched terms) ==")
    sig = pd.read_csv(OUT / "enrichment_p55_specific_sig.tsv", sep="\t")
    sig = sig[(sig["set"] == "T3_c") & (sig["cls"] == "attenuated") & (sig["direction"] == "down") & (sig["background"] == "all")]
    terms = list(dict.fromkeys(zip(sig["id"], sig["desc"])))
    ev = pd.read_csv(R / "analysis/gene_model_evidence/gene_evidence_all.tsv.gz", sep="\t",
                     usecols=["gene", "seqid", "gene_start"], low_memory=False).set_index("gene")
    cr = category_residuals(resid, terms, ann, ev)
    cr.to_csv(OUT / "rev1_category_residuals.tsv", sep="\t", index=False, float_format="%.4g")

    say("\n== C3. targeted T2 marker families (joint model; descriptive) ==")
    mt, lr = t2_markers(jb, ann, sizef)
    mt.to_csv(OUT / "rev1_t2_markers.tsv", sep="\t", index=False, float_format="%.4f")
    lr.to_csv(OUT / "rev1_t2_markers_libraries.tsv", sep="\t", index=False, float_format="%.4f")
    plot_t2(lr, OUT / "rev1_t2_markers.png")

    say("\n== rev1b. per-library T3 amplitude (selection-independent) and reconciliation ==")
    la = library_amplitudes(ra, load_counts(jb.index), pgv2["D"], lr)
    la.to_csv(OUT / "rev1_library_amplitudes.tsv", sep="\t", index=False, float_format="%.4f")
    (OUT / "rev1_report.txt").write_text("\n".join(log) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
