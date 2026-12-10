#!/usr/bin/env python3
"""Pre-registered tolerance-frame tests H1-H3 (analysis/tolerance_frame/PREREGISTRATION.md, 2026-10-23).

H1  constitutive / front-loaded expression of drought genes in well-watered P55 (control-level
    differences vs an expression-matched null; leave-one-control-replicate-out).
H2  enrichment and direction of T3 P55 - D contrast genes among E. curvula drought-responsive
    triplets, against the D - P37 comparator.
H3  descriptive timing: fraction of the T3 response present at T2 (selection-independent).

All inputs are local 71-library primary files. Writes small TSVs and report.txt to
analysis/tolerance_frame/ (--focal P55, default; byte-identical to the 2026-10-23 run) or
analysis/tolerance_frame_p37/ (--focal P37; analysis/tolerance_frame_p37/PREREGISTRATION.md, 2026-10-27),
where P37 mode adds the T2-T3 and per-time windows, H1 qualifiers, the mapping-bias gate MB,
H2 contrasts P37-D / P37-P55 against the D-P55 reference, and H3 sensitivities.
"""
from __future__ import annotations

import argparse
import re
import sys
import zlib
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest, chi2, norm, spearmanr, wilcoxon
from scipy.stats.contingency import odds_ratio

R = Path(__file__).resolve().parents[2]
OUT = R / "analysis/tolerance_frame"
GEN = ["D", "P37", "P55"]
SEED = 20261023
N_NULL = 2000
N_NULL_LOO = 1000
N_BOOT = 2000
N_BINS = 20
EXCLUDED_LIBRARY = "P37C_1_Rep3"
NAME_RE = re.compile(r"^(D|P37|P55)(C?)_([0-3])_Rep([123])$")
WINDOWS = {"T1-T3": (1, 2, 3), "T0-T3": (0, 1, 2, 3), "T1-T2": (1, 2)}
COMPARISONS = {"P55-D": ("P55", "D"), "P55-P37": ("P55", "P37"), "D-P37": ("D", "P37")}
PRIMARY_COMPARISONS = ("P55-D", "P55-P37")
PRIMARY_SETS = ("i", "ii", "iii", "v")
FOCAL_CONFIG = {
    "P55": dict(out=R / "analysis/tolerance_frame", comparisons=COMPARISONS, primary=PRIMARY_COMPARISONS, windows=WINDOWS),
    "P37": dict(out=R / "analysis/tolerance_frame_p37",
                comparisons={"P37-D": ("P37", "D"), "P37-P55": ("P37", "P55"), "D-P55": ("D", "P55")},
                primary=("P37-D", "P37-P55"),
                windows={**WINDOWS, "T2-T3": (2, 3), "T0 only": (0,), "T1 only": (1,), "T2 only": (2,), "T3 only": (3,)}),
}
# P37 mode, H2: (column key, label, (minuend, subtrahend)); the last one is the specificity reference
P37_CONTRASTS = [("pd", "P37-D", ("P37", "D")), ("pp", "P37-P55", ("P37", "P55")), ("dq", "D-P55", ("D", "P55"))]

LOG: list[str] = []


def stable_seed(*parts) -> list[int]:
    """Deterministic per-test seed (the built-in string hash is salted per process)."""
    return [SEED, zlib.crc32("|".join(map(str, parts)).encode())]


def say(s: str = "") -> None:
    LOG.append(s)
    print(s, flush=True)


# ------------------------------------------------------------------ generic helpers
def bh(p) -> np.ndarray:
    """Benjamini-Hochberg on finite values; NaN stays NaN."""
    p = np.asarray(p, float)
    out = np.full(p.shape, np.nan)
    ok = np.isfinite(p)
    q = p[ok]
    n = len(q)
    if n == 0:
        return out
    o = np.argsort(q)
    adj = q[o] * n / np.arange(1, n + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    r = np.empty(n)
    r[o] = np.minimum(adj, 1.0)
    out[ok] = r
    return out


def holm(p) -> np.ndarray:
    p = np.asarray(p, float)
    n = len(p)
    o = np.argsort(p)
    adj = np.maximum.accumulate((n - np.arange(n)) * p[o])
    r = np.empty(n)
    r[o] = np.minimum(adj, 1.0)
    return r


def parse_library(name: str):
    m = NAME_RE.match(name)
    if not m:
        return None
    g, c, t, rep = m.groups()
    return dict(library=name, genotype=g, condition="control" if c else "drought", time=int(t), rep=int(rep))


def size_factors(counts: np.ndarray) -> np.ndarray:
    """DESeq2 median-of-ratios (genes with a zero in any library are skipped)."""
    with np.errstate(divide="ignore"):
        lg = np.log(counts)
    keep = np.all(np.isfinite(lg), axis=1)
    lgm = lg[keep].mean(axis=1)
    return np.exp(np.median(lg[keep] - lgm[:, None], axis=0))


def quantile_bins(x: np.ndarray, n_bins: int = N_BINS) -> np.ndarray:
    """Bin index 0..n_bins-1 by rank (ties broken by order), equal-size bins."""
    ranks = np.argsort(np.argsort(x, kind="stable"), kind="stable")
    return (ranks * n_bins // len(x)).astype(int)


def matched_draws(bins: np.ndarray, in_set: np.ndarray, n_draws: int, rng) -> np.ndarray:
    """Index matrix (n_draws x |set|) of genes outside the set, matched per bin, without replacement."""
    cols = []
    for b in np.unique(bins[in_set]):
        k = int(np.sum(in_set & (bins == b)))
        pool = np.flatnonzero(~in_set & (bins == b))
        if len(pool) < k:
            raise ValueError(f"bin {b}: pool {len(pool)} < needed {k}")
        keys = rng.random((n_draws, len(pool)))
        pick = np.argpartition(keys, k - 1, axis=1)[:, :k] if k < len(pool) else np.tile(np.arange(len(pool)), (n_draws, 1))
        cols.append(pool[pick])
    return np.concatenate(cols, axis=1)


def null_test(d: np.ndarray, in_set: np.ndarray, draws: np.ndarray, direction: str, rng=None, n_boot: int = 0):
    """Observed median of d over the set vs medians of matched draws."""
    obs = float(np.median(d[in_set]))
    nul = np.median(d[draws], axis=1)
    mu = float(nul.mean())
    if direction == "up":
        p = (1 + np.sum(nul >= obs)) / (len(nul) + 1)
    else:
        p = (1 + np.sum(nul <= obs)) / (len(nul) + 1)
    res = dict(obs_median=obs, null_mean=mu, null_sd=float(nul.std(ddof=1)), excess=obs - mu, p_emp=float(p))
    if n_boot:
        x = d[in_set]
        idx = rng.integers(0, len(x), (n_boot, len(x)))
        bm = np.median(x[idx], axis=1) - mu
        res["ci_lo"], res["ci_hi"] = (float(v) for v in np.percentile(bm, [2.5, 97.5]))
    return res


def bin_centred(d: np.ndarray, bins: np.ndarray) -> np.ndarray:
    med = pd.Series(d).groupby(bins).transform("median").to_numpy()
    return d - med


def wilcoxon_directional(x: np.ndarray, direction: str):
    x = x[np.isfinite(x) & (x != 0)]
    if len(x) < 10:
        return np.nan, np.nan
    alt = "greater" if direction == "up" else "less"
    p = wilcoxon(x, alternative=alt).pvalue
    rk = pd.Series(np.abs(x)).rank().to_numpy()
    wp, wm = rk[x > 0].sum(), rk[x < 0].sum()
    return float(p), float((wp - wm) / (wp + wm))


def mantel_haenszel(hit: np.ndarray, pos: np.ndarray, strata: np.ndarray, w: np.ndarray | None = None):
    """MH odds ratio, RBG 95% CI and CMH p (no continuity correction) for 2x2xK tables."""
    if w is None:
        w = np.ones(len(hit))
    K = int(strata.max()) + 1
    a = np.bincount(strata, w * (hit & pos), K)
    b = np.bincount(strata, w * (hit & ~pos), K)
    c = np.bincount(strata, w * (~hit & pos), K)
    d = np.bincount(strata, w * (~hit & ~pos), K)
    n = a + b + c + d
    ok = n > 1
    a, b, c, d, n = a[ok], b[ok], c[ok], d[ok], n[ok]
    Rr, Ss = a * d / n, b * c / n
    P, Q = (a + d) / n, (b + c) / n
    sR, sS = Rr.sum(), Ss.sum()
    orr = sR / sS if sS > 0 else np.inf
    var = (P * Rr).sum() / (2 * sR ** 2) + (P * Ss + Q * Rr).sum() / (2 * sR * sS) + (Q * Ss).sum() / (2 * sS ** 2)
    se = np.sqrt(var)
    ea = (a + b) * (a + c) / n
    va = (a + b) * (c + d) * (a + c) * (b + d) / (n ** 2 * (n - 1))
    stat = (a.sum() - ea.sum()) ** 2 / va.sum()
    return dict(or_mh=float(orr), lo=float(np.exp(np.log(orr) - 1.96 * se)), hi=float(np.exp(np.log(orr) + 1.96 * se)),
                p_cmh=float(chi2.sf(stat, 1)))


# ------------------------------------------------------------------ data
def load_expression():
    cnt = pd.read_csv(R / "analysis/genome_publication/rna_annotation_impact/inputs/hap1_quant__teff_hap1_counts_s0.tsv",
                      sep="\t", index_col=0)
    excl = set((R / "scripts/v2_reruns/excluded_v2_genes.txt").read_text().split())
    meta = pd.DataFrame([m for m in (parse_library(c) for c in cnt.columns) if m])
    meta = meta[meta.library != EXCLUDED_LIBRARY].reset_index(drop=True)
    cnt = cnt[meta.library]
    cnt = cnt[~cnt.index.isin(excl)]
    cnt = cnt[(cnt >= 10).sum(axis=1) >= 3]
    sf = size_factors(cnt.to_numpy(float))
    norm_ = cnt.to_numpy(float) / sf
    y = np.log2(norm_ + 1.0)
    return cnt.index.to_numpy(), meta, sf, norm_, y


def cell_means(y: np.ndarray, meta: pd.DataFrame, drop: str | None = None) -> dict:
    out = {}
    for (g, cond, t), sub in meta.groupby(["genotype", "condition", "time"]):
        cols = [i for i in sub.index if meta.library[i] != drop]
        out[(g, cond, t)] = y[:, cols].mean(axis=1)
    return out


def control_level(cm: dict, g: str, window) -> np.ndarray:
    return np.mean([cm[(g, "control", t)] for t in window], axis=0)


def load_tables():
    de = {g: pd.read_csv(R / f"analysis/rna_v2/de_simple_v2/DE_simple_{g}.csv").set_index("gene") for g in GEN}
    ec = pd.read_csv(R / "analysis/ecurv/DE_simple_Ecurvula.csv").set_index("gene")
    tri = pd.read_csv(R / "analysis/ecurv/triplets.tsv", sep="\t")
    cons = pd.read_csv(R / "analysis/ecurv/conserved_drought_triplets.csv")
    harv = set((R / "analysis/sens_t2_diel/harvest_sensitive_T0DE_union.txt").read_text().split())
    ann = pd.read_csv(R / "analysis/gene_model_evidence/inputs/hap1_annot.tsv", sep="\t", header=None,
                      names=["gene", "id", "desc"], quoting=3)
    mk = pd.read_csv(R / "analysis/ecurv/teff_marker.keep.tsv", sep="\t", header=None,
                     names=["gene", "family", "pid", "cov"])
    joint = pd.read_csv(R / "analysis/p55_focus/jobs/joint/joint_baseline.tsv.gz", sep="\t").set_index("gene")
    return de, ec, tri, cons, harv, ann, mk, joint


def sig(p, l):
    return p.notna() & (p < 0.05) & (l.abs() >= 1)


def d_p55_t2_set(tri, ec, de):
    """robustness.py 'D and P55 both' T2 conserved set: returns (up mask, down mask) over triplets."""
    E = ec.reindex(tri["ecurv"]).reset_index(drop=True)
    tested = E["padj_T3"].notna()
    for g in GEN:
        A = de[g].reindex(tri["teffA"]).reset_index(drop=True)
        B = de[g].reindex(tri["teffB"]).reset_index(drop=True)
        tested &= A["padj_T3"].notna() | B["padj_T3"].notna()
    le = E["lfc_T2"]
    sE = sig(E["padj_T2"], le)
    hits = 0
    for g in ["D", "P55"]:
        A = de[g].reindex(tri["teffA"]).reset_index(drop=True)
        B = de[g].reindex(tri["teffB"]).reset_index(drop=True)
        h = (sig(A["padj_T2"], A["lfc_T2"]) & (np.sign(A["lfc_T2"]) == np.sign(le))) | \
            (sig(B["padj_T2"], B["lfc_T2"]) & (np.sign(B["lfc_T2"]) == np.sign(le)))
        hits = hits + h.fillna(False).astype(int)
    c = (sE & (hits >= 2) & tested).to_numpy()
    return c & (le.to_numpy() > 0), c & (le.to_numpy() < 0)


def build_sets(genes, de, ec, tri, cons, ann, mk):
    gi = pd.Index(genes)
    sets = {}
    # (i) T3 induced / repressed in all three genotypes
    for direc, sgn in [("up", 1), ("down", -1)]:
        m = np.ones(len(gi), bool)
        for g in GEN:
            t = de[g].reindex(gi)
            m &= (t["padj_T3"] < 0.05).fillna(False).to_numpy() & (sgn * t["lfc_T3"] >= 1).fillna(False).to_numpy()
        sets[("i", direc)] = m
    # (ii) conserved T3 triplets
    for direc in ["up", "down"]:
        sub = cons[cons["conserved_T3"] == direc]
        sets[("ii", direc)] = gi.isin(set(sub.teffA) | set(sub.teffB))
    # (iii) T2 D+P55 199
    up, dn = d_p55_t2_set(tri, ec, de)
    for direc, mm in [("up", up), ("down", dn)]:
        sub = tri[mm]
        sets[("iii", direc)] = gi.isin(set(sub.teffA) | set(sub.teffB))
    n199 = (int(up.sum()), int(dn.sum()))
    # (v) curvula-only selection
    E = ec.reindex(tri["ecurv"]).reset_index(drop=True)
    for direc, sgn in [("up", 1), ("down", -1)]:
        mm = ((E["padj_T3"] < 0.05) & (sgn * E["lfc_T3"] >= 1)).fillna(False).to_numpy()
        sub = tri[mm]
        sets[("v", direc)] = gi.isin(set(sub.teffA) | set(sub.teffB))
    # (iv) marker families (descriptive)
    fam = {}
    dehyd = set(ann.loc[ann["id"] == "IPR000167", "gene"]) | set(ann.loc[ann["desc"].astype(str).str.contains("Dehydrin"), "gene"])
    fam["dehydrin"] = dehyd
    lea = set(ann.loc[ann["id"].isin(["IPR005513", "IPR004926", "IPR004238", "IPR038956", "IPR007011"]), "gene"]) - dehyd
    fam["LEA (groups 1/3/4/5/SMP)"] = lea
    fam["P5CS"] = set(mk.loc[mk.family == "P5CS", "gene"])
    fam["RBCS"] = set(mk.loc[mk.family == "RBCS", "gene"])
    fam["PPM-domain PP2C (not clade-A specific)"] = set(ann.loc[ann["id"] == "IPR001932", "gene"])
    fam["carotenoid oxygenase (NCED+CCD, not NCED-specific)"] = set(ann.loc[ann["id"] == "IPR004294", "gene"])
    fams = {k: gi.isin(v) for k, v in fam.items()}
    return sets, fams, n199


# ------------------------------------------------------------------ H1
def run_h1(genes, meta, y, sets, fams, harv, gates, focal="P55", comparisons=COMPARISONS,
           primary=PRIMARY_COMPARISONS, windows=WINDOWS):
    cm = cell_means(y, meta)
    rows, mrows, crow = [], [], []
    draw_cache = {}
    summary_by_window = {}
    for wname, win in windows.items():
        lev = {g: control_level(cm, g, win) for g in GEN}
        bins = quantile_bins(np.mean([lev[g] for g in GEN], axis=0))
        dd = {c: lev[a] - lev[b] for c, (a, b) in comparisons.items()}
        for (sname, direc), m in sets.items():
            n = int(m.sum())
            if n < 10:
                continue
            rng = np.random.default_rng(stable_seed(wname, sname, direc))
            draws = matched_draws(bins, m, N_NULL, rng)
            draw_cache[(wname, sname, direc)] = draws
            for c, d in dd.items():
                r = null_test(d, m, draws, direc, rng, N_BOOT)
                pw, rb = wilcoxon_directional(bin_centred(d, bins)[m], direc)
                rows.append(dict(window=wname, set=sname, direction=direc, comparison=c, n_genes=n,
                                 n_harvest=int(np.sum(m & np.isin(genes, list(harv)))),
                                 frac_pos=float(np.mean(d[m] > 0)), **r, p_wilcoxon=pw, rank_biserial=rb))
        if wname == "T1-T3":
            for fname, m in fams.items():
                n = int(m.sum())
                if n < 3:
                    continue
                rng = np.random.default_rng(stable_seed(fname))
                draws = matched_draws(bins, m, N_NULL, rng)
                for c, d in dd.items():
                    r = null_test(d, m, draws, "up", rng, N_BOOT)
                    mrows.append(dict(window=wname, family=fname, comparison=c, n_genes=n, **r,
                                      p_emp_lower=float((1 + np.sum(np.median(d[draws], axis=1) <= r["obs_median"])) / (N_NULL + 1))))
            # C2 positive control and C3 markers
            for direc in ["up", "down"]:
                m = sets[("i", direc)]
                dpos = cm[(focal, "drought", 3)] - cm[(focal, "control", 3)]
                r = null_test(dpos, m, draw_cache[(wname, "i", direc)], direc)
                crow.append(dict(check=f"C2 positive control set (i) {direc}: {focal} T3 drought - control", **r,
                                 passed=bool(r["p_emp"] < 0.05 and np.sign(r["excess"]) == (1 if direc == "up" else -1))))
            for fname, expect in [("dehydrin", 1), ("P5CS", 1), ("RBCS", -1)]:
                m = fams[fname]
                for g in GEN:
                    v = float(np.median(cm[(g, "drought", 3)][m] - cm[(g, "control", 3)][m]))
                    crow.append(dict(check=f"C3 marker {fname} {g} T3 drought - control median", obs_median=v,
                                     passed=bool(np.sign(v) == expect)))
            # C1 calibration: random pseudo-sets of the size of (i) up
            k = int(sets[("i", "up")].sum())
            rngc = np.random.default_rng([SEED, 1])
            ps = {c: [] for c in primary}
            for _ in range(200):
                m = np.zeros(len(genes), bool)
                m[rngc.choice(len(genes), k, replace=False)] = True
                dr = matched_draws(bins, m, 200, rngc)
                for c in primary:
                    ps[c].append(null_test(dd[c], m, dr, "up")["p_emp"])
            for c in primary:
                fr = float(np.mean(np.asarray(ps[c]) < 0.05))
                crow.append(dict(check=f"C1 calibration {c}: fraction of 200 random sets with p<0.05 (size {k})",
                                 obs_median=fr, passed=bool(fr <= 0.10)))
        summary_by_window[wname] = (lev, bins)
    h1 = pd.DataFrame(rows)
    # Holm within direction family (T1-T3, primary sets x primary comparisons)
    h1["p_holm"] = np.nan
    for direc in ["up", "down"]:
        sel = (h1.window == "T1-T3") & (h1.direction == direc) & h1.set.isin(PRIMARY_SETS) & h1.comparison.isin(primary)
        h1.loc[sel, "p_holm"] = holm(h1.loc[sel, "p_emp"].to_numpy())
    return h1, pd.DataFrame(mrows), pd.DataFrame(crow)


def run_h1_loo(genes, meta, y, sets, comparisons=COMPARISONS, primary=PRIMARY_COMPARISONS):
    rows = []
    win = WINDOWS["T1-T3"]
    ctrl = meta[(meta.condition == "control") & meta.time.isin(win)]
    for lib in ctrl.library:
        cm = cell_means(y, meta, drop=lib)
        lev = {g: control_level(cm, g, win) for g in GEN}
        bins = quantile_bins(np.mean([lev[g] for g in GEN], axis=0))
        for (sname, direc), m in sets.items():
            if sname not in PRIMARY_SETS or m.sum() < 10:
                continue
            rng = np.random.default_rng(stable_seed(lib, sname, direc))
            draws = matched_draws(bins, m, N_NULL_LOO, rng)
            for c in primary:
                a, b = comparisons[c]
                r = null_test(lev[a] - lev[b], m, draws, direc)
                rows.append(dict(dropped=lib, set=sname, direction=direc, comparison=c, **r))
    return pd.DataFrame(rows)


def h1_verdicts(h1, loo, primary=PRIMARY_COMPARISONS):
    out = []
    for sname in PRIMARY_SETS:
        for direc in ["up", "down"]:
            sub = h1[(h1.window == "T1-T3") & (h1.set == sname) & (h1.direction == direc) & h1.comparison.isin(primary)]
            if sub.empty:
                continue
            sgn = 1 if direc == "up" else -1
            right_dir = bool(np.all(np.sign(sub.excess) == sgn))
            beyond = bool(np.all(sub.p_holm < 0.05))
            L = loo[(loo.set == sname) & (loo.direction == direc)]
            loo_ok = bool(len(L) > 0 and np.all(np.sign(L.excess) == sgn) and np.all(L.p_emp < 0.05))
            t12 = h1[(h1.window == "T1-T2") & (h1.set == sname) & (h1.direction == direc) & h1.comparison.isin(primary)]
            t12_rev = bool(np.any(np.sign(t12.excess) != sgn))
            if right_dir and beyond and loo_ok:
                v = "PASS" + (" (selection-sensitive)" if t12_rev else "")
            else:
                why = []
                if not right_dir:
                    why.append("wrong direction in " + ",".join(sub.comparison[np.sign(sub.excess) != sgn]))
                if not beyond:
                    why.append("not beyond null after Holm in " + ",".join(sub.comparison[sub.p_holm >= 0.05]))
                if not loo_ok:
                    why.append("omission-sensitive")
                v = "FAIL: " + "; ".join(why)
            out.append(dict(set=sname, direction=direc, verdict=v,
                            loo_worst_excess=float(L.excess.min() if sgn == 1 else L.excess.max()) if len(L) else np.nan,
                            loo_max_p=float(L.p_emp.max()) if len(L) else np.nan))
    return pd.DataFrame(out)


# ------------------------------------------------------------------ H2
def all_zero_drought(cnt: pd.DataFrame, genotypes, time: int = 3, exclude=()) -> pd.Series:
    """True where every drought library of the given genotypes at `time` (minus `exclude`) has zero counts
    (DESeq2 results() then sets the contrast LFC to 0 and p to 1)."""
    cols = [c for c in cnt.columns if (m := parse_library(c)) and m["genotype"] in genotypes
            and m["condition"] == "drought" and m["time"] == time and c not in set(exclude)]
    return cnt[cols].sum(axis=1) == 0


def add_pair(joint: pd.DataFrame, key: str, g1: str, g2: str, zero: pd.Series | None = None) -> pd.DataFrame:
    """T3 contrast beta_g1 - beta_g2 from the joint fit (independent groups: SE = sqrt(SE1^2 + SE2^2)), two-sided
    normal p, and DESeq2's all-zero rule (lfc 0, p 1 where `zero` is True). Adds lfc/se/p_{key}_T3."""
    j = joint.copy()
    j[f"lfc_{key}_T3"] = j[f"beta_{g1}_T3"] - j[f"beta_{g2}_T3"]
    j[f"se_{key}_T3"] = np.sqrt(j[f"se_{g1}_T3"] ** 2 + j[f"se_{g2}_T3"] ** 2)
    j[f"p_{key}_T3"] = 2 * norm.sf(np.abs(j[f"lfc_{key}_T3"] / j[f"se_{key}_T3"]))
    if zero is not None:
        z = zero.reindex(j.index).fillna(False).to_numpy(bool)
        j.loc[z, f"lfc_{key}_T3"] = 0.0
        j.loc[z & j[f"p_{key}_T3"].notna().to_numpy(), f"p_{key}_T3"] = 1.0
    return j


def add_dp(joint: pd.DataFrame, zero: pd.Series | None = None) -> pd.DataFrame:
    return add_pair(joint, "dp", "D", "P37", zero)


def gate_g4(joint, zero_a: pd.Series, g1: str = "P55", g2: str = "D", stored: str = "a"):
    """Reproduce a stored joint contrast (default (a) P55 - D) from the betas with the all-zero rule."""
    lfc = joint[f"beta_{g1}_T3"] - joint[f"beta_{g2}_T3"]
    se = np.sqrt(joint[f"se_{g1}_T3"] ** 2 + joint[f"se_{g2}_T3"] ** 2)
    p = 2 * norm.sf(np.abs(lfc / se))
    z = zero_a.reindex(joint.index).fillna(False).to_numpy(bool)
    lfc[z] = 0.0
    p[z] = 1.0
    ok = joint[f"p_{stored}_T3"].notna() & lfc.notna()
    dl = float(np.nanmax(np.abs(lfc[ok] - joint.loc[ok, f"lfc_{stored}_T3"])))
    dse = float(np.nanmax(np.abs(se[ok] - joint.loc[ok, f"se_{stored}_T3"]) / joint.loc[ok, f"se_{stored}_T3"]))
    rho = float(spearmanr(p[ok], joint.loc[ok, f"p_{stored}_T3"]).correlation)
    return dl, dse, rho


def triplet_frame(tri, ec, j, contrast):
    E = ec.reindex(tri["ecurv"]).reset_index(drop=True)
    A = j.reindex(tri["teffA"]).reset_index(drop=True)
    B = j.reindex(tri["teffB"]).reset_index(drop=True)
    pa, pb = A[f"p_{contrast}_T3"], B[f"p_{contrast}_T3"]
    qa, qb = A[f"q_{contrast}"], B[f"q_{contrast}"]
    lead_b = (pb < pa) | pa.isna()
    f = pd.DataFrame(dict(ecurv=tri["ecurv"], E_lfc=E["lfc_T3"], E_padj=E["padj_T3"]))
    f["univ"] = E["padj_T3"].notna().to_numpy() & (pa.notna() | pb.notna()).to_numpy()
    f["hit"] = ((qa < 0.05) | (qb < 0.05)).fillna(False).to_numpy()
    f["lead_lfc"] = np.where(lead_b, B[f"lfc_{contrast}_T3"], A[f"lfc_{contrast}_T3"])
    for g in GEN:
        f[f"lead_beta_{g}"] = np.where(lead_b, B[f"beta_{g}_T3"], A[f"beta_{g}_T3"])
    resp = np.nanmean(np.stack([np.abs(X[f"beta_{g}_T3"]) for X in (A, B) for g in GEN]), axis=0)
    f["tef_resp"] = resp
    f["Epos"] = ((E["padj_T3"] < 0.05) & (E["lfc_T3"].abs() >= 1)).fillna(False).to_numpy()
    return f


def h2_stats(f: pd.DataFrame, focal: str = "P55", ref: str = "D"):
    u = f[f.univ & np.isfinite(f.tef_resp)].reset_index(drop=True)
    hit, pos = u.hit.to_numpy(), u.Epos.to_numpy()
    tab = np.array([[np.sum(hit & pos), np.sum(hit & ~pos)], [np.sum(~hit & pos), np.sum(~hit & ~pos)]])
    o = odds_ratio(tab)
    ci = o.confidence_interval(0.95)
    from scipy.stats import fisher_exact
    pf = fisher_exact(tab).pvalue
    strata = quantile_bins(u.tef_resp.to_numpy(), 5)
    mh = mantel_haenszel(hit, pos, strata)
    hp = hit & pos
    agree = (np.sign(u.lead_lfc[hp]) == np.sign(u.E_lfc[hp])).to_numpy()
    k, n = int(agree.sum()), int(len(agree))
    bt = binomtest(k, n, 0.5) if n else None
    bf, br = u[f"lead_beta_{focal}"][hp], u[f"lead_beta_{ref}"][hp]
    cw = (np.sign(bf - br) == np.sign(u.E_lfc[hp] - br)).to_numpy()
    return dict(n_univ=len(u), n_hit=int(hit.sum()), n_Epos=int(pos.sum()), n_hit_Epos=int(hp.sum()),
                frac_Epos_hit=float(hp.sum() / max(hit.sum(), 1)), frac_Epos_nonhit=float(np.sum(~hit & pos) / max((~hit).sum(), 1)),
                or_fisher=float(o.statistic), or_lo=float(ci.low), or_hi=float(ci.high), p_fisher=float(pf),
                or_mh=mh["or_mh"], or_mh_lo=mh["lo"], or_mh_hi=mh["hi"], p_cmh=mh["p_cmh"],
                agree_k=k, agree_n=n, agree_frac=k / n if n else np.nan,
                agree_lo=float(bt.proportion_ci().low) if bt else np.nan, agree_hi=float(bt.proportion_ci().high) if bt else np.nan,
                p_agree=float(bt.pvalue) if bt else np.nan, curvula_ward_frac=float(cw.mean()) if n else np.nan), u, strata


def run_h2(tri, ec, joint, zero_dp):
    j = add_dp(joint, zero_dp)
    for c in ["a", "b", "dp"]:
        j[f"q_{c}"] = bh(j[f"p_{c}_T3"].to_numpy())
    rows, frames = [], {}
    for c, label in [("a", "P55-D"), ("b", "P55-P37"), ("dp", "D-P37")]:
        f = triplet_frame(tri, ec, j, c)
        s, u, strata = h2_stats(f)
        frames[c] = (f, u, strata)
        rows.append(dict(fit="baseline", contrast=label, hit_rule="BH recomputed", **s))
    # check: DESeq2 padj for (a)
    j2 = j.copy()
    j2["q_a"] = j2["padj_a_T3"]
    s, _, _ = h2_stats(triplet_frame(tri, ec, j2, "a"))
    rows.append(dict(fit="baseline", contrast="P55-D", hit_rule="DESeq2 padj (check)", **s))
    spec = specificity(frames["a"][0], frames["dp"][0], np.random.default_rng(SEED))
    # robustness: dropoff + 18 omissions, contrast (a)
    rob = []
    for name, p in robustness_fits():
        jj = pd.read_csv(p, sep="\t").set_index("gene")
        jj["q_a"] = bh(jj["p_a_T3"].to_numpy())
        s, _, _ = h2_stats(triplet_frame(tri, ec, jj, "a"))
        rob.append(dict(fit=name, contrast="P55-D", **s))
    return pd.DataFrame(rows), spec, pd.DataFrame(rob)


def robustness_fits():
    fits = [("dropoff", R / "analysis/p55_focus/jobs/joint/joint_dropoff.tsv.gz")]
    fits += [(p.name.replace("joint_T3_drop_", "drop ").replace(".tsv.gz", ""), p)
             for p in sorted((R / "analysis/p55_focus/jobs/rev1/loo").glob("joint_T3_drop_*.tsv.gz"))]
    return fits


def specificity(fa: pd.DataFrame, fd: pd.DataFrame, rng) -> dict:
    """Triplet bootstrap of (focal contrast) - (reference contrast) in log MH OR and agreement, common universe."""
    common = (fa.univ & fd.univ & np.isfinite(fa.tef_resp)).to_numpy()
    ua, ud = fa[common].reset_index(drop=True), fd[common].reset_index(drop=True)
    strata = quantile_bins(ua.tef_resp.to_numpy(), 5)
    pos = ua.Epos.to_numpy()
    n = len(ua)
    agA = (np.sign(ua.lead_lfc) == np.sign(ua.E_lfc)).to_numpy()
    agD = (np.sign(ud.lead_lfc) == np.sign(ud.E_lfc)).to_numpy()
    hA, hD = ua.hit.to_numpy(), ud.hit.to_numpy()

    def stat(w):
        la = np.log(mantel_haenszel(hA, pos, strata, w)["or_mh"])
        ld = np.log(mantel_haenszel(hD, pos, strata, w)["or_mh"])
        fa_ = np.sum(w * (hA & pos & agA)) / np.sum(w * (hA & pos))
        fd_ = np.sum(w * (hD & pos & agD)) / np.sum(w * (hD & pos))
        return la - ld, fa_ - fd_

    obs = stat(np.ones(n))
    bs = np.array([stat(np.bincount(rng.integers(0, n, n), minlength=n).astype(float)) for _ in range(N_BOOT)])
    return dict(n_common=n, dlogOR_obs=obs[0], dlogOR_lo=float(np.percentile(bs[:, 0], 2.5)), dlogOR_hi=float(np.percentile(bs[:, 0], 97.5)),
                dagree_obs=obs[1], dagree_lo=float(np.percentile(bs[:, 1], 2.5)), dagree_hi=float(np.percentile(bs[:, 1], 97.5)))


# ------------------------------------------------------------------ H3
def run_h3(joint, harv):
    rng = np.random.default_rng(SEED)
    rows = []
    for g in GEN:
        others = [o for o in GEN if o != g]
        b2, b3 = joint[f"beta_{g}_T2"], joint[f"beta_{g}_T3"]
        sel = np.ones(len(joint), bool)
        s = np.sign(joint[f"beta_{others[0]}_T3"])
        for o in others:
            sel &= ((joint[f"padj_{o}_T3"] < 0.05) & (joint[f"beta_{o}_T3"].abs() >= 1) &
                    (np.sign(joint[f"beta_{o}_T3"]) == s)).fillna(False).to_numpy()
        sel &= np.isfinite(b2).to_numpy() & np.isfinite(b3).to_numpy()
        for hv in ["all", "no-harvest"]:
            for direc in ["all", "up", "down"]:
                m = sel.copy()
                if hv == "no-harvest":
                    m &= ~joint.index.isin(list(harv))
                if direc != "all":
                    m &= (s == (1 if direc == "up" else -1)).to_numpy()
                x2, x3 = (s[m] * b2[m]).to_numpy(), (s[m] * b3[m]).to_numpy()
                ratio = x2.sum() / x3.sum()
                idx = rng.integers(0, len(x2), (N_BOOT, len(x2)))
                br = x2[idx].sum(axis=1) / x3[idx].sum(axis=1)
                rows.append(dict(focal=g, selected_in="+".join(others), genes=hv, direction=direc, n=int(m.sum()),
                                 early_fraction=float(ratio), ci_lo=float(np.percentile(br, 2.5)), ci_hi=float(np.percentile(br, 97.5)),
                                 median_T2=float(np.median(x2)), median_T3=float(np.median(x3))))
    return pd.DataFrame(rows)


# ------------------------------------------------------------------ P37 mode (PREREGISTRATION in analysis/tolerance_frame_p37)
def dropoff_excluded(lib_meta: pd.DataFrame) -> set:
    """Libraries removed by the 'dropoff' fit: in partial genotype x time cells (drought and control flowcells differ
    but share at least one), libraries on a flowcell not shared by drought and control."""
    out = set()
    lm = lib_meta.copy()
    lm["library"] = [f"{g}{'C' if c == 'control' else ''}_{str(t).lstrip('T')}_Rep{r}"
                     for g, c, t, r in zip(lm.genotype, lm.condition, lm.time, lm.replicate)]
    for (g, t), sub in lm.groupby(["genotype", "time"]):
        fd = set(sub.loc[sub.condition == "drought", "flowcell"])
        fc = set(sub.loc[sub.condition == "control", "flowcell"])
        shared = fd & fc
        if fd != fc and shared:
            out |= set(sub.loc[~sub.flowcell.isin(shared), "library"])
    return out


def fit_excluded(name: str, dropoff: set) -> set:
    return set(dropoff) if name == "dropoff" else {name.replace("drop ", "")}


def gene_classes(sites: pd.DataFrame, genes, x: str, min_depth: int = 10):
    """Gate MB gene classes from Dabbi-diagnostic sites: (site-bearing, x-divergent, x-identical) gene sets."""
    s = sites[((sites[f"{x}_H"] + sites[f"{x}_B"]) >= min_depth) & ((sites["P37_H"] + sites["P37_B"]) >= min_depth)
              & sites["gene"].isin(set(genes))]
    div = (s[f"{x}_fracB"] >= 0.9) & (s["P37_fracB"] <= 0.1)
    ident = (s[f"{x}_fracB"] <= 0.1) & (s["P37_fracB"] <= 0.1)
    g_div = set(s.loc[div, "gene"])
    all_id = ident.groupby(s["gene"]).all()
    g_id = set(all_id.index[all_id.to_numpy()]) - g_div
    return set(s["gene"]), g_div, g_id


def mapping_bias(genes, meta, y, sets, sites, rng, n_boot: int = N_BOOT):
    """MB1 bias size and MB2 set exposure for P37 - X (X = D, P55), T1-T3 control levels."""
    from scipy.stats import fisher_exact
    cm = cell_means(y, meta)
    win = WINDOWS["T1-T3"]
    lev = {g: control_level(cm, g, win) for g in GEN}
    bins = quantile_bins(np.mean([lev[g] for g in GEN], axis=0))
    gi = pd.Index(genes)
    brow, erow, classes = [], [], {}
    for x in ["D", "P55"]:
        site_g, g_div, g_id = gene_classes(sites, genes, x)
        sb, md, mi = gi.isin(site_g), gi.isin(g_div), gi.isin(g_id)
        classes[x] = (sb, md, mi)
        d = bin_centred(lev["P37"] - lev[x], bins)
        xd, xi = d[md], d[mi]
        delta = float(np.median(xd) - np.median(xi)) if len(xd) and len(xi) else np.nan
        lo = hi = np.nan
        if len(xd) and len(xi):
            bd = np.median(xd[rng.integers(0, len(xd), (n_boot, len(xd)))], axis=1)
            bi = np.median(xi[rng.integers(0, len(xi), (n_boot, len(xi)))], axis=1)
            lo, hi = (float(v) for v in np.percentile(bd - bi, [2.5, 97.5]))
        brow.append(dict(comparison=f"P37-{x}", n_site_genes=int(sb.sum()), n_divergent=int(md.sum()), n_identical=int(mi.sum()),
                         median_divergent=float(np.median(xd)) if len(xd) else np.nan,
                         median_identical=float(np.median(xi)) if len(xi) else np.nan,
                         delta=delta, delta_lo=lo, delta_hi=hi, estimable=bool(md.sum() >= 20 and mi.sum() >= 20)))
        for (sname, direc), m in sets.items():
            if sname not in PRIMARY_SETS:
                continue
            a, b = int(np.sum(m & sb & md)), int(np.sum(m & sb & ~md))
            c, e = int(np.sum(~m & sb & md)), int(np.sum(~m & sb & ~md))
            erow.append(dict(comparison=f"P37-{x}", set=sname, direction=direc, n_site_in_set=a + b,
                             f_set=a / (a + b) if a + b else np.nan, f_rest=c / (c + e) if c + e else np.nan,
                             p_fisher=float(fisher_exact([[a, b], [c, e]]).pvalue) if a + b and c + e else np.nan))
    return pd.DataFrame(brow), pd.DataFrame(erow), classes


def h1_qualifiers(h1, ver, mb_bias, mb_exp, cal, primary, n_null: int = N_NULL):
    """Interpretive qualifiers (pre-registered; can only downgrade a formal PASS)."""
    anticons = bool((cal.loc[cal.check.str.startswith("C1"), "obs_median"] > 0.10).any())
    floor = 1 / (n_null + 1)
    out = []
    for v in ver.itertuples():
        sgn = 1 if v.direction == "up" else -1
        cell = lambda w, c: h1[(h1.window == w) & (h1.set == v.set) & (h1.direction == v.direction) & (h1.comparison == c)].iloc[0]
        signs = {w: [int(np.sign(cell(w, c).excess)) for c in primary] for w in ["T0 only", "T1 only", "T2 only", "T3 only", "T2-T3"]}
        constitutive = all(s == sgn for w in ["T1 only", "T2 only", "T3 only", "T2-T3"] for s in signs[w])
        t23 = [cell("T2-T3", c) for c in primary]
        l2_ok = all(np.sign(r.excess) == sgn and r.p_emp < 0.05 for r in t23)
        mb = {}
        for c in primary:
            x = c.split("-")[1]
            bb = mb_bias[mb_bias.comparison == c].iloc[0]
            ee = mb_exp[(mb_exp.comparison == c) & (mb_exp.set == v.set) & (mb_exp.direction == v.direction)].iloc[0]
            exc = float(cell("T1-T3", c).excess)
            est = bool(bb.estimable and ee.n_site_in_set >= 10)
            bound = max(0.0, bb.delta_hi) * max(0.0, ee.f_set - ee.f_rest) if est else np.nan
            if not est:
                status = "not estimable"
            elif sgn == -1:
                status = "conservative (bias works against the prediction)"
            else:
                status = "robust" if np.sign(exc - bound) == sgn else "bias-sensitive"
            mb[x] = (bound, status)
        floor_ok = all(cell("T1-T3", c).p_emp <= floor for c in primary)
        formal = v.verdict
        if not formal.startswith("PASS"):
            interp = "FAIL"
        elif v.direction == "up" and any(st in ("not estimable", "bias-sensitive") for _, st in mb.values()):
            interp = "uninterpretable (mapping bias)"
        elif not constitutive:
            interp = "formal PASS; time-specific, not front-loading"
        elif not l2_ok:
            interp = "formal PASS; rests on the P37 T1 control cell (n = 2)"
        else:
            interp = "PASS" + (", anticonservative null" + ("" if floor_ok else ", not robust (p above floor)") if anticons else "")
        out.append(dict(set=v.set, direction=v.direction, formal=formal,
                        signs_T0=signs["T0 only"], signs_T1=signs["T1 only"], signs_T2=signs["T2 only"],
                        signs_T3=signs["T3 only"], signs_T2_T3=signs["T2-T3"], constitutive=constitutive,
                        t2_t3_supports=l2_ok, mb_bound_D=mb["D"][0], mb_D=mb["D"][1], mb_bound_P55=mb["P55"][0],
                        mb_P55=mb["P55"][1], c1_anticonservative=anticons, p_at_floor=floor_ok, interpretive=interp))
    return pd.DataFrame(out)


def run_h2_focal(tri, ec, joint, raw, dropoff, classes=None):
    """H2 for P37: P37-D and P37-P55 (co-primary) against the D-P55 reference."""
    from scipy.stats import fisher_exact
    j = joint
    for k, _, (g1, g2) in P37_CONTRASTS:
        j = add_pair(j, k, g1, g2, all_zero_drought(raw, [g1, g2]))
        j[f"q_{k}"] = bh(j[f"p_{k}_T3"].to_numpy())
    rows, frames = [], {}
    for k, label, (g1, g2) in P37_CONTRASTS:
        f = triplet_frame(tri, ec, j, k)
        s, _, _ = h2_stats(f, g1, g2)
        frames[k] = f
        rows.append(dict(fit="baseline", contrast=label, hit_rule="BH recomputed", **s))
    j2 = j.copy()
    j2["q_pp"] = j2["padj_b_T3"]
    s, _, _ = h2_stats(triplet_frame(tri, ec, j2, "pp"), "P37", "P55")
    rows.append(dict(fit="baseline", contrast="P37-P55", hit_rule="DESeq2 padj of (b) (check)", **s))
    spec = [dict(contrast=label, reference="D-P55", **specificity(frames[k], frames["dq"], np.random.default_rng(SEED)))
            for k, label, _ in P37_CONTRASTS[:2]]
    rob = []
    for name, p in robustness_fits():
        jj = pd.read_csv(p, sep="\t").set_index("gene")
        excl = fit_excluded(name, dropoff)
        for k, label, (g1, g2) in P37_CONTRASTS[:2]:
            jk = add_pair(jj, k, g1, g2, all_zero_drought(raw, [g1, g2], exclude=excl))
            jk[f"q_{k}"] = bh(jk[f"p_{k}_T3"].to_numpy())
            s, _, _ = h2_stats(triplet_frame(tri, ec, jk, k), g1, g2)
            rob.append(dict(fit=name, contrast=label, **s))
    mb4 = []
    if classes:
        for x, k in [("D", "pd"), ("P55", "pp")]:
            sb, md, mi = classes[x]
            hit = (j[f"q_{k}"] < 0.05).to_numpy()
            a, b, c, d = int(np.sum(hit & md)), int(np.sum(~hit & md)), int(np.sum(hit & mi)), int(np.sum(~hit & mi))
            mb4.append(dict(contrast=f"P37-{x}", hits_divergent=a, n_divergent=a + b, hits_identical=c, n_identical=c + d,
                            frac_divergent=a / max(a + b, 1), frac_identical=c / max(c + d, 1),
                            p_fisher=float(fisher_exact([[a, b], [c, d]]).pvalue) if a + b and c + d else np.nan))
    return pd.DataFrame(rows), pd.DataFrame(spec), pd.DataFrame(rob), pd.DataFrame(mb4)


def early_fraction(b2, b3, s, m, rng):
    x2, x3 = (s[m] * b2[m]).to_numpy(), (s[m] * b3[m]).to_numpy()
    idx = rng.integers(0, len(x2), (N_BOOT, len(x2)))
    br = x2[idx].sum(axis=1) / x3[idx].sum(axis=1)
    return dict(n=int(m.sum()), early_fraction=float(x2.sum() / x3.sum()), ci_lo=float(np.percentile(br, 2.5)),
                ci_hi=float(np.percentile(br, 97.5)), median_T2=float(np.median(x2)), median_T3=float(np.median(x3)))


def run_h3_sensitivity(joint, harv, variants: dict):
    """P37 early fraction under alternative (beta_T2, beta_T3) sources; selection fixed from the baseline D and P55 T3."""
    s = np.sign(joint["beta_D_T3"])
    sel = np.ones(len(joint), bool)
    for o in ["D", "P55"]:
        sel &= ((joint[f"padj_{o}_T3"] < 0.05) & (joint[f"beta_{o}_T3"].abs() >= 1) &
                (np.sign(joint[f"beta_{o}_T3"]) == s)).fillna(False).to_numpy()
    rows = []
    for name, (b2, b3) in variants.items():
        b2, b3 = b2.reindex(joint.index), b3.reindex(joint.index)
        rng = np.random.default_rng(SEED)
        base = sel & np.isfinite(b2).to_numpy() & np.isfinite(b3).to_numpy()
        for hv in ["all", "no-harvest"]:
            for direc in ["all", "up", "down"]:
                m = base.copy()
                if hv == "no-harvest":
                    m &= ~joint.index.isin(list(harv))
                if direc != "all":
                    m &= (s == (1 if direc == "up" else -1)).to_numpy()
                rows.append(dict(focal="P37", variant=name, genes=hv, direction=direc, **early_fraction(b2, b3, s, m, rng)))
    return pd.DataFrame(rows)


def main_focal(focal: str) -> None:
    cfg = FOCAL_CONFIG[focal]
    out = cfg["out"]
    out.mkdir(parents=True, exist_ok=True)
    gates = []
    genes, meta, sf, norm_, y = load_expression()
    raw = pd.read_csv(R / "analysis/genome_publication/rna_annotation_impact/inputs/hap1_quant__teff_hap1_counts_s0.tsv",
                      sep="\t", index_col=0)
    de, ec, tri, cons, harv, ann, mk, joint = load_tables()
    g1 = len(genes) == len(joint) and set(genes) == set(joint.index)
    gates.append(dict(gate="G1 universe reproduces joint 47,790", value=len(genes), passed=g1))
    bm = pd.Series(norm_.mean(axis=1), index=genes).reindex(joint.index)
    rel = float(np.median(np.abs(bm - joint["baseMean"]) / joint["baseMean"]))
    gates.append(dict(gate="G2 baseMean reproduced (median rel diff < 1e-6)", value=rel, passed=rel < 1e-6))
    sets, fams, n199 = build_sets(genes, de, ec, tri, cons, ann, mk)
    gates.append(dict(gate="G3 T2 D+P55 set reproduces 199 (138/61)", value=f"{sum(n199)} ({n199[0]}/{n199[1]})",
                      passed=n199 == (138, 61)))
    for lab, (a, b, st) in [("G4 (a) P55-D", ("P55", "D", "a")), ("G4b (b) P55-P37", ("P55", "P37", "b"))]:
        dl, dse, rho = gate_g4(joint, all_zero_drought(raw, [a, b]), a, b, st)
        gates.append(dict(gate=f"{lab} from betas (all-zero rule): max|dlfc|, max rel dSE, Spearman p",
                          value=f"{dl:.2e}, {dse:.2e}, {rho:.6f}", passed=dl <= 1e-6 and rho >= 0.9999))
    lib_meta = pd.read_csv(R / "analysis/p55_focus/metadata_libraries.tsv", sep="\t")
    dropoff = dropoff_excluded(lib_meta)
    worst = 0.0
    rho_min = 1.0
    for name, p in robustness_fits():
        jj = pd.read_csv(p, sep="\t").set_index("gene")
        excl = fit_excluded(name, dropoff)
        for a, b, st in [("P55", "D", "a"), ("P55", "P37", "b")]:
            dl, _, rho = gate_g4(jj, all_zero_drought(raw, [a, b], exclude=excl), a, b, st)
            worst, rho_min = max(worst, dl), min(rho_min, rho)
    gates.append(dict(gate="G4c (a),(b) reproduced from betas in dropoff + 18 omission fits (all-zero rule on retained libraries)",
                      value=f"{worst:.2e}, {rho_min:.6f}; dropoff excludes {','.join(sorted(dropoff))}",
                      passed=worst <= 1e-6 and rho_min >= 0.9999))
    gdf = pd.DataFrame(gates)
    gdf.to_csv(out / "gates.tsv", sep="\t", index=False)
    say(f"== gates (focal {focal}) ==")
    say(gdf.to_string(index=False))
    if not gdf.passed.all():
        say("GATE FAILED: stopping before hypothesis tests")
        (out / "report.txt").write_text("\n".join(LOG) + "\n")
        sys.exit(1)
    say(f"libraries {len(meta)}; size factors {sf.min():.3f}-{sf.max():.3f}")
    say("set sizes: " + ", ".join(f"{k[0]}-{k[1]} {int(v.sum())}" for k, v in sets.items()))

    say("\n== H1 ==")
    comps, prim = cfg["comparisons"], cfg["primary"]
    h1, h1m, cal = run_h1(genes, meta, y, sets, fams, harv, gates, focal, comps, prim, cfg["windows"])
    cal.to_csv(out / "h1_calibration.tsv", sep="\t", index=False)
    say(cal.to_string(index=False))
    loo = run_h1_loo(genes, meta, y, sets, comps, prim)
    ver = h1_verdicts(h1, loo, prim)
    sites = pd.read_csv(R / "analysis/genotype_identity_dabbi/per_site_pooled.tsv", sep="\t")
    mb_bias, mb_exp, classes = mapping_bias(genes, meta, y, sets, sites, np.random.default_rng(SEED))
    qual = h1_qualifiers(h1, ver, mb_bias, mb_exp, cal, prim)
    h1.to_csv(out / "h1_summary.tsv", sep="\t", index=False, float_format="%.6g")
    h1m.to_csv(out / "h1_markers.tsv", sep="\t", index=False, float_format="%.6g")
    loo.to_csv(out / "h1_loo.tsv", sep="\t", index=False, float_format="%.6g")
    ver.to_csv(out / "h1_verdicts.tsv", sep="\t", index=False)
    qual.to_csv(out / "h1_qualifiers.tsv", sep="\t", index=False, float_format="%.6g")
    pd.concat([mb_bias.assign(table="MB1 bias"), mb_exp.assign(table="MB2 exposure")], ignore_index=True) \
        .to_csv(out / "h1_mapping_bias.tsv", sep="\t", index=False, float_format="%.6g")
    cols = ["window", "set", "direction", "comparison", "n_genes", "obs_median", "null_mean", "excess", "ci_lo", "ci_hi",
            "p_emp", "p_holm", "frac_pos", "p_wilcoxon", "rank_biserial"]
    say(h1[cols].to_string(index=False, float_format=lambda v: f"{v:.4g}"))
    say(h1m[["family", "comparison", "n_genes", "obs_median", "excess", "ci_lo", "ci_hi", "p_emp", "p_emp_lower"]]
        .to_string(index=False, float_format=lambda v: f"{v:.4g}"))
    say(ver.to_string(index=False))
    say(mb_bias.to_string(index=False, float_format=lambda v: f"{v:.4g}"))
    say(mb_exp.to_string(index=False, float_format=lambda v: f"{v:.4g}"))
    say(qual.to_string(index=False, float_format=lambda v: f"{v:.4g}"))
    formal_ok = all(ver.loc[(ver.set == s) & (ver.direction == "up"), "verdict"].str.startswith("PASS").any() for s in ("i", "ii"))
    interp_ok = all(qual.loc[(qual.set == s) & (qual.direction == "up"), "interpretive"].str.startswith("PASS").any() for s in ("i", "ii"))
    say(f"H1 overall (sets i and ii up): formal {'PASS' if formal_ok else 'FAIL'}; interpretive {'PASS' if interp_ok else 'not PASS'}")

    say("\n== H2 ==")
    h2, spec, rob, mb4 = run_h2_focal(tri, ec, joint, raw, dropoff, classes)
    h2.to_csv(out / "h2_summary.tsv", sep="\t", index=False, float_format="%.6g")
    spec.to_csv(out / "h2_specificity.tsv", sep="\t", index=False, float_format="%.6g")
    rob.to_csv(out / "h2_robustness.tsv", sep="\t", index=False, float_format="%.6g")
    mb4.to_csv(out / "h2_mapping_bias.tsv", sep="\t", index=False, float_format="%.6g")
    say(h2.to_string(index=False, float_format=lambda v: f"{v:.4g}"))
    say(spec.to_string(index=False, float_format=lambda v: f"{v:.4g}"))
    say(rob[["fit", "contrast", "n_hit", "or_fisher", "or_mh", "p_cmh", "agree_frac", "p_agree"]]
        .to_string(index=False, float_format=lambda v: f"{v:.4g}"))
    say(mb4.to_string(index=False, float_format=lambda v: f"{v:.4g}"))
    verdicts = []
    for _, label, _ in P37_CONTRASTS[:2]:
        a = h2[(h2.contrast == label) & (h2.hit_rule == "BH recomputed")].iloc[0]
        sp = spec[spec.contrast == label].iloc[0]
        rr = rob[rob.contrast == label]
        c1 = a.or_mh > 1 and a.p_cmh < 0.05
        c2 = a.agree_frac > 0.5 and a.p_agree < 0.05
        c3 = sp.dlogOR_lo > 0 and sp.dagree_lo > 0
        c4 = bool((rr.or_mh > 1).all() and (rr.agree_frac > 0.5).all())
        ok = c1 and c2 and c3 and c4
        verdicts.append(ok)
        say(f"H2 {label}: matched enrichment {c1}; agreement {c2}; exceeds D-P55 {c3}; omission-stable {c4} -> "
            f"{'PASS' if ok else 'FAIL'}; generic Fisher enrichment {a.or_fisher > 1 and a.p_fisher < 0.05}")
    say(f"H2 overall (both co-primary contrasts): {'PASS' if all(verdicts) else 'FAIL'}")

    say("\n== H3 (descriptive; P37 uninterpretable by design, L1) ==")
    h3 = run_h3(joint, harv)
    h3.to_csv(out / "h3_timing.tsv", sep="\t", index=False, float_format="%.6g")
    say(h3.to_string(index=False, float_format=lambda v: f"{v:.4g}"))
    rep1 = pd.read_csv(R / "analysis/p55_focus/jobs/rev1/loo/joint_T3_drop_P37_3_Rep1.tsv.gz", sep="\t").set_index("gene")
    fca = pd.read_csv(R / "analysis/p55_focus/jobs/joint/joint_fcadj.tsv.gz", sep="\t").set_index("gene")
    h3s = run_h3_sensitivity(joint, harv, {
        "baseline": (joint["beta_P37_T2"], joint["beta_P37_T3"]),
        "T3 from drop-P37_3_Rep1 fit": (joint["beta_P37_T2"], rep1["beta_P37_T3"]),
        "flowcell-adjusted fit (uncertainty bound)": (fca["beta_P37_T2"], fca["beta_P37_T3"])})
    h3s.to_csv(out / "h3_sensitivity.tsv", sep="\t", index=False, float_format="%.6g")
    say(h3s.to_string(index=False, float_format=lambda v: f"{v:.4g}"))
    (out / "report.txt").write_text("\n".join(LOG) + "\n")


# ------------------------------------------------------------------ main
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--focal", choices=sorted(FOCAL_CONFIG), default="P55",
                    help="focal genotype (P55: original 2026-10-23 analysis; P37: 2026-10-27 pre-registration)")
    ap.add_argument("--out", type=Path, default=None,
                    help="write outputs here instead of the focal default (used to verify P55 byte-identity)")
    args = ap.parse_args(argv)
    if args.out is not None:
        global OUT
        OUT = args.out
        FOCAL_CONFIG[args.focal] = {**FOCAL_CONFIG[args.focal], "out": args.out}
    if args.focal == "P55":
        main_p55()
    else:
        main_focal(args.focal)


def main_p55():
    OUT.mkdir(parents=True, exist_ok=True)
    gates = []
    genes, meta, sf, norm_, y = load_expression()
    raw = pd.read_csv(R / "analysis/genome_publication/rna_annotation_impact/inputs/hap1_quant__teff_hap1_counts_s0.tsv",
                      sep="\t", index_col=0)
    de, ec, tri, cons, harv, ann, mk, joint = load_tables()
    g1 = len(genes) == len(joint) and set(genes) == set(joint.index)
    gates.append(dict(gate="G1 universe reproduces joint 47,790", value=len(genes), passed=g1))
    bm = pd.Series(norm_.mean(axis=1), index=genes).reindex(joint.index)
    rel = float(np.median(np.abs(bm - joint["baseMean"]) / joint["baseMean"]))
    gates.append(dict(gate="G2 baseMean reproduced (median rel diff < 1e-6)", value=rel, passed=rel < 1e-6))
    sets, fams, n199 = build_sets(genes, de, ec, tri, cons, ann, mk)
    gates.append(dict(gate="G3 T2 D+P55 set reproduces 199 (138/61)", value=f"{sum(n199)} ({n199[0]}/{n199[1]})",
                      passed=n199 == (138, 61)))
    dl, dse, rho = gate_g4(joint, all_zero_drought(raw, ['D', 'P55']))
    gates.append(dict(gate="G4 contrast from betas (DESeq2 all-zero rule applied): max|dlfc|, max rel dSE, Spearman p", value=f"{dl:.2e}, {dse:.2e}, {rho:.6f}",
                      passed=dl <= 1e-6 and rho >= 0.9999))
    gdf = pd.DataFrame(gates)
    gdf.to_csv(OUT / "gates.tsv", sep="\t", index=False)
    say("== gates ==")
    say(gdf.to_string(index=False))
    if not gdf.passed.all():
        say("GATE FAILED: stopping before hypothesis tests")
        (OUT / "report.txt").write_text("\n".join(LOG) + "\n")
        sys.exit(1)
    say(f"libraries {len(meta)}; size factors {sf.min():.3f}-{sf.max():.3f}")
    say("set sizes: " + ", ".join(f"{k[0]}-{k[1]} {int(v.sum())}" for k, v in sets.items()))
    say("families: " + ", ".join(f"{k} {int(v.sum())}" for k, v in fams.items()))

    say("\n== H1 ==")
    h1, h1m, cal = run_h1(genes, meta, y, sets, fams, harv, gates)
    cal.to_csv(OUT / "h1_calibration.tsv", sep="\t", index=False)
    say(cal.to_string(index=False))
    loo = run_h1_loo(genes, meta, y, sets)
    ver = h1_verdicts(h1, loo)
    h1.to_csv(OUT / "h1_summary.tsv", sep="\t", index=False, float_format="%.6g")
    h1m.to_csv(OUT / "h1_markers.tsv", sep="\t", index=False, float_format="%.6g")
    loo.to_csv(OUT / "h1_loo.tsv", sep="\t", index=False, float_format="%.6g")
    ver.to_csv(OUT / "h1_verdicts.tsv", sep="\t", index=False)
    cols = ["window", "set", "direction", "comparison", "n_genes", "obs_median", "null_mean", "excess", "ci_lo", "ci_hi",
            "p_emp", "p_holm", "frac_pos", "p_wilcoxon", "rank_biserial"]
    say(h1[cols].to_string(index=False, float_format=lambda v: f"{v:.4g}"))
    say(h1m[["family", "comparison", "n_genes", "obs_median", "excess", "ci_lo", "ci_hi", "p_emp", "p_emp_lower"]]
        .to_string(index=False, float_format=lambda v: f"{v:.4g}"))
    say(ver.to_string(index=False))
    up_ok = all(ver.loc[(ver.set == s) & (ver.direction == "up"), "verdict"].str.startswith("PASS").any() for s in ("i", "ii"))
    say(f"H1 overall (sets i and ii up both PASS): {'PASS' if up_ok else 'FAIL'}")

    say("\n== H2 ==")
    h2, spec, rob = run_h2(tri, ec, joint, all_zero_drought(raw, ['D', 'P37']))
    h2.to_csv(OUT / "h2_summary.tsv", sep="\t", index=False, float_format="%.6g")
    rob.to_csv(OUT / "h2_robustness.tsv", sep="\t", index=False, float_format="%.6g")
    pd.DataFrame([spec]).to_csv(OUT / "h2_specificity.tsv", sep="\t", index=False, float_format="%.6g")
    say(h2.drop(columns=["hit_rule"]).assign(rule=h2.hit_rule).to_string(index=False, float_format=lambda v: f"{v:.4g}"))
    say("specificity (a) - (D-P37): " + ", ".join(f"{k} {v:.4g}" for k, v in spec.items()))
    say(rob[["fit", "n_hit", "or_fisher", "or_mh", "p_cmh", "agree_frac", "p_agree"]].to_string(index=False, float_format=lambda v: f"{v:.4g}"))
    a = h2[(h2.contrast == "P55-D") & (h2.hit_rule == "BH recomputed")].iloc[0]
    c1 = a.or_mh > 1 and a.p_cmh < 0.05
    c2 = a.agree_frac > 0.5 and a.p_agree < 0.05
    c3 = spec["dlogOR_lo"] > 0 and spec["dagree_lo"] > 0
    c4 = bool((rob.or_mh > 1).all() and (rob.agree_frac > 0.5).all())
    say(f"H2 criteria: matched enrichment {c1}; agreement {c2}; exceeds D-P37 {c3}; omission-stable {c4} -> "
        f"{'PASS' if (c1 and c2 and c3 and c4) else 'FAIL'}; generic Fisher enrichment {a.or_fisher > 1 and a.p_fisher < 0.05}")

    say("\n== H3 (descriptive) ==")
    h3 = run_h3(joint, harv)
    h3.to_csv(OUT / "h3_timing.tsv", sep="\t", index=False, float_format="%.6g")
    say(h3.to_string(index=False, float_format=lambda v: f"{v:.4g}"))
    (OUT / "report.txt").write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
