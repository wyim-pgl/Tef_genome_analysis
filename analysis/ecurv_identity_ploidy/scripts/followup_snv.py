#!/usr/bin/env python3
"""Follow-ups on the E. curvula SNV table (light; reads the same tables as summarize_snv.py).

1. Per-library outlier diagnostics: depth, mean |dAF| to the leave-one-out consensus, the
   binomial-only expectation of that distance at the library's own depths, a foreign-allele
   index (alt reads at sites that are hom-ref in all other 23 libraries), and the direction of
   AF deviation at shared het sites (towards 0.5 = mixture-like; away = allelic imbalance).
2. Ts/Tv of het and hom-alt sites (genuine SNVs ~2-3 in grasses; random substitution errors ~0.5).
3. Fitted weights of the fixed-mean 4x mixture on the pooled het AF.
4. Hom-alt / het calls when the threshold is made stricter (AF >= 0.98, depth >= 50 in all).

Usage: followup_snv.py TABLES_DIR OUTDIR
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from summarize_snv import calls, load  # noqa: E402

RNG = np.random.default_rng(7)
TS = {frozenset("AG"), frozenset("CT")}


def tstv(m: pd.DataFrame) -> str:
    ts = sum(frozenset((r, a)) in TS for r, a in zip(m.ref, m.alt))
    tv = len(m) - ts
    return f"{ts}/{tv} = {ts / tv:.2f}" if tv else "n/a"


def fit_weights(x: np.ndarray, means: list) -> tuple:
    mu = np.array(means)
    w = np.full(len(mu), 1 / len(mu))
    sd = np.full(len(mu), 0.08)
    for _ in range(500):
        d = w * np.exp(-0.5 * ((x[:, None] - mu) / sd) ** 2) / sd
        r = d / d.sum(1, keepdims=True)
        nk = r.sum(0)
        w = nk / nk.sum()
        sd = np.sqrt((r * (x[:, None] - mu) ** 2).sum(0) / nk).clip(0.01, 0.5)
    return w, sd


def main(tabdir: str, outdir: str) -> None:
    out = Path(outdir)
    rep = []
    names, m, R, A = load(Path(tabdir), "ecurv")
    dp = R + A
    keep = (m.qual.to_numpy() >= 30) & (dp >= 20).all(1)
    m, r, a, dp = m[keep].reset_index(drop=True), R[keep], A[keep], dp[keep]
    af = a / dp
    g = calls(r, a)
    rows = []
    for i, lib in enumerate(names):
        o = [j for j in range(len(names)) if j != i]
        cons = a[:, o].sum(1) / dp[:, o].sum(1)
        d_obs = np.abs(af[:, i] - cons).mean()
        sim = RNG.binomial(dp[:, i], cons) / dp[:, i]
        d_exp = np.abs(sim - cons).mean()
        homref_o = (a[:, o].sum(1) == 0) & (dp[:, o].sum(1) >= 500)
        homalt_o = (r[:, o].sum(1) == 0) & (dp[:, o].sum(1) >= 500)
        foreign = (af[homref_o, i] >= 0.05).sum() + (af[homalt_o, i] <= 0.95).sum()
        het = (cons >= 0.15) & (cons <= 0.85)
        toward = (np.abs(af[het, i] - 0.5) < np.abs(cons[het] - 0.5)).mean()
        rows.append(dict(lib=lib, median_depth=int(np.median(dp[:, i])), mean_abs_dAF_vs_LOO=round(d_obs, 4),
                         binomial_expected=round(d_exp, 4), excess=round(d_obs - d_exp, 4),
                         n_fixed_sites=int(homref_o.sum() + homalt_o.sum()), foreign_allele_sites=int(foreign),
                         frac_het_dev_toward_0p5=round(float(toward), 3),
                         corr_AF_vs_LOO_het=round(float(np.corrcoef(af[het, i], cons[het])[0, 1]), 4)))
    t = pd.DataFrame(rows)
    t.to_csv(out / "ecurv_per_library_identity.tsv", sep="\t", index=False)
    rep.append("per-library identity diagnostics (ecurv_per_library_identity.tsv):")
    rep.append(t.to_string(index=False))
    # Ts/Tv
    het_all = (g == 1).mean(1) >= 0.9
    hom_all = (g == 2).mean(1) >= 0.9
    rep.append(f"\nTs/Tv  het in >= 90% libs: {tstv(m[het_all])};  hom-alt in >= 90% libs: {tstv(m[hom_all])}")
    strict = (dp >= 50).all(1) & (af >= 0.98).all(1)
    rep.append(f"strict hom-alt (AF >= 0.98 and depth >= 50 in all 24): {int(strict.sum())}; Ts/Tv {tstv(m[strict])}")
    # 4x weights on pooled AF
    pooled = a.sum(1) / dp.sum(1)
    x = pooled[(pooled >= 0.1) & (pooled <= 0.9)]
    w, sd = fit_weights(x, [0.25, 0.5, 0.75])
    rep.append(f"pooled het AF, fixed 4x means 0.25/0.5/0.75: weights {np.round(w, 3).tolist()}, SDs {np.round(sd, 3).tolist()}")
    w3, sd3 = fit_weights(x, [1 / 3, 2 / 3])
    w2, sd2 = fit_weights(x, [0.5])
    rep.append(f"  3x weights {np.round(w3, 3).tolist()} SDs {np.round(sd3, 3).tolist()}; 2x SD {np.round(sd2, 3).tolist()}")
    hist, edges = np.histogram(x, bins=np.linspace(0.1, 0.9, 17))
    rep.append("pooled het AF histogram (0.05 bins from 0.10): " + " ".join(str(h) for h in hist))
    (out / "followup_report.txt").write_text("\n".join(rep) + "\n")
    print("\n".join(rep))


if __name__ == "__main__":
    main(*sys.argv[1:3])
