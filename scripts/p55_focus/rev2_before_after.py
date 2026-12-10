#!/usr/bin/env python3
"""P55 focus rev2 (2026-10-08): before -> after table for the P37C_1_Rep3 exclusion (quarantine Q28.1).

"before" = analysis/p55_focus/inclusive72/ (72 libraries, rev1 outputs, now the sensitivity analysis);
"after"  = analysis/p55_focus/ (71 libraries, primary). Both sides are read with the same code.
Writes analysis/p55_focus/rev2_before_after.tsv (claim, metric, before_72, after_71, changed).
Usage: python3 scripts/p55_focus/rev2_before_after.py
"""
import gzip
import re
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
NEW = ROOT / "analysis/p55_focus"
OLD = NEW / "inclusive72"


def tsv(root, name):
    return pd.read_csv(root / name, sep="\t")


def f3(x):
    return f"{x:.3f}"


def metrics(root):
    m = []
    add = lambda claim, name, val: m.append((claim, name, val))  # noqa: E731
    # PF1: filter, dispersion, concordance (job log of the joint fit)
    log = next((root / "jobs").glob("p55_focus_*.out"), None)
    logs = sorted((root / "jobs").glob("p55_focus_*.out"))
    jl = [p for p in logs if "== baseline" in p.read_text()]
    if jl:
        t = jl[0].read_text()
        add("PF1", "genes after filter", re.search(r"genes after filter: (\d+)", t).group(1))
        add("PF1", "joint baseline median final dispersion",
            re.search(r"== baseline:.*?median final ([\d.]+)", t, re.S).group(1))
        pg = re.findall(r"^\s+(D|P37|P55)\s+T3 DE\s+(\d+) \| dispersion median gene-wise [\d.]+ final ([\d.]+)", t, re.M)
        add("PF1", "per-genotype refit T3 DE D/P37/P55", " / ".join(f"{int(n):,}" for _, n, _ in pg))
        add("PF1", "per-genotype median dispersion D/P37/P55", " / ".join(d for *_, d in pg))
    del log
    conc = tsv(root, "concordance_joint_vs_pergenotype.tsv")
    num = conc.select_dtypes("number")
    rho = [c for c in conc.columns if "rho" in c.lower()]
    if rho:
        add("PF1", "joint vs per-genotype rho range", f"{conc[rho[0]].min():.3f}-{conc[rho[0]].max():.3f}")
    del num
    # PF2/PF3: contrast counts
    cc = tsv(root, "contrast_counts.tsv")
    for _, r in cc.iterrows():
        add("PF2/PF3", f"{r.variant} ({r.contrast}) {r.time}: padj (up/down); lfcT1; tested; harvest; diel",
            f"{r.n_padj:,} ({r.up:,}/{r.down:,}); {r.n_lfcThreshold1:,}; {r.tested:,}; {r.n_in_harvest}; {r.in_diel}")
    # PF4 amplitude ratios
    am = tsv(root, "rev1_amplitude_ratios.tsv")
    for src in ("baseline", "pergenotype_fits"):
        x = am[am.source == src]
        for _, r in x.iterrows():
            ci = f" [{r.ci_lo:.3f}, {r.ci_hi:.3f}]" if pd.notna(r.ci_lo) else ""
            add("PF4", f"amplitude {src} {r.pair} ({r.direction}; selected on {r.selected_on})",
                f"{r.ratio:.3f}{ci} n {int(r.n):,}")
    # PF10 library amplitudes and without-weak-replicate
    la = tsv(root, "rev1_library_amplitudes.tsv")
    for g, x in la.groupby("genotype", sort=False):
        add("PF10", f"{g} per-library amplitude (independent) Rep1/2/3",
            " / ".join(f"{v:.2f}" for v in x.sort_values("library").amplitude_independent))
        add("PF10", f"{g} per-library amplitude log2(CPM+1), D-selected Rep1/2/3",
            " / ".join(f"{v:.2f}" for v in x.sort_values("library").amplitude_log2cpm1_Dselected))
        add("PF10", f"{g} per-library dehydrin / RBCS centred Rep1/2/3",
            " / ".join(f"{a:+.2f}/{b:+.2f}" for a, b in zip(x.sort_values("library").dehydrin_centred,
                                                            x.sort_values("library").RBCS_centred)))
    add("PF10", "n D-selected genes", f"{int(la.n_Dselected.iloc[0]):,}")
    ra = tsv(root, "rev1_replicate_amplitudes.tsv")
    for (g, lib), x in ra[ra.independent].groupby(["genotype", "library"]):
        add("PF10", f"replicate amplitude {lib} (selected on " + ", ".join(x.selected_on) + ")",
            " / ".join(f"{v:.2f}" for v in x.amplitude))
    ww = tsv(root, "rev1_without_weak_replicate.tsv")
    for _, r in ww.iterrows():
        for c in ww.columns[1:]:
            v = r[c]
            add("PF10", f"{r.fit}: {c}", f"{v:.3f}" if isinstance(v, float) and not float(v).is_integer() else f"{int(v):,}")
    # PF5 markers
    mk = tsv(root, "marker_check.tsv")
    for (v, fam), x in mk.groupby(["variant", "family"], sort=False):
        add("PF5", f"marker {v} {fam} median T3 beta D/P37/P55 (n)",
            " / ".join(f"{b:+.2f}" for b in x.set_index("genotype").loc[["D", "P37", "P55"], "median_beta_T3"])
            + f" ({int(x.n_genes.iloc[0])}); pass {bool(x['pass'].all())}")
    # PF6 classes
    ps = tsv(root, "p55_specific_summary.tsv")
    for _, r in ps.iterrows():
        add("PF6", f"{r['set']} {r.cls} {r.direction}: n; harvest; diel; kept nh/do/fc; sig a&b",
            f"{r.n}; {r.harvest}; {r.diel}; {r.kept_noharvest}/{r.kept_dropoff}/{r.kept_fcadj}; {r.sig_a_and_b}")
    # PF7 enrichment
    en = tsv(root, "enrichment_p55_specific.tsv")
    sig = en[en.padj < 0.05] if "padj" in en.columns else en.iloc[0:0]
    grp = [c for c in ("set", "cls", "direction", "background") if c in en.columns]
    if len(sig):
        for k, x in sig.groupby(grp):
            add("PF7", "enriched terms padj<0.05 " + " ".join(map(str, k if isinstance(k, tuple) else (k,))), str(len(x)))
    for tid in ("IPR027923", "IPR002016", "IPR001087", "IPR000782", "IPR007125"):
        x = en[(en.id == tid)] if "id" in en.columns else en.iloc[0:0]
        for _, r in x.iterrows():
            lab = " ".join(str(r[c]) for c in grp)
            if r.padj < 0.05:
                add("PF7", f"{tid} {lab}: k/K fold padj", f"{r.k}/{r.K} x{r.fold:.1f} {r.padj:.2g}")
    # PF8 rho
    rb = tsv(root, "rho_curvula_bootstrap.tsv")
    for _, r in rb.iterrows():
        if pd.notna(r.get("diff")):
            add("PF8", f"rho {r.curvula} {r.genotype} {r.stat}", f"{r['diff']:+.3f} [{r.ci_lo:+.3f}, {r.ci_hi:+.3f}] n {int(r.n):,}")
        else:
            add("PF8", f"rho {r.curvula} {r.genotype} A/B", f"{r.rho_A:.3f} / {r.rho_B:.3f} n {int(r.n):,}")
    rl = tsv(root, "rev1_rho_loo.tsv")
    x = rl[rl.dropped.notna() & (rl.dropped != "none")] if "dropped" in rl.columns else rl
    add("PF8", "rho LOO P55-D range (negative in k/n)",
        f"{x.diff_P55_D.min():+.3f} to {x.diff_P55_D.max():+.3f} ({(x.diff_P55_D < 0).sum()}/{len(x)})")
    add("PF8", "rho LOO P55-P37 range (positive in k/n)",
        f"{x.diff_P55_P37.min():+.3f} to {x.diff_P55_P37.max():+.3f} ({(x.diff_P55_P37 > 0).sum()}/{len(x)})")
    # PF9 HEB
    hb = tsv(root, "heb_interaction_summary.tsv")
    for _, r in hb.iterrows():
        add("PF9", f"HEB ({r.contrast}) T3: n padj (pct) of tested; toward A pct [CI] p",
            f"{r.n_padj} ({r.pct:.1f}%) of {r.tested:,}; {r.toward_A} {r.pct_toward_A:.1f}% [{r.ci_lo:.1f}, {r.ci_hi:.1f}] p {r.binom_p:.2g}")
    hr = tsv(root, "rev1_heb_robustness.tsv")
    for c, x in hr.groupby("contrast"):
        lo = x[x.variant.str.startswith("loo_")]
        add("PF13", f"HEB ({c}) LOO n padj range; retained range", f"{lo.n_padj.min()}-{lo.n_padj.max()}; "
            f"{lo.baseline_retained.min()}-{lo.baseline_retained.max()}")
        for v in ("fcadj", "dropoff"):
            y = x[x.variant == v]
            if len(y):
                add("PF13", f"HEB ({c}) {v} n padj (retained)", f"{int(y.n_padj.iloc[0])} ({int(y.baseline_retained.iloc[0])})")
    add("PF13", "HEB toward-A range over omissions",
        f"{hr[hr.variant.str.startswith('loo_')].pct_toward_A.min():.1f}-{hr[hr.variant.str.startswith('loo_')].pct_toward_A.max():.1f}")
    add("PF13", "HEB variant x contrast fits with binomial P<0.05", f"{(hr.binom_p_toward_A < 0.05).sum()} of {len(hr)}")
    # PF11 scaling / residuals
    sf = tsv(root, "rev1_scaling_fits.tsv")
    for _, r in sf[(sf.method.isin(["york_origin", "ols_origin", "deming_origin"]))].iterrows():
        ci = f" [{r.ci_lo:.3f}, {r.ci_hi:.3f}]" if pd.notna(r.ci_lo) else ""
        add("PF11", f"scaling {r.universe} {r.pair} {r.direction} {r.method}", f"{r.slope:.3f}{ci} n {int(r.n):,}")
    rs = tsv(root, "rev1_residual_summary.tsv")
    for _, r in rs.iterrows():
        add("PF11", f"residuals {r.slope_model} {r.direction}: n padj (stronger/weaker); universe",
            f"{r.n_padj} ({r.P55_stronger_than_scaled}/{r.P55_weaker_than_scaled}); {r.n_universe:,}")
    sl = tsv(root, "rev1_slope_sensitivity.tsv")
    for _, r in sl.iterrows():
        # rev2: the fixed universe was labelled fixed_baseline_20318 in rev1 (its size on 72 libraries)
        add("PF11", "slope sensitivity " + re.sub(r"fixed_baseline_\d+", "fixed_baseline", " ".join(str(r[c]) for c in sl.columns[:2])),
            "; ".join(f"{c} {r[c]}" for c in sl.columns[2:]))
    # PF12 dispersion
    ds = tsv(root, "rev1_dispersion_sensitivity.tsv")
    for _, r in ds.iterrows():
        add("PF12", f"dispersion {r.method} ({r.contrast}) {r.time}: n padj (retained of joint); lfcT1; SE ratio",
            f"{r.n_padj} ({r.joint_hits_retained} of {r.joint_hits}); {r.n_lfcThreshold1}; {r.median_se_ratio_vs_joint:.2f}")
    # C1 omissions
    lc = tsv(root, "rev1_loo_contrasts.tsv")
    for c, x in lc.groupby("contrast"):
        lo, hi = x.loc[x.n_padj.idxmin()], x.loc[x.n_padj.idxmax()]
        add("PF2/PF3", f"LOO ({c}) T3 range", f"{lo.n_padj:,} (-{lo.dropped}) - {hi.n_padj:,} (-{hi.dropped}); "
            f"retained {x.retained_frac.min():.2f}-{x.retained_frac.max():.2f}")
    # PF14 T2 markers
    t2 = tsv(root, "rev1_t2_markers.tsv")
    for _, r in t2[t2.time == "T2"].iterrows():
        add("PF14", f"T2 marker {r.family} D/P37/P55 (P55-D); n P55-D padj",
            f"{r.median_beta_D:.2f} / {r.median_beta_P37:.2f} / {r.median_beta_P55:.2f} ({r.median_P55_minus_D:+.2f}); {r.n_P55_minus_D_padj}")
    # PF15 candidates
    cs = tsv(root, "rev1_candidate_summary.tsv")
    for _, r in cs.iterrows():
        add("PF15", f"candidates {r.cls} {r.subclass}: n; tier1; tier2", f"{r.n}; {r.tier1}; {r.tier2}")
    return m


def main():
    old, new = metrics(OLD), metrics(NEW)
    o = {(c, k): v for c, k, v in old}
    rows = []
    seen = set()
    for c, k, v in new:
        b = o.get((c, k), "—")
        rows.append(dict(claim=c, metric=k, before_72=b, after_71=v, changed="yes" if b != v else ""))
        seen.add((c, k))
    for c, k, v in old:
        if (c, k) not in seen:
            rows.append(dict(claim=c, metric=k, before_72=v, after_71="—", changed="yes"))
    df = pd.DataFrame(rows)
    df.to_csv(NEW / "rev2_before_after.tsv", sep="\t", index=False)
    print(f"{len(df)} metrics, {int((df.changed == 'yes').sum())} changed -> {NEW / 'rev2_before_after.tsv'}")


if __name__ == "__main__":
    _ = gzip  # noqa: F841 (kept for symmetry with the v3.0 before_after.py, which reads gz snapshots)
    main()
