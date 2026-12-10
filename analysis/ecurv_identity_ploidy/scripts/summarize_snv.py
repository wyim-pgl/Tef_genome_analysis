#!/usr/bin/env python3
"""Expressed-SNV identity and allele-balance (ploidy) summary for the 24 E. curvula libraries
on CERZOS_E.curvula1.0, with the 72 tef libraries on hap1 as a calibration set.

Usage: summarize_snv.py TABLES_DIR OUTDIR
TABLES_DIR (from 02_call.sbatch): ecurv_ad.tsv.gz, ecurv_samples.txt, teff_ad.tsv.gz,
teff_samples.txt, callable.tsv.

Definitions (fixed before looking at the data):
  site set S(group): biallelic SNV, QUAL >= 30, ref+alt depth >= 20 in every library of the group
  per-library call from allele depth: AF = alt/(ref+alt);
    hom-ref AF < 0.10 or alt < 2; hom-alt AF > 0.90 or ref < 2; het otherwise
  callable bases: positions with depth >= 20 (MAPQ >= 50, BQ >= 20) in every library of the group
  confident genotype (clonality test): depth >= 50; hom AF <= 0.02 or >= 0.98; het 0.25-0.75
  allele-balance models (nQuire-style; Weiss et al. 2018): Gaussian mixture on het AF in
    [0.1, 0.9] with fixed means 2x {0.5}, 3x {1/3, 2/3}, 4x {0.25, 0.5, 0.75}, free weights and
    SDs, compared with a free 3-component mixture (delta logL; the smallest delta fits best)
"""
import gzip
import sys
from itertools import combinations
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

RNG = np.random.default_rng(20261118)
MODELS = {"2x": [0.5], "3x": [1 / 3, 2 / 3], "4x": [0.25, 0.5, 0.75]}
report: list[str] = []


def say(s: str = "") -> None:
    report.append(str(s))
    print(s)


def load(tab: Path, prefix: str) -> tuple[list, pd.DataFrame, np.ndarray, np.ndarray]:
    names = [x.strip() for x in open(tab / f"{prefix}_samples.txt") if x.strip()]
    meta, R, A = [], [], []
    with gzip.open(tab / f"{prefix}_ad.tsv.gz", "rt") as fh:
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            try:
                q = float(f[4])
            except ValueError:
                continue
            ra = [x.split(",") for x in f[5:]]
            if any(len(x) != 2 or "." in x for x in ra):
                continue
            meta.append((f[0], int(f[1]), f[2], f[3], q))
            R.append([int(x[0]) for x in ra])
            A.append([int(x[1]) for x in ra])
    m = pd.DataFrame(meta, columns=["chrom", "pos", "ref", "alt", "qual"])
    return names, m, np.array(R), np.array(A)


def calls(r: np.ndarray, a: np.ndarray) -> np.ndarray:
    dp = r + a
    af = np.divide(a, dp, out=np.zeros_like(a, float), where=dp > 0)
    g = np.ones_like(a)
    g[(af < 0.10) | (a < 2)] = 0
    g[((af > 0.90) | (r < 2)) & ~((af < 0.10) | (a < 2))] = 2
    return g


def fit_mix(x: np.ndarray, means: list | None, k: int = 3, iters: int = 300) -> float:
    """EM for a Gaussian mixture on x; fixed means if given, else k free means. Returns logL."""
    if means is None:
        mu = np.quantile(x, np.linspace(0.2, 0.8, k))
        fixed = False
    else:
        mu = np.array(means, float)
        fixed = True
    kk = len(mu)
    w = np.full(kk, 1 / kk)
    sd = np.full(kk, 0.08)
    ll_old = -np.inf
    for _ in range(iters):
        dens = w * np.exp(-0.5 * ((x[:, None] - mu) / sd) ** 2) / (sd * np.sqrt(2 * np.pi))
        tot = dens.sum(1) + 1e-300
        ll = np.log(tot).sum()
        resp = dens / tot[:, None]
        nk = resp.sum(0) + 1e-9
        w = nk / nk.sum()
        if not fixed:
            mu = (resp * x[:, None]).sum(0) / nk
        sd = np.sqrt((resp * (x[:, None] - mu) ** 2).sum(0) / nk).clip(0.01, 0.5)
        if ll - ll_old < 1e-6:
            break
        ll_old = ll
    return float(ll)


def model_table(x: np.ndarray) -> dict:
    free = fit_mix(x, None)
    out = {"n_het": len(x), "logL_free": round(free, 1)}
    for k, m in MODELS.items():
        out[f"dlogL_{k}"] = round(free - fit_mix(x, m), 1)
    out["best"] = min(MODELS, key=lambda k: out[f"dlogL_{k}"])
    out["frac_AF_0.45_0.55"] = round(float(((x >= 0.45) & (x <= 0.55)).mean()), 3)
    out["frac_AF_0.20_0.30_or_0.70_0.80"] = round(
        float((((x >= 0.2) & (x <= 0.3)) | ((x >= 0.7) & (x <= 0.8))).mean()), 3)
    out["median_minor_AF"] = round(float(np.median(np.minimum(x, 1 - x))), 3)
    return out


def simulate(depths: np.ndarray, peaks: list) -> np.ndarray:
    p = RNG.choice(peaks, size=len(depths))
    a = RNG.binomial(depths, p)
    af = a / depths
    keep = (af >= 0.1) & (af <= 0.9) & (a >= 2) & (depths - a >= 2)
    return af[keep]


def pair_stats(g: np.ndarray, af: np.ndarray, dp: np.ndarray, names: list) -> pd.DataFrame:
    rows = []
    conf_hom = (dp >= 50) & ((af <= 0.02) | (af >= 0.98))
    conf_het = (dp >= 50) & (af >= 0.25) & (af <= 0.75)
    for i, j in combinations(range(len(names)), 2):
        inf = (g[:, i] > 0) | (g[:, j] > 0)
        conc = float((g[inf, i] == g[inf, j]).mean()) if inf.sum() else np.nan
        dist = float(np.abs(af[:, i] - af[:, j]).mean())
        opp = int(((g[:, i] == 0) & (g[:, j] == 2) | (g[:, i] == 2) & (g[:, j] == 0)).sum())
        hh = int(((conf_hom[:, i] & conf_het[:, j]) | (conf_het[:, i] & conf_hom[:, j])).sum())
        both = int(((conf_hom[:, i] | conf_het[:, i]) & (conf_hom[:, j] | conf_het[:, j])).sum())
        rows.append(dict(a=names[i], b=names[j], n_inf=int(inf.sum()), concordance=round(conc, 4),
                         mean_abs_dAF=round(dist, 4), opposite_hom=opp, conf_hom_vs_het=hh,
                         conf_both=both, conf_hom_vs_het_frac=round(hh / both, 5) if both else np.nan))
    return pd.DataFrame(rows)


def group_block(label: str, names: list, m: pd.DataFrame, R: np.ndarray, A: np.ndarray,
                cols: list, callable_bp: int) -> dict:
    r, a = R[:, cols], A[:, cols]
    dp = r + a
    keep = (m.qual.to_numpy() >= 30) & (dp >= 20).all(1)
    r, a, dp = r[keep], a[keep], dp[keep]
    af = a / dp
    g = calls(r, a)
    nm = [names[c] for c in cols]
    per = pd.DataFrame(dict(lib=nm, n_sites=keep.sum(), het=(g == 1).sum(0), hom_alt=(g == 2).sum(0)))
    per["het_per_kb"] = (per.het / callable_bp * 1e3).round(4)
    per["homalt_per_kb"] = (per.hom_alt / callable_bp * 1e3).round(4)
    het_any = (g == 1).any(1)
    het_all = (g == 1).mean(1) >= 0.9
    pooled_af = a.sum(1) / dp.sum(1)
    pooled_het = (pooled_af >= 0.1) & (pooled_af <= 0.9)
    say(f"\n== {label}: {len(cols)} libraries; callable bp (depth >= 20 in all) {callable_bp:,}; "
        f"sites QUAL>=30 & DP>=20 in all: {int(keep.sum()):,}")
    say(f"  per-library het per kb callable: median {per.het_per_kb.median():.3f} "
        f"[{per.het_per_kb.min():.3f}-{per.het_per_kb.max():.3f}]; hom-alt per kb: median "
        f"{per.homalt_per_kb.median():.3f} [{per.homalt_per_kb.min():.3f}-{per.homalt_per_kb.max():.3f}]")
    say(f"  sites het in >= 90% of libraries: {int(het_all.sum()):,}; het in >= 1 library: {int(het_any.sum()):,}; "
        f"pooled-AF het sites: {int(pooled_het.sum()):,} ({pooled_het.sum() / callable_bp * 1e3:.3f} per kb)")
    return dict(label=label, names=nm, g=g, af=af, dp=dp, per=per, pooled_af=pooled_af,
                pooled_het=pooled_het, het_all=het_all, callable=callable_bp, keep=keep, m=m[keep])


def main(tabdir: str, outdir: str) -> None:
    tab, out = Path(tabdir), Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    cal = pd.read_csv(tab / "callable.tsv", sep="\t", header=None, names=["group", "what", "n", "total"])
    calall = cal[cal.what == "all"].set_index("group")
    say("callable bases (depth >= 20 in all libraries of the group / target bases):")
    for gname, row in calall.iterrows():
        say(f"  {gname}: {row.n:,} / {row.total:,}")
    en, em, ER, EA = load(tab, "ecurv")
    tn, tm, TR, TA = load(tab, "teff")
    say(f"biallelic SNV records: curvula {len(em):,}; tef {len(tm):,}")
    blocks = {"E. curvula (CERZOS)": group_block("E. curvula (CERZOS)", en, em, ER, EA,
                                                 list(range(len(en))), int(calall.loc["ecurv", "n"]))}
    for ln in ["D", "P37", "P55"]:
        order = [x.strip() for x in open(tab / f"teff_{ln}_order.txt") if x.strip()]
        cols = [tn.index(x) for x in order]
        blocks[f"tef {ln} (hap1)"] = group_block(f"tef {ln} (hap1)", tn, tm, TR, TA, cols,
                                                 int(calall.loc[f"teff_{ln}", "n"]))
    pd.concat([b["per"].assign(group=k) for k, b in blocks.items()]).to_csv(
        out / "per_library_het_homalt.tsv", sep="\t", index=False)

    # ---- allele balance models
    say("\n== allele-balance models (het AF in [0.1, 0.9]; delta logL vs free 3-component mixture; smaller = better)")
    mrows = []
    for k, b in blocks.items():
        for i, lib in enumerate(b["names"]):
            x = b["af"][b["g"][:, i] == 1, i]
            x = x[(x >= 0.1) & (x <= 0.9)]
            if len(x) >= 30:
                mrows.append(dict(group=k, unit=lib, **model_table(x)))
        x = b["pooled_af"][b["pooled_het"]]
        if len(x) >= 30:
            mrows.append(dict(group=k, unit="POOLED", **model_table(x)))
        x = b["af"][b["het_all"]].mean(1)
        x = x[(x >= 0.1) & (x <= 0.9)]
        if len(x) >= 30:
            mrows.append(dict(group=k, unit="MEAN_AF_het_in_90pct", **model_table(x)))
    mt = pd.DataFrame(mrows)
    mt.to_csv(out / "allele_balance_models.tsv", sep="\t", index=False)
    for k in blocks:
        s = mt[(mt.group == k) & ~mt.unit.isin(["POOLED", "MEAN_AF_het_in_90pct"])]
        if len(s):
            say(f"  {k} per library: best model counts {s.best.value_counts().to_dict()}; median n_het {s.n_het.median():.0f}; "
                f"median frac AF 0.45-0.55 {s['frac_AF_0.45_0.55'].median():.3f}; "
                f"median frac AF 0.2-0.3/0.7-0.8 {s['frac_AF_0.20_0.30_or_0.70_0.80'].median():.3f}; "
                f"median minor AF {s.median_minor_AF.median():.3f}")
        for u in ["POOLED", "MEAN_AF_het_in_90pct"]:
            p = mt[(mt.group == k) & (mt.unit == u)]
            if len(p):
                p = p.iloc[0]
                say(f"  {k} {u}: n {p.n_het}, dlogL 2x {p['dlogL_2x']} 3x {p['dlogL_3x']} 4x {p['dlogL_4x']} -> {p.best}; "
                    f"frac 0.45-0.55 {p['frac_AF_0.45_0.55']}, frac 0.2-0.3/0.7-0.8 {p['frac_AF_0.20_0.30_or_0.70_0.80']}, "
                    f"median minor AF {p.median_minor_AF}")

    # ---- calibration: simulated binomial at curvula depths, and empirical tef D x P55 mixtures
    E = blocks["E. curvula (CERZOS)"]
    het_depths = np.concatenate([E["dp"][E["g"][:, i] == 1, i] for i in range(len(E["names"]))])
    sim = {k: simulate(het_depths, v) for k, v in MODELS.items()}
    say("\n== calibration")
    for k, x in sim.items():
        mtab = model_table(x[:20000])
        say(f"  simulated {k} at curvula het-site depths (binomial only): best {mtab['best']}, "
            f"dlogL 2x {mtab['dlogL_2x']} 4x {mtab['dlogL_4x']}, frac 0.45-0.55 {mtab['frac_AF_0.45_0.55']}, "
            f"frac 0.2-0.3/0.7-0.8 {mtab['frac_AF_0.20_0.30_or_0.70_0.80']}")
    # empirical mixtures: pooled D and P55 counts (library-size normalised by total depth at the sites)
    D, P = blocks["tef D (hap1)"], blocks["tef P55 (hap1)"]
    common = D["m"].merge(P["m"].reset_index(), on=["chrom", "pos"], suffixes=("", "_p"))
    dkey = {(c, p): i for i, (c, p) in enumerate(zip(D["m"].chrom, D["m"].pos))}
    pkey = {(c, p): i for i, (c, p) in enumerate(zip(P["m"].chrom, P["m"].pos))}
    di = np.array([dkey[(c, p)] for c, p in zip(common.chrom, common.pos)], int)
    pi = np.array([pkey[(c, p)] for c, p in zip(common.chrom, common.pos)], int)
    da = (D["af"][di] * D["dp"][di]).sum(1); dd = D["dp"][di].sum(1)
    pa = (P["af"][pi] * P["dp"][pi]).sum(1); pd_ = P["dp"][pi].sum(1)
    diff = ((da / dd <= 0.02) & (pa / pd_ >= 0.98)) | ((da / dd >= 0.98) & (pa / pd_ <= 0.02))
    say(f"  tef D vs P55 opposite-homozygous sites (pooled, both called): {int(diff.sum())}")
    mix = {}
    for f in (0.5, 0.25):
        nd, npp = dd[diff] / dd[diff].sum(), pd_[diff] / pd_[diff].sum()   # per-site expression share
        tot = (1 - f) * nd + f * npp
        p_alt = ((1 - f) * nd * (da[diff] / dd[diff]) + f * npp * (pa[diff] / pd_[diff])) / tot
        depth = RNG.choice(het_depths, size=diff.sum())
        x = simulate_from_p(depth, p_alt)
        mix[f] = x
        mtab = model_table(x) if len(x) >= 30 else {}
        say(f"  empirical D:P55 = {1-f:.2f}:{f:.2f} mixture at curvula depths (real cis-expression differences): "
            f"n {len(x)}, best {mtab.get('best')}, dlogL 2x {mtab.get('dlogL_2x')} 4x {mtab.get('dlogL_4x')}, "
            f"median minor AF {mtab.get('median_minor_AF')}")

    # ---- identity / concordance
    say("\n== pairwise genotype concordance (sites where either library is non-ref) and mean |dAF|")
    pairs = {}
    for k, b in blocks.items():
        pairs[k] = pair_stats(b["g"], b["af"], b["dp"], b["names"]).assign(group=k)
    tef_all = blocks_all_tef(tn, tm, TR, TA)
    tp = pair_stats(tef_all["g"], tef_all["af"], tef_all["dp"], tef_all["names"])
    lab = {n: n.split("_")[0].rstrip("C") for n in tef_all["names"]}
    tp["la"], tp["lb"] = tp.a.map(lab), tp.b.map(lab)
    pd.concat(list(pairs.values())).to_csv(out / "pairwise_within_group.tsv", sep="\t", index=False)
    tp.to_csv(out / "pairwise_teff72_common_sites.tsv", sep="\t", index=False)
    ep = pairs["E. curvula (CERZOS)"]
    say(f"  curvula 276 pairs: concordance median {ep.concordance.median():.4f} [{ep.concordance.min():.4f}-{ep.concordance.max():.4f}]; "
        f"mean|dAF| median {ep.mean_abs_dAF.median():.4f} [max {ep.mean_abs_dAF.max():.4f}]; opposite-hom sites per pair median "
        f"{ep.opposite_hom.median():.0f} [max {ep.opposite_hom.max()}]; confident hom-vs-het fraction median "
        f"{ep.conf_hom_vs_het_frac.median():.5f} [max {ep.conf_hom_vs_het_frac.max():.5f}]")
    x37 = "P37C_1_Rep3"
    for nm, sel in [("tef same line (excl. P37C_1_Rep3)", (tp.la == tp.lb) & (tp.a != x37) & (tp.b != x37)),
                    ("tef P37C_1_Rep3 vs P37", ((tp.a == x37) | (tp.b == x37)) & (tp.la == "P37") & (tp.lb == "P37")),
                    ("tef different lines", (tp.la != tp.lb) & (tp.a != x37) & (tp.b != x37))]:
        s = tp[sel]
        say(f"  {nm} (n {len(s)}, {tef_all['n']} sites DP>=20 in all 72): concordance median {s.concordance.median():.4f} "
            f"[{s.concordance.min():.4f}-{s.concordance.max():.4f}]; mean|dAF| median {s.mean_abs_dAF.median():.4f}; "
            f"opposite-hom median {s.opposite_hom.median():.0f}; conf hom-vs-het frac median {s.conf_hom_vs_het_frac.median():.5f}")
    # per library outlier score for curvula
    names = E["names"]
    cm = pd.DataFrame(np.eye(len(names)), index=names, columns=names)
    dm = pd.DataFrame(np.zeros((len(names), len(names))), index=names, columns=names)
    for _, rw in ep.iterrows():
        cm.loc[rw.a, rw.b] = cm.loc[rw.b, rw.a] = rw.concordance
        dm.loc[rw.a, rw.b] = dm.loc[rw.b, rw.a] = rw.mean_abs_dAF
    cm.to_csv(out / "ecurv_concordance_matrix.tsv", sep="\t")
    dm.round(4).to_csv(out / "ecurv_meanabsdAF_matrix.tsv", sep="\t")
    med = cm.where(~np.eye(len(names), dtype=bool)).median(axis=1)
    mad = np.median(np.abs(med - med.median())) or 1e-9
    say("  curvula per-library median concordance to the other 23: min " +
        f"{med.min():.4f} ({med.idxmin()}), median {med.median():.4f}; robust z of the lowest {((med.min() - med.median()) / (1.4826 * mad)):.1f}")
    # distance to reference
    say("\n== distance to the reference accession (hom-alt per kb callable; tef P37 = reference accession of hap1)")
    for k, b in blocks.items():
        say(f"  {k}: hom-alt/kb median {b['per'].homalt_per_kb.median():.4f}; het/kb median {b['per'].het_per_kb.median():.4f}; "
            f"pooled hom-alt sites (pooled AF >= 0.98) {int((b['pooled_af'] >= 0.98).sum())} = "
            f"{(b['pooled_af'] >= 0.98).sum() / b['callable'] * 1e3:.4f}/kb")

    # ---- figures
    fig, ax = plt.subplots(2, 3, figsize=(13, 7.5))
    bins = np.linspace(0, 1, 51)
    for a, (k, b) in zip(ax.flat[:4], blocks.items()):
        x = b["pooled_af"][b["pooled_het"]]
        a.hist(x, bins=bins, color="#555555", density=True, label=f"pooled, n={len(x)}")
        per = np.concatenate([b["af"][b["g"][:, i] == 1, i] for i in range(len(b["names"]))])
        a.hist(per, bins=bins, histtype="step", color="#cc6677", density=True, lw=1.2,
               label="per-library het calls (all libs)")
        for v in (0.25, 0.5, 0.75):
            a.axvline(v, ls=":", c="k", lw=0.7)
        a.set_title(k, fontsize=10); a.set_xlabel("alt allele fraction"); a.legend(fontsize=7, frameon=False)
    a = ax.flat[4]
    for k, c in zip(MODELS, ["#4477aa", "#999933", "#cc6677"]):
        a.hist(sim[k], bins=bins, histtype="step", density=True, color=c, lw=1.2, label=f"simulated {k}")
    a.set_title("binomial expectation at curvula depths", fontsize=10); a.legend(fontsize=7, frameon=False)
    a.set_xlabel("alt allele fraction")
    a = ax.flat[5]
    for f, c in zip(mix, ["#4477aa", "#cc6677"]):
        a.hist(mix[f], bins=bins, histtype="step", density=True, color=c, lw=1.2,
               label=f"tef D:P55 {1-f:.2f}:{f:.2f} (n={len(mix[f])})")
    a.set_title("empirical mixture control", fontsize=10); a.legend(fontsize=7, frameon=False)
    a.set_xlabel("alt allele fraction")
    for a in ax.flat:
        a.spines[["top", "right"]].set_visible(False)
    fig.tight_layout(); fig.savefig(out / "fig_allele_balance.png", dpi=150)

    fig, ax = plt.subplots(1, 2, figsize=(12, 5))
    im = ax[0].imshow(dm.to_numpy(), cmap="viridis", vmin=0, vmax=max(0.05, float(dm.to_numpy().max())))
    ax[0].set_xticks(range(len(names))); ax[0].set_xticklabels(names, rotation=90, fontsize=6)
    ax[0].set_yticks(range(len(names))); ax[0].set_yticklabels(names, fontsize=6)
    ax[0].set_title("E. curvula: mean |dAF| between libraries"); fig.colorbar(im, ax=ax[0], shrink=0.7)
    groups = [("curvula pairs", ep.mean_abs_dAF),
              ("tef same line", tp[(tp.la == tp.lb) & (tp.a != x37) & (tp.b != x37)].mean_abs_dAF),
              ("P37C_1_Rep3 vs P37", tp[((tp.a == x37) | (tp.b == x37)) & (tp.la == "P37") & (tp.lb == "P37")].mean_abs_dAF),
              ("tef different lines", tp[(tp.la != tp.lb) & (tp.a != x37) & (tp.b != x37)].mean_abs_dAF)]
    ax[1].boxplot([g[1] for g in groups], showfliers=True)
    ax[1].set_xticks(range(1, 5)); ax[1].set_xticklabels([g[0] for g in groups], rotation=20, fontsize=8)
    ax[1].set_ylabel("mean |dAF| per library pair"); ax[1].set_title("Genotype distance: curvula vs tef calibration")
    ax[1].spines[["top", "right"]].set_visible(False)
    fig.tight_layout(); fig.savefig(out / "fig_identity.png", dpi=150)
    (out / "snv_report.txt").write_text("\n".join(report) + "\n")


def simulate_from_p(depths: np.ndarray, p: np.ndarray) -> np.ndarray:
    a = RNG.binomial(depths, p)
    af = a / depths
    keep = (af >= 0.1) & (af <= 0.9) & (a >= 2) & (depths - a >= 2)
    return af[keep]


def blocks_all_tef(tn: list, tm: pd.DataFrame, TR: np.ndarray, TA: np.ndarray) -> dict:
    dp = TR + TA
    keep = (tm.qual.to_numpy() >= 30) & (dp >= 20).all(1)
    r, a = TR[keep], TA[keep]
    d = r + a
    return dict(names=tn, g=calls(r, a), af=a / d, dp=d, n=int(keep.sum()))


if __name__ == "__main__":
    main(*sys.argv[1:3])
