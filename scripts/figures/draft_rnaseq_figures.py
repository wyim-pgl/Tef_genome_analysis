#!/usr/bin/env python3
"""Draft Figs. 4-6 of the integrated paper from canonical result tables (no model refit, no new statistics).

Inputs
  analysis/genome_publication/rna_annotation_impact/inputs/de_simple__DE_simple_{D,P37,P55}.csv  (canonical de_simple copies)
  analysis/ecurv/DE_simple_Ecurvula.csv, analysis/ecurv/triplets.tsv, analysis/ecurv/conserved_drought_triplets.csv
  analysis/heb_inputs/P2_HEB_bias_corrected.csv, P3_simple_summary.csv (fetched from pronghorn heb_v3/, heb_p3_did/)
Outputs (analysis/figures_draft/): fig4_de_landscape, fig5_cross_species, fig6_subgenome (png/pdf), fig_numbers.json,
  t7_heb_threshold_sensitivity.tsv.
Rules: descriptive filter padj<0.05 & |LFC|>=1 (never a twofold test); T0 shown only as the harvest-artefact check;
P37 T1 descriptive; no tolerance ranking is implied by any panel.
"""
import csv
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "analysis" / "figures_draft"
OUT.mkdir(exist_ok=True)
GENO = ["D", "P37", "P55"]
GCOL = {"D": "#1f77b4", "P37": "#ff7f0e", "P55": "#2ca02c"}
TIMES = ["T0", "T1", "T2", "T3"]
NUM = {}


def fnum(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def read_de(path):
    d = {}
    with open(path) as fh:
        for r in csv.DictReader(fh):
            d[r["gene"]] = {t: (fnum(r[f"lfc_{t}"]), fnum(r[f"padj_{t}"])) for t in TIMES}
    return d


def de_counts(d):
    out = {}
    for t in TIMES:
        tested = up = down = 0
        for g, v in d.items():
            lfc, padj = v[t]
            if padj is None:
                continue
            tested += 1
            if padj < 0.05 and lfc is not None and abs(lfc) >= 1:
                if lfc > 0:
                    up += 1
                else:
                    down += 1
        out[t] = dict(tested=tested, up=up, down=down, de=up + down)
    return out


def fig4(de):
    counts = {g: de_counts(de[g]) for g in GENO}
    NUM["fig4_counts"] = counts
    fig, axes = plt.subplots(1, 3, figsize=(10, 3.4), sharey=True)
    for ax, g in zip(axes, GENO):
        ups = [counts[g][t]["up"] for t in TIMES]
        downs = [counts[g][t]["down"] for t in TIMES]
        x = np.arange(4)
        ax.bar(x, ups, color="#c0392b", label="up in drought")
        ax.bar(x, [-d for d in downs], color="#2874a6", label="down in drought")
        for i, t in enumerate(TIMES):
            ax.text(i, ups[i] + 300, f"{ups[i]:,}", ha="center", fontsize=6)
            ax.text(i, -downs[i] - 900, f"{downs[i]:,}", ha="center", fontsize=6)
        ax.axhline(0, color="k", lw=0.6)
        ax.set_xticks(x)
        ax.set_xticklabels(["T0\n(artefact check)", "T1\n(early)" + ("\ndescriptive" if g == "P37" else ""), "T2", "T3"], fontsize=7)
        ax.set_title(f"{g}  (tested at T3: {counts[g]['T3']['tested']:,})", fontsize=9)
        ax.axvspan(-0.5, 0.5, color="#f2f3f4", zorder=0)
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(axis="y", labelsize=7)
    axes[0].set_ylabel("genes passing padj<0.05 & |log2FC|≥1\n(descriptive filter, not a twofold test)", fontsize=7)
    axes[0].legend(fontsize=6, frameon=False, loc="lower left")
    fig.suptitle("Fig. 4 draft  Within-timepoint drought−control DE per genotype (counts are not a tolerance ranking)", fontsize=9)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"fig4_de_landscape.{ext}", dpi=200)


def fig5(de, ecurv, triplets):
    fig = plt.figure(figsize=(11, 3.6))
    gs = fig.add_gridspec(1, 4, width_ratios=[1, 1, 1, 0.9], wspace=0.5)
    stats = {}
    for i, g in enumerate(GENO):
        ax = fig.add_subplot(gs[0, i])
        xs, ys = [], []
        for e, a, b in triplets:
            if e not in ecurv or a not in de[g] or b not in de[g]:
                continue
            le, pe = ecurv[e]["T3"]
            la, pa = de[g][a]["T3"]
            lb, pb = de[g][b]["T3"]
            if None in (le, pe, la, pa, lb, pb):
                continue
            xs += [le, le]
            ys += [la, lb]
        xs, ys = np.array(xs), np.array(ys)
        rho = spearmanr(xs, ys).correlation
        stats[g] = dict(n_points=int(len(xs)), rho_pooled_AB=round(float(rho), 3))
        ax.hexbin(xs, ys, gridsize=60, cmap="Blues", mincnt=1, linewidths=0)
        ax.axhline(0, color="k", lw=0.4)
        ax.axvline(0, color="k", lw=0.4)
        ax.set_xlim(-8, 8)
        ax.set_ylim(-8, 8)
        ax.set_xlabel("E. curvula T3 log2FC (drought−control)", fontsize=7)
        if i == 0:
            ax.set_ylabel("teff T3 log2FC (A and B copies)", fontsize=7)
        ax.set_title(f"{g}: ρ = {rho:.2f} (n = {len(xs)//2:,} triplets)", fontsize=8)
        ax.tick_params(labelsize=6)
    NUM["fig5_scatter"] = stats
    # conserved counts
    ax = fig.add_subplot(gs[0, 3])
    rows = list(csv.DictReader(open(ROOT / "analysis/ecurv/conserved_drought_triplets.csv")))
    c = {t: Counter(r[f"conserved_{t}"] for r in rows if r[f"conserved_{t}"]) for t in ("T2", "T3")}
    NUM["fig5_conserved"] = {t: dict(v) for t, v in c.items()}
    x = np.arange(2)
    ax.bar(x, [c[t]["up"] for t in ("T2", "T3")], color="#c0392b", label="conserved up")
    ax.bar(x, [-c[t]["down"] for t in ("T2", "T3")], color="#2874a6", label="conserved down")
    for i, t in enumerate(("T2", "T3")):
        ax.text(i, c[t]["up"] + 20, f"{c[t]['up']:,}", ha="center", fontsize=7)
        ax.text(i, -c[t]["down"] - 90, f"{c[t]['down']:,}", ha="center", fontsize=7)
    ax.axhline(0, color="k", lw=0.5)
    ax.set_xticks(x)
    ax.set_xticklabels(["T2", "T3"], fontsize=8)
    ax.set_ylabel("triplets: curvula sig. + same direction\nin ≥2 of 3 teff genotypes", fontsize=7)
    ax.legend(fontsize=6, frameon=False, loc="lower left")
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(axis="y", labelsize=7)
    fig.suptitle("Fig. 5 draft  Cross-species conservation of drought responses over 13,685 syntenic triplets", fontsize=9)
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"fig5_cross_species.{ext}", dpi=200, bbox_inches="tight")


def fig6():
    p2 = list(csv.DictReader(open(ROOT / "analysis/heb_inputs/P2_HEB_bias_corrected.csv")))
    fr = np.array([float(r["A_frac_vs_sim"]) for r in p2 if r["A_frac_vs_sim"] not in ("NA", "")])
    clean = np.array([r["clean"] == "TRUE" for r in p2 if r["A_frac_vs_sim"] not in ("NA", "")])
    p = np.array([fnum(r["p_vs_sim"]) if r["p_vs_sim"] not in ("NA", "") else None for r in p2 if r["A_frac_vs_sim"] not in ("NA", "")], dtype=float)
    # BH on p_vs_sim within clean pairs for the threshold table (descriptive sensitivity, T7)
    def bh(pv):
        n = len(pv)
        order = np.argsort(pv)
        adj = np.empty(n)
        prev = 1.0
        for rank, idx in enumerate(order[::-1], start=0):
            k = n - rank
            prev = min(prev, pv[idx] * n / k)
            adj[idx] = prev
        return adj
    sens = []
    for subset_name, mask in (("all", np.ones_like(clean, dtype=bool)), ("clean", clean)):
        pv = p[mask]
        padj = bh(np.nan_to_num(pv, nan=1.0))
        dev = fr[mask] - 0.5
        for thr in (0.0, 0.05, 0.10, 0.15, 0.20, 0.25):
            sel = (padj < 0.05) & (np.abs(dev) >= thr)
            n = int(sel.sum())
            a = int((dev[sel] > 0).sum())
            sens.append(dict(subset=subset_name, abs_dev_threshold=thr, pairs=n, toward_A=a, toward_B=n - a,
                             share_toward_A=round(a / n, 4) if n else None))
    with open(OUT / "t7_heb_threshold_sensitivity.tsv", "w") as fh:
        w = csv.DictWriter(fh, fieldnames=list(sens[0]), delimiter="\t")
        w.writeheader()
        w.writerows(sens)
    NUM["t7_sensitivity"] = sens
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.4))
    ax = axes[0]
    ax.hist(fr[clean], bins=60, color="#7f8c8d")
    ax.axvline(0.5, color="k", lw=0.8)
    ax.set_xlabel("baseline A fraction per homoeolog pair (mapping-bias-corrected; clean pairs)", fontsize=7)
    ax.set_ylabel("pairs", fontsize=8)
    ax.set_title(f"a  Baseline HEB, n = {int(clean.sum()):,} clean pairs; share toward A among |dev|≥0.10 pairs: "
                 f"{[s for s in sens if s['subset']=='clean' and s['abs_dev_threshold']==0.10][0]['share_toward_A']:.3f}", fontsize=7, loc="left")
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(labelsize=7)
    ax = axes[1]
    summ = list(csv.DictReader(open(ROOT / "analysis/heb_inputs/P3_simple_summary.csv")))
    x = np.arange(4)
    w = 0.26
    for j, g in enumerate(GENO):
        fa = [float(next(r["toward_A"] for r in summ if r["genotype"] == g and r["term"] == t)) for t in TIMES]
        fb = [float(next(r["toward_B"] for r in summ if r["genotype"] == g and r["term"] == t)) for t in TIMES]
        ax.bar(x + (j - 1) * w, fa, w, color=GCOL[g], alpha=0.9, label=f"{g} toward A")
        ax.bar(x + (j - 1) * w, fb, w, bottom=fa, color=GCOL[g], alpha=0.45, hatch="//", label=f"{g} toward B")
    ax.set_xticks(x)
    ax.set_xticklabels(["T0\n(artefact check)", "T1", "T2", "T3"], fontsize=7)
    ax.set_ylabel("pairs with drought-shifted A:B ratio\n(padj<0.05, within-timepoint)", fontsize=7)
    ax.legend(fontsize=5, frameon=False, ncol=3)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(axis="y", labelsize=7)
    ax.set_title("b  Drought shifts homoeolog ratios; direction balanced (49.9–50.5% toward A at T3)", fontsize=7, loc="left")
    NUM["fig6_p3"] = summ
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"fig6_subgenome.{ext}", dpi=200)


def main():
    de = {g: read_de(ROOT / f"analysis/genome_publication/rna_annotation_impact/inputs/de_simple__DE_simple_{g}.csv") for g in GENO}
    ecurv = read_de(ROOT / "analysis/ecurv/DE_simple_Ecurvula.csv")
    triplets = [l.rstrip("\n").split("\t") for l in open(ROOT / "analysis/ecurv/triplets.tsv")][1:]
    fig4(de)
    fig5(de, ecurv, triplets)
    fig6()
    (OUT / "fig_numbers.json").write_text(json.dumps(NUM, indent=1) + "\n")
    print(json.dumps({"fig4_T3": {g: NUM["fig4_counts"][g]["T3"] for g in GENO}, "fig5": NUM["fig5_scatter"],
                      "conserved": NUM["fig5_conserved"],
                      "t7_clean": [s for s in NUM["t7_sensitivity"] if s["subset"] == "clean"]}, indent=1))


if __name__ == "__main__":
    main()
