#!/usr/bin/env python3
"""Draft Fig. 4c (early T1 lean of T3-DE genes) and Fig. 6c/d (subgenome-divergent conserved triplets).

4c: for genes DE at T3 (padj<0.05 & |LFC|>=1) in each genotype, lean = sign(LFC_T3) * LFC_T1; plotted as the
    distribution of lean versus the non-DE background. Reproduces analysis/ecurv/early_response_T1.csv
    (D 60.2%, P55 65.0% leaning; P37 descriptive). Canonical de_simple copies are the input.
6c: 447 conserved T3 triplets with a reproducible drought-induced A:B shift (>=2 genotypes, same direction):
    LFC_A vs LFC_B (mean over genotypes) coloured by which homoeolog is closer to the curvula response (A 228 / B 219).
6d: counts toward A / toward B and closer-to-curvula A / B (binomial p 0.71 reported in followups_report.txt).
"""
import csv
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "analysis" / "figures_draft"
GENO = ["D", "P37", "P55"]


def fnum(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def fig4c():
    fig, axes = plt.subplots(1, 3, figsize=(10, 3.2), sharey=True)
    summary = {}
    for ax, g in zip(axes, GENO):
        de, bg = [], []
        with open(ROOT / f"analysis/genome_publication/rna_annotation_impact/inputs/de_simple__DE_simple_{g}.csv") as fh:
            for r in csv.DictReader(fh):
                l3, p3, l1 = fnum(r["lfc_T3"]), fnum(r["padj_T3"]), fnum(r["lfc_T1"])
                if None in (l3, p3, l1):
                    continue
                lean = math.copysign(1, l3) * l1
                (de if (p3 < 0.05 and abs(l3) >= 1) else bg).append(lean)
        de, bg = np.array(de), np.array(bg)
        fde, fbg = float((de > 0).mean()), float((bg > 0).mean())
        summary[g] = dict(n_T3_DE=int(len(de)), frac_leaning=round(fde, 3), median_lean=round(float(np.median(de)), 3),
                          bg_frac=round(fbg, 3))
        bins = np.linspace(-2, 2, 81)
        ax.hist(bg, bins=bins, density=True, color="#bdc3c7", alpha=0.8, label=f"non-DE background ({fbg:.0%} > 0)")
        ax.hist(de, bins=bins, density=True, histtype="step", color="#c0392b", lw=1.4, label=f"T3-DE genes ({fde:.0%} > 0)")
        ax.axvline(0, color="k", lw=0.6)
        ax.set_title(f"{g}" + ("  (T1 descriptive: harvest-like signature)" if g == "P37" else ""), fontsize=8)
        ax.set_xlabel("T1 log2FC signed by each gene's T3 direction", fontsize=7)
        ax.legend(fontsize=6, frameon=False)
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(labelsize=7)
    axes[0].set_ylabel("density", fontsize=8)
    fig.suptitle("Fig. 4c draft  Genes DE at T3 already lean in the same direction at T1 in D and P55 (weak early signal; T1 is not a null)", fontsize=8)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"fig4c_early_lean.{ext}", dpi=200)
    return summary


def fig6cd():
    rows = list(csv.DictReader(open(ROOT / "analysis/ecurv/subgenome_divergent_conserved_T3.csv")))
    la = np.array([np.mean([float(r[f"lfcA_T3_{g}"]) for g in GENO]) for r in rows])
    lb = np.array([np.mean([float(r[f"lfcB_T3_{g}"]) for g in GENO]) for r in rows])
    closer = np.array([r["closer_to_curvula"] for r in rows])
    shift = np.array([r["HEB_shift"] for r in rows])
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.6), gridspec_kw=dict(width_ratios=[1.2, 1]))
    ax = axes[0]
    for lab, col in (("A", "#5dade2"), ("B", "#f1948a")):
        m = closer == lab
        ax.scatter(la[m], lb[m], s=10, color=col, alpha=0.8, label=f"closer to curvula: {lab} (n={int(m.sum())})")
    lim = max(abs(la).max(), abs(lb).max()) + 0.5
    ax.plot([-lim, lim], [-lim, lim], color="k", lw=0.5, ls="--")
    ax.axhline(0, color="k", lw=0.4)
    ax.axvline(0, color="k", lw=0.4)
    ax.set_xlabel("A copy T3 log2FC (mean of 3 genotypes)", fontsize=7)
    ax.set_ylabel("B copy T3 log2FC (mean of 3 genotypes)", fontsize=7)
    ax.legend(fontsize=6, frameon=False)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(labelsize=7)
    ax.set_title(f"c  {len(rows)} conserved T3 triplets with reproducible A:B shift", fontsize=8, loc="left")
    ax = axes[1]
    cats = [("shift toward A", int((shift == "toward_A").sum())), ("shift toward B", int((shift == "toward_B").sum())),
            ("curvula-like copy = A", int((closer == "A").sum())), ("curvula-like copy = B", int((closer == "B").sum()))]
    ax.barh([c[0] for c in cats], [c[1] for c in cats], color=["#5dade2", "#f1948a", "#5dade2", "#f1948a"])
    for i, c in enumerate(cats):
        ax.text(c[1] + 3, i, str(c[1]), va="center", fontsize=7)
    ax.set_xlabel("triplets", fontsize=8)
    ax.tick_params(labelsize=7)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title("d  Direction counts among divergent triplets", fontsize=8, loc="left")
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"fig6cd_divergent_triplets.{ext}", dpi=200)
    return dict(n=len(rows), toward_A=cats[0][1], toward_B=cats[1][1], closer_A=cats[2][1], closer_B=cats[3][1])


if __name__ == "__main__":
    print(fig4c())
    print(fig6cd())
