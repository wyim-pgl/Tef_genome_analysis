#!/usr/bin/env python3
"""Draft composite Fig. 2 (comparative framework) from existing verified tables.

a  Dabbi <-> PI-494237 hap1 chromosome anchor matrix (analysis/genome_comparison/synteny/chromosome_links.tsv)
b  Strict 1:1 syntenic anchors of each outgroup to subgenome A and B, and outgroup:A:B triplets
   (analysis/outgroups/collected/<sp>/run_summary.txt, *_A_B.triplets.tsv; curvula from analysis/ecurv/triplets.tsv)
c  Ks KDE (analysis/outgroups/ks_pairs_long.tsv, Ks <= 2)
d  Per-chromosome median dKs(B - A) with bootstrap 95% CI (analysis/outgroups/ab_symmetry.tsv)
Draft layout only; final typography is decided with the other figures.
"""
import csv
import re
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import gaussian_kde

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "analysis" / "outgroups"
NAMES = {"ecurv": "E. curvula", "oth": "O. thomaeum", "zjn": "Z. japonica", "sbi": "S. bicolor", "osa": "O. sativa", "AB": "teff A–B"}
ORDER = ["AB", "ecurv", "oth", "zjn", "sbi", "osa"]
COL = {"AB": "#1b4f72", "ecurv": "#117a65", "oth": "#b9770e", "zjn": "#d4ac0d", "sbi": "#a04000", "osa": "#6c3483"}


def chrom_key(c):
    m = re.match(r"(\d+)([AB])", c)
    return (int(m.group(1)), m.group(2)) if m else (99, c)


def panel_a(ax):
    rows = list(csv.DictReader(open(ROOT / "analysis/genome_comparison/synteny/chromosome_links.tsv"), delimiter="\t"))
    q = sorted({r["query_chr"] for r in rows}, key=chrom_key)
    t = sorted({r["target_chr"] for r in rows}, key=chrom_key)
    m = np.zeros((len(q), len(t)))
    for r in rows:
        m[q.index(r["query_chr"]), t.index(r["target_chr"])] = float(r["anchor_pairs"])
    im = ax.imshow(np.log10(m + 1), cmap="Greys", aspect="equal")
    ax.set_xticks(range(len(t)))
    ax.set_xticklabels(t, rotation=90, fontsize=6)
    ax.set_yticks(range(len(q)))
    ax.set_yticklabels(q, fontsize=6)
    ax.set_xlabel("Dabbi chromosome", fontsize=8)
    ax.set_ylabel("PI-494237 hap1 chromosome", fontsize=8)
    cb = plt.colorbar(im, ax=ax, fraction=0.046, pad=0.02)
    cb.set_label("log10(anchor pairs + 1)", fontsize=7)
    cb.ax.tick_params(labelsize=6)
    same = sum(float(r["anchor_pairs"]) for r in rows if r["same_chr"] == "1")
    homoeo = sum(float(r["anchor_pairs"]) for r in rows if r["query_chr"][:-1] == r["target_chr"][:-1])
    tot = sum(float(r["anchor_pairs"]) for r in rows)
    ax.set_title(f"a  Dabbi vs hap1 anchors (many-to-many; {same / tot:.1%} same chromosome, "
                 f"{homoeo / tot:.1%} same or homoeologous)", fontsize=8, loc="left")


def panel_b(ax):
    data = []
    # curvula from the canonical pipeline
    trip = sum(1 for _ in open(ROOT / "analysis/ecurv/triplets.tsv")) - 1
    data.append(("ecurv", 16096, 15946, trip))
    for sp in ["oth", "zjn", "sbi", "osa"]:
        txt = (OUT / "collected" / sp / "run_summary.txt").read_text()
        a = int(re.search(rf"{sp}-A:.*strict1to1=(\d+)", txt).group(1))
        b = int(re.search(rf"{sp}-B:.*strict1to1=(\d+)", txt).group(1))
        tr = int(re.search(rf"{sp}: triplets=(\d+)", txt).group(1))
        data.append((sp, a, b, tr))
    x = np.arange(len(data))
    w = 0.27
    ax.bar(x - w, [d[1] for d in data], w, color="#5dade2", label="1:1 with subgenome A")
    ax.bar(x, [d[2] for d in data], w, color="#f1948a", label="1:1 with subgenome B")
    ax.bar(x + w, [d[3] for d in data], w, color="#7f8c8d", label="outgroup:A:B triplets")
    ax.set_xticks(x)
    ax.set_xticklabels([NAMES[d[0]] for d in data], fontsize=7, style="italic")
    ax.set_ylabel("gene pairs / triplets", fontsize=8)
    ax.tick_params(axis="y", labelsize=7)
    ax.legend(fontsize=6, frameon=False)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title("b  Strict 1:1 synteny of each outgroup to A and B", fontsize=8, loc="left")


def panel_c(ax):
    series = defaultdict(list)
    for r in csv.DictReader(open(OUT / "ks_pairs_long.tsv"), delimiter="\t"):
        v = float(r["dS_yn"])
        if v <= 2:
            base = r["label"].replace("_A", "").replace("_B", "")
            series[base].append(v)
    xs = np.linspace(0, 1.5, 400)
    for key in ORDER:
        v = np.array(series.get(key, []))
        if len(v) < 50:
            continue
        k = gaussian_kde(v, bw_method=0.02 / max(v.std(), 1e-6))
        ax.plot(xs, k(xs), color=COL[key], lw=1.4, label=f"{NAMES[key]} (n={len(v):,})")
    ax.set_xlabel("Ks (yn00; strict 1:1 syntenic anchors; A and B pooled)", fontsize=8)
    ax.set_ylabel("density", fontsize=8)
    ax.tick_params(labelsize=7)
    leg = ax.legend(fontsize=6, frameon=False)
    for t_, key in zip(leg.get_texts(), [k for k in ORDER if len(series.get(k, [])) >= 50]):
        if key != "AB":
            t_.set_style("italic")
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title("c  Synonymous divergence of teff A/B from each other and from outgroups", fontsize=8, loc="left")


def panel_d(ax):
    rows = list(csv.DictReader(open(OUT / "ab_symmetry.tsv"), delimiter="\t"))
    chroms = sorted({r["A_chromosome"] for r in rows if r["A_chromosome"] != "ALL"}, key=lambda c: int(re.search(r"H(\d+)A", c).group(1)))
    sps = ["oth", "zjn", "sbi", "osa"]
    off = np.linspace(-0.3, 0.3, len(sps))
    for j, sp in enumerate(sps):
        for i, c in enumerate(chroms):
            r = next((r for r in rows if r["outgroup"] == sp and r["A_chromosome"] == c), None)
            if r is None or int(r["n"]) < 30:
                continue
            med, lo, hi = float(r["median_dKs_B_minus_A"]), float(r["ci95_low"]), float(r["ci95_high"])
            ax.errorbar(i + off[j], med, yerr=[[med - lo], [hi - med]], fmt="o", ms=3, color=COL[sp], lw=0.8, capsize=0,
                        label=NAMES[sp] if i == 0 else None)
    ax.axhline(0, color="k", lw=0.6)
    ax.set_xticks(range(len(chroms)))
    ax.set_xticklabels([c.replace("Teff1H", "chr ").replace("A", "") for c in chroms], fontsize=7)
    ax.set_ylabel("median Ks(outgroup–B) − Ks(outgroup–A)\n[bootstrap 95% CI]", fontsize=7)
    ax.tick_params(axis="y", labelsize=7)
    ax.set_ylim(-0.012, 0.012)
    leg = ax.legend(fontsize=6, frameon=False, ncol=4)
    for t_ in leg.get_texts():
        t_.set_style("italic")
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title("d  Neither subgenome is closer to any outgroup (per-triplet ΔKs by chromosome; chr 6 lacks O. thomaeum)",
                 fontsize=8, loc="left")


def main():
    fig = plt.figure(figsize=(11, 8.5))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.15, 1], wspace=0.28, hspace=0.42)
    panel_a(fig.add_subplot(gs[0, 0]))
    panel_b(fig.add_subplot(gs[0, 1]))
    panel_c(fig.add_subplot(gs[1, 0]))
    panel_d(fig.add_subplot(gs[1, 1]))
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"fig2_composite.{ext}", dpi=200, bbox_inches="tight")
    print("wrote", OUT / "fig2_composite.png")


if __name__ == "__main__":
    main()
