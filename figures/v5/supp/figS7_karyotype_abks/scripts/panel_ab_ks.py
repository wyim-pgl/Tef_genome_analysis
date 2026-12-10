#!/usr/bin/env python3
"""Fig. S8b (v5.1): A-B homoeolog Ks along the hap1 chromosomes (seaborn).

Input: inputs/AB.ks (analysis/synteny_v2/outgroups_collected/AB; jcvi ks calc, Yang-Nielsen yn_ks, 21,597 pairs) joined to
the curated hap1 subgenome A BED. Pairs whose B gene is on the homoeologous chromosome (same number) are ordered by
the A gene position; consecutive non-overlapping windows of 50 pairs per chromosome (a last window with fewer
than 50 pairs is kept and flagged); median yn_ks per window, plotted at the median A-gene midpoint (Mb).
Valid Ks only (0 < yn_ks < 99, the project convention). Dashed line: median valid yn_ks of all pairs, asserted equal
to run_summary.txt (0.1277). Pairs on non-homoeologous chromosome pairs are counted, not plotted.
Low-Ks windows are candidates only; this figure does not test homoeologous exchange.

Drawn by scripts/figS7_karyotype_abks.py (draw()).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parents[1]
INP, OUT = HERE / "inputs", HERE / "outputs"
sys.path.insert(0, str(HERE.parents[1]))
import matplotlib.pyplot as plt  # noqa: E402
import seaborn as sns  # noqa: E402
import style_v5 as S  # noqa: E402

WIN = 50


def chrom(seqid):
    return int(seqid.replace("Teff1H", "")[:-1])


def draw(fig, left, right, bottom, top):
    """Compute windowed A-B Ks and draw the 5 x 2 chromosome-pair grid inside the given figure fractions."""
    ks_all = pd.read_csv(INP / "AB.ks.gz")
    # project convention (scripts/outgroups/ks_summary.py, run_summary median): valid Ks = 0 < yn_ks < 99
    # (0 = no synonymous change estimable, 99 = jcvi failure sentinel)
    ks = ks_all[(ks_all.yn_ks > 0) & (ks_all.yn_ks < 99)].copy()
    ks[["A", "B"]] = ks.name.str.split(";", expand=True)
    cols = ["seqid", "start", "end", "gene", "score", "strand"]
    bA = pd.read_csv(INP / "hap1_curated.subgA.bed.gz", sep="\t", names=cols)
    bB = pd.read_csv(INP / "hap1_curated.subgB.bed.gz", sep="\t", names=cols)
    d = ks.merge(bA.rename(columns={"seqid": "chrA", "gene": "A"})[["A", "chrA", "start", "end"]], on="A", how="left")
    d = d.merge(bB.rename(columns={"seqid": "chrB", "gene": "B"})[["B", "chrB"]], on="B", how="left")
    n_total = len(d)
    n_missing = int(d.chrA.isna().sum() + d.chrB.isna().sum())
    d = d.dropna(subset=["chrA", "chrB"])
    d["cA"], d["cB"] = d.chrA.map(chrom), d.chrB.map(chrom)
    homo = d[d.cA == d.cB].copy()
    homo["mid_mb"] = (homo.start + homo.end) / 2 / 1e6
    homo = homo.sort_values(["cA", "start"])
    homo["win"] = homo.groupby("cA").cumcount() // WIN
    w = (homo.groupby(["cA", "win"])
         .agg(n_pairs=("yn_ks", "size"), median_yn_ks=("yn_ks", "median"), mid_mb=("mid_mb", "median"),
              start_mb=("mid_mb", "min"), end_mb=("mid_mb", "max"))
         .reset_index())
    w["full_window"] = w.n_pairs == WIN
    w.rename(columns={"cA": "chromosome_pair"}).to_csv(OUT / "source_data_ab_ks_windows.tsv", sep="\t", index=False)
    v = np.sort(ks.yn_ks.to_numpy())
    gmed = float(v[(len(v) + 1) // 2 - 1])     # run_summary.txt convention (lower-middle element)
    assert f"{gmed:.4f}" == "0.1277", gmed       # AB run_summary.txt: ks_median_yn=0.1277
    pd.DataFrame([dict(rows_in_AB_ks=len(ks_all), rows_ks_zero=int((ks_all.yn_ks <= 0).sum()),
                       rows_ks_99_failed=int((ks_all.yn_ks >= 99).sum()), pairs_valid_ks=n_total, pairs_gene_not_in_curated_bed=n_missing,
                       pairs_homoeologous_chromosomes=len(homo),
                       pairs_other_chromosome=int((d.cA != d.cB).sum()), windows=len(w),
                       windows_full=int(w.full_window.sum()), window_pairs=WIN,
                       median_yn_ks_all_pairs=round(gmed, 4))]).to_csv(
        OUT / "source_data_ab_ks_windows_summary.tsv", sep="\t", index=False)

    gs = fig.add_gridspec(5, 2, left=left, right=right, bottom=bottom, top=top, hspace=0.55, wspace=0.12)
    g = [fig.add_subplot(gs[r, c]) for r in range(5) for c in range(2)]
    ymax = 0.4
    for i, ax in enumerate(g):
        c = i + 1
        sub = w[w.cA == c].sort_values("mid_mb")
        xs = sub.mid_mb.to_numpy()
        ys = sub.median_yn_ks.to_numpy()
        # Split polyline at exact threshold crossings so below-median troughs render in S.DOWN
        for j in range(len(xs) - 1):
            x0, x1, y0, y1 = xs[j], xs[j + 1], ys[j], ys[j + 1]
            if (y0 < gmed) == (y1 < gmed):
                ax.plot([x0, x1], [y0, y1], color=S.DOWN if y0 < gmed else S.INK, lw=0.9, zorder=2)
            else:
                xc = x0 + (gmed - y0) * (x1 - x0) / (y1 - y0)
                ax.plot([x0, xc], [y0, gmed], color=S.DOWN if y0 < gmed else S.INK, lw=0.9, zorder=2)
                ax.plot([xc, x1], [gmed, y1], color=S.DOWN if y1 < gmed else S.INK, lw=0.9, zorder=2)
        ax.fill_between(xs, ys, gmed, where=ys < gmed, interpolate=True, color=S.DOWN, alpha=0.14, lw=0, zorder=1)
        full = sub[sub.full_window]
        below = full[full.median_yn_ks < gmed]
        above = full[full.median_yn_ks >= gmed]
        ax.plot(above.mid_mb, above.median_yn_ks, ls="", marker="o", ms=2.3, color=S.INK, mec="none", zorder=3)
        ax.plot(below.mid_mb, below.median_yn_ks, ls="", marker="o", ms=2.3, color=S.DOWN, mec="none", zorder=3)
        part = sub[~sub.full_window]   # last window of a chromosome with < WIN pairs: open marker
        for _, pr in part.iterrows():
            pcol = S.DOWN if pr.median_yn_ks < gmed else S.INK
            ax.plot(pr.mid_mb, pr.median_yn_ks, ls="", marker="o", ms=3, mfc="white", mec=pcol, mew=0.6, zorder=4)
        ax.axhline(gmed, color=S.GREY, lw=0.6, ls="--", zorder=0)
        over = sub[sub.median_yn_ks > ymax]
        for _, r in over.iterrows():   # windows above the axis limit: marker at the top edge
            ax.plot(r.mid_mb, ymax, marker="^", ms=3, color=S.INK, clip_on=False)
        ax.set_ylim(0, ymax)
        ax.set_xlim(0, None)
        ax.set_yticks([0, 0.1, 0.2, 0.3, 0.4])
        ax.set_yticklabels(["0", "0.10", "0.20", "0.30", "0.40"])
        ax.set_xlabel("")
        ax.set_ylabel("")
        ax.text(0.01, 0.97, f"{c}A–{c}B", transform=ax.transAxes, ha="left", va="top")
    for ax in g[-2:]:
        ax.set_xlabel("position on hap1 A chromosome (Mb)")
    for i, ax in enumerate(g):
        if i % 2:
            ax.set_yticklabels([])
    fig.text(0.012, (bottom + top) / 2, f"median A–B Ks ({WIN}-pair windows)", rotation=90, ha="left",
             va="center", fontsize=S.FS)
    print(len(w), "windows;", int((w.median_yn_ks > ymax).sum()), "above", ymax)
    return g

