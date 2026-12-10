#!/usr/bin/env python3
"""Fig. S10 (v5, 2026-11-23): T1 lean of T3-DE genes toward their T3 direction, per genotype.

Moved out of Fig. 5 (it was panel b of figures/fig4_de and of figures/v5/fig5_de) at review. Same data:
T1 log2FC x sign(T3 log2FC) for T3-DE genes (padj < 0.05 and |log2FC| >= 1) against background genes
(finite T1 and T3 log2FC, non-missing T3 padj, not passing the T3 filter), curated gene set (de_simple_v2).

Run:  /home/wyim/miniconda3/envs/jcvi/bin/python figures/v5/supp/figS9_t1_lean/scripts/figS9_t1_lean.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import seaborn as sns

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE.parents[1]))
import style_v5 as S  # noqa: E402

INP, OUT = HERE / "inputs", HERE / "outputs"
GENO = ["D", "P37", "P55"]
GENO_LABEL = {"D": "Dessie", "P37": "P37", "P55": "P55"}
LFC = r"log$_2$FC"


def main():
    S.set_theme()
    plt.rcParams.update({"mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic"})
    frames, summ = [], []
    for g in GENO:
        d = pd.read_csv(INP / f"DE_simple_{g}.csv.gz")
        ok = d[["lfc_T3", "padj_T3", "lfc_T1"]].notna().all(axis=1) & np.isfinite(d.lfc_T3) & np.isfinite(d.lfc_T1)
        d = d[ok]
        lean = np.sign(d.lfc_T3) * d.lfc_T1
        is_de = (d.padj_T3 < 0.05) & (d.lfc_T3.abs() >= 1)
        frames.append(pd.DataFrame({"genotype": g, "set": np.where(is_de, "T3-DE", "background"),
                                    "T1_lfc_x_sign_T3": lean.values}))
        summ.append(dict(genotype=g, n_T3_DE=int(is_de.sum()), n_background=int((~is_de).sum()),
                         frac_T3_DE_leaning=float((lean[is_de] > 0).mean()),
                         frac_background_positive=float((lean[~is_de] > 0).mean())))
    df = pd.concat(frames)
    OUT.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT / "source_data_a.tsv.gz", sep="\t", index=False, compression={"method": "gzip", "compresslevel": 9, "mtime": 0})
    pd.DataFrame(summ).to_csv(OUT / "source_data_a_summary.tsv", sep="\t", index=False)

    fig = S.figure(62)
    gs = fig.add_gridspec(1, 3, left=0.075, right=0.99, top=0.88, bottom=0.2, wspace=0.08)
    axes = [fig.add_subplot(gs[0, i]) for i in range(3)]
    for ax, g in zip(axes, GENO):
        sub = df[df.genotype == g]
        sns.kdeplot(data=sub[sub.set == "background"], x="T1_lfc_x_sign_T3", fill=True, color=S.LIGHT, alpha=1,
                    linewidth=0, clip=(-2, 2), bw_adjust=0.6, gridsize=400, ax=ax)
        sns.kdeplot(data=sub[sub.set == "T3-DE"], x="T1_lfc_x_sign_T3", fill=False, color=S.GENOTYPE[g],
                    linewidth=1.2, clip=(-2, 2), bw_adjust=0.6, gridsize=400, ax=ax)
        ax.axvline(0, color=S.INK, lw=0.5)
        ax.set_xlim(-2, 2)
        ax.set_xticks([-2, -1, 0, 1, 2])
        ax.set_xlabel("")
        ax.set_ylabel("")
        ax.set_title(GENO_LABEL[g] + ("†" if g == "P37" else ""), color=S.INK, fontweight="normal", loc="center")
    ymax = max(a.get_ylim()[1] for a in axes)
    for a in axes:
        a.set_ylim(0, ymax * 1.05)
    for a in axes[1:]:
        a.tick_params(labelleft=False)
    axes[0].set_ylabel("Density")
    axes[1].set_xlabel(f"T1 {LFC} × sign(T3 {LFC})")
    axes[-1].legend(handles=[Line2D([], [], color=S.GREY, lw=1.2, label="T3-DE genes"),
                             Patch(facecolor=S.LIGHT, label="Background", **S.OUTLINE)],
                    loc="upper right", handlelength=1.2, borderaxespad=0.1)
    S.save(fig, OUT, "figS9_t1_lean")
    print("wrote", OUT / "figS9_t1_lean.png")


if __name__ == "__main__":
    main()
