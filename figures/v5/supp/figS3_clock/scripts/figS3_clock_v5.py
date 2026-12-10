#!/usr/bin/env python3
"""Fig. S3 (v5.2, 2026-11-23): clock-gene detail, moved from Fig. 4.

Same data as figures/fig3_design_clock/fig3_design_clock.py panel b; all values read from ../inputs/.
  a  clock-panel drought - control log2FC (mean of A/B homoeologs), phase ordered, one block per genotype
  b  Spearman rho (phase rank vs log2FC) per sampling time (tef: 19 genes; E. curvula: 7 ortholog genes)
Run: /home/wyim/miniconda3/envs/jcvi/bin/python scripts/figS3_clock_v5.py
"""
import sys
from pathlib import Path

import pandas as pd
import seaborn as sns

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT.parents[1]))
import style_v5 as S  # noqa: E402

INP, OUT = ROOT / "inputs", ROOT / "outputs"
TIMES = ["T0", "T1", "T2", "T3"]
GENO = ["D", "P37", "P55"]
LINE_COL = {**S.GENOTYPE, "curvula": S.CURVULA}
LINE_NAME = {"D": "Dessie", "P37": "P37", "P55": "P55", "curvula": "E. curvula"}
VMAX = 7

S.set_theme()


def write_src(df: pd.DataFrame, panel: str) -> None:
    df.to_csv(OUT / f"source_data_{panel}.tsv", sep="\t", index=False)


def panel_a(axes, cax):
    d = pd.read_csv(INP / "clock_panel_lfc.csv")
    names = list(dict.fromkeys(d.sort_values("phase_rank", kind="stable")["name"]))
    m = d.dropna(subset=["lfc"]).groupby(["genotype", "time", "name"])["lfc"].mean().rename("mean_lfc").reset_index()
    out = []
    for ax, g in zip(axes, GENO):
        piv = (m[m.genotype == g].pivot(index="time", columns="name", values="mean_lfc")
               .reindex(index=TIMES, columns=names))
        sns.heatmap(piv, cmap=S.CMAP_DIV, center=0, vmin=-VMAX, vmax=VMAX, ax=ax, cbar=ax is axes[0],
                    cbar_ax=cax if ax is axes[0] else None, linewidths=0.4,
                    linecolor="white", cbar_kws={"label": "Drought − control log2FC"})
        for sp in ax.spines.values():
            sp.set_visible(True)
            sp.set_color(S.INK)
            sp.set_linewidth(0.8)
        ax.set_ylabel(LINE_NAME[g], rotation=0, ha="right", va="center", labelpad=8)
        ax.set_yticklabels(TIMES, rotation=0)
        ax.set_xlabel("")
        if ax is axes[-1]:
            ax.set_xticklabels(names, rotation=40, ha="right", rotation_mode="anchor")
        else:
            ax.set_xticks([])
        ax.tick_params(length=0)
        out += [{"genotype": g, "time": t, "gene": n, "phase_order": j + 1, "mean_lfc": piv.loc[t, n]}
                for t in TIMES for j, n in enumerate(names)]
    cax.tick_params(length=2)
    cax.set_yticks([-6, -3, 0, 3, 6])
    for sp in cax.spines.values():
        sp.set_visible(True)
        sp.set_color(S.INK)
        sp.set_linewidth(0.4)
    src = pd.DataFrame(out)
    write_src(src, "a")
    return src


def panel_b(ax):
    r = pd.read_csv(INP / "check3_clock_phase_rho.tsv", sep="\t")
    order = ["D", "P37", "P55", "curvula"]
    off = dict(zip(order, (-0.15, -0.05, 0.05, 0.15)))
    r["x"] = r.time.map(TIMES.index) + r.line.map(off)
    ax.axhline(0, color=S.LIGHT, lw=0.6, zorder=0)
    sns.lineplot(data=r, x="x", y="rho", hue="line", hue_order=order, palette=LINE_COL, marker="o",
                 markersize=5, markeredgecolor=S.INK, markeredgewidth=0.4, lw=1.0, legend=False, ax=ax)
    ax.set_xticks(range(4))
    ax.set_xticklabels(TIMES)
    ax.set_xlim(-0.4, 3.4)
    ax.set_ylim(-1, 1)
    ax.set_yticks([-1, -0.5, 0, 0.5, 1])
    ax.set_xlabel("Sampling time")
    ax.set_ylabel("Spearman ρ (phase rank vs log2FC)")
    from matplotlib.lines import Line2D
    h = [Line2D([], [], color=LINE_COL[l], marker="o", mec=S.INK, mew=0.4, ms=5, lw=1.0) for l in order]
    lg = ax.legend(h, [LINE_NAME[l] for l in order], loc="lower left", bbox_to_anchor=(0, 1.0), ncol=2,
                   handlelength=1.4, borderaxespad=0.1, labelspacing=0.25, columnspacing=0.8, handletextpad=0.3)
    lg.get_texts()[3].set_style("italic")
    write_src(r.drop(columns="x").rename(columns={"n": "n_genes"}), "b")
    return r


def main():
    H = 80
    fig = S.figure(H)

    def y(mm):
        return 1 - mm / H
    ga = fig.add_gridspec(3, 1, hspace=0.1, left=0.1, right=0.58, top=y(5), bottom=y(58))
    axes_a = [fig.add_subplot(ga[i, 0]) for i in range(3)]
    cax = fig.add_subplot(fig.add_gridspec(1, 1, left=0.595, right=0.61, top=y(5), bottom=y(58))[0, 0])
    panel_a(axes_a, cax)
    ax_b = fig.add_subplot(fig.add_gridspec(1, 1, left=0.765, right=0.99, top=y(17), bottom=y(64))[0, 0])
    panel_b(ax_b)
    S.letter(axes_a[0], "a", dx=-0.16, dy=1.05)
    S.letter(ax_b, "b", dx=-0.45, dy=1.25)
    S.save(fig, OUT, "figS3_clock_v5")


if __name__ == "__main__":
    main()
