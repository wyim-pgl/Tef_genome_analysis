#!/usr/bin/env python3
"""Fig. 5 (v5 redraw, 2026-11-23): DE counts and P55 response amplitude.

Same data as figures/fig4_de/fig4_de.py (v4.0-P55); only the drawing changed. Review round (2026-11-23): old panel b
(T1 lean) moved to figures/v5/supp/figS9_t1_lean; old panel e (rho vs E. curvula) moved to Fig. 6.
a  drought - control genes passing padj < 0.05 and |log2FC| >= 1 at T1-T3, up (above 0) / down (below 0), per genotype
b  T3 response amplitude: per drought library (left) and pairwise amplitude ratios (right)   [old c]
c  P55-specific responders, P55 - mean(D, P37) at T3, by class and direction                   [old d]

Run from anywhere:  /home/wyim/miniconda3/envs/jcvi/bin/python figures/v5/fig5_de/scripts/fig5_de_v5.py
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
sys.path.insert(0, str(HERE.parent))
import style_v5 as S  # noqa: E402

INP, OUT = HERE / "inputs", HERE / "outputs"
GENO, TIMES = ["D", "P37", "P55"], ["T1", "T2", "T3"]
GENO_LABEL = {"D": "Dessie", "P37": "P37", "P55": "P55"}
LFC = r"log$_2$FC"


def src(df, panel):
    OUT.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT / f"source_data_{panel}.tsv", sep="\t", index=False)


def load_de(g):
    return pd.read_csv(INP / f"DE_simple_{g}.csv.gz")


# ---------------------------------------------------------------- a
def panel_a(axes, de):
    summ = pd.read_csv(INP / "DE_simple_summary.csv")
    rows = []
    for g in GENO:
        d = de[g]
        for t in TIMES:
            tested = d[f"padj_{t}"].notna()
            hit = tested & (d[f"padj_{t}"] < 0.05) & (d[f"lfc_{t}"].abs() >= 1)
            up = int((hit & (d[f"lfc_{t}"] > 0)).sum())
            down = int((hit & (d[f"lfc_{t}"] < 0)).sum())
            s = summ[(summ.genotype == g) & (summ.term == t)].iloc[0]
            assert (up, down) == (int(s.up), int(s.down)), (g, t)
            rows.append(dict(genotype=g, timepoint=t, tested=int(tested.sum()), up=up, down=down, de=up + down))
    cnt = pd.DataFrame(rows)
    src(cnt, "a")
    long = pd.concat([cnt.assign(direction="Up", n=cnt.up), cnt.assign(direction="Down", n=-cnt.down)])
    top = cnt.up.max()
    for ax, g in zip(axes, GENO):
        sub = long[long.genotype == g]
        sns.barplot(data=sub, x="timepoint", y="n", hue="direction", hue_order=["Up", "Down"],
                    palette={"Up": S.UP, "Down": S.DOWN}, order=TIMES, dodge=False, width=0.62,
                    saturation=1, ax=ax, **S.OUTLINE)
        ax.legend_.remove()
        ax.axhline(0, color=S.INK, lw=0.6)
        ax.set_title(GENO_LABEL[g], color=S.INK, fontweight="normal", loc="center")
        ax.set_xlabel("")
        ax.set_ylabel("")
        if g == "P37":
            ax.set_xticklabels(["T1†", "T2", "T3"])
    ymax, ymin = top * 1.22, -cnt.down.max() * 1.1
    ticks = np.arange(-10000, 12001, 5000)
    for ax in axes:
        ax.set_ylim(ymin, ymax)
        ax.set_yticks(ticks)
        ax.set_yticklabels([f"{abs(v) // 1000:d}k" if v else "0" for v in ticks])
        ax.set_xlim(-0.6, 2.6)
    for ax in axes[1:]:
        ax.tick_params(labelleft=False)
    axes[0].set_ylabel("DE genes (down | up)")
    axes[-1].legend(handles=[Patch(facecolor=S.UP, label="Up in drought", **S.OUTLINE),
                             Patch(facecolor=S.DOWN, label="Down in drought", **S.OUTLINE)],
                    loc="lower left", handlelength=1.0, borderaxespad=0.2)
    return cnt


# ---------------------------------------------------------------- b
REP_OFFSET = {"Rep1": -0.15, "Rep2": 0.0, "Rep3": 0.15}   # deterministic, so overlapping values stay visible


def panel_b_lib(ax):
    lib = pd.read_csv(INP / "p55_rev1_library_amplitudes.tsv", sep="\t")
    lib["flagged_weak"] = lib.flagged_weak.astype(str) == "True"
    src(lib[["genotype", "library", "amplitude_independent", "amplitude_log2cpm1_Dselected", "flagged_weak"]],
        "b_libraries")
    lib["x"] = [GENO.index(g) + REP_OFFSET[l.rsplit("_", 1)[1]] for g, l in zip(lib.genotype, lib.library)]
    strong, weak = lib[~lib.flagged_weak], lib[lib.flagged_weak]
    sns.scatterplot(data=strong, x="x", y="amplitude_independent", hue="genotype", palette=S.GENOTYPE, s=24,
                    edgecolor=S.INK, linewidth=0.4, legend=False, ax=ax, zorder=3)
    # open circles for the weak libraries (no fill colour; outline only)
    ax.scatter(weak.x, weak.amplitude_independent, s=20, facecolors="none", edgecolors=S.GREY, linewidths=0.9,
               zorder=3)
    ax.set_xticks(range(len(GENO)))
    ax.set_xticklabels([GENO_LABEL[g] for g in GENO])
    ax.set_xlim(-0.5, len(GENO) - 0.5)
    ax.set_ylim(0, 3.5)
    ax.set_xlabel("")
    ax.set_ylabel("T3 amplitude per library")
    ax.legend(handles=[Line2D([], [], marker="o", ls="", mfc="none", mec=S.GREY, ms=4.5, label="Low-response")],
              loc="upper center", handletextpad=0.2, borderaxespad=0.0, bbox_to_anchor=(0.5, -0.13))


PAIRS = [("P55/D", "P37"), ("P55/P37", "D"), ("D/P37", "P55")]
PAIR_LABEL = {"P55/D": "P55/Dessie", "P55/P37": "P55/P37", "D/P37": "Dessie/P37"}
DIRS = [("all", S.INK, "o", -0.24), ("induced", S.UP, "^", 0.0), ("repressed", S.DOWN, "v", 0.24)]


def panel_b_ratio(ax):
    r = pd.read_csv(INP / "p55_rev1_amplitude_ratios.tsv", sep="\t")
    base = r[r.source == "baseline"].set_index(["pair", "direction"])
    loo = r[r.source.str.startswith("loo_")]
    out = []
    for k, (pair, sel) in enumerate(PAIRS):
        for dr, col, mk, off in DIRS:
            b = base.loc[(pair, dr)]
            assert b.selected_on == sel
            lv = loo[(loo.pair == pair) & (loo.direction == dr)]
            out.append(dict(pair=pair, selected_on=sel, direction=dr, n_genes=int(b.n), ratio=float(b.ratio),
                            ci95_lo=float(b.ci_lo), ci95_hi=float(b.ci_hi), loo_min=float(lv.ratio.min()),
                            loo_max=float(lv.ratio.max()), n_loo=len(lv), y=k + off, color=col, marker=mk))
    df = pd.DataFrame(out)
    src(df.drop(columns=["y", "color", "marker"]), "b_ratios")
    ax.vlines(1, -0.5, len(PAIRS) - 0.5, color=S.GREY, lw=0.6, ls="--", zorder=0)
    ax.hlines(df.y, df.loo_min, df.loo_max, colors=df.color, lw=0.7, alpha=0.5)
    ax.hlines(df.y, df.ci95_lo, df.ci95_hi, colors=df.color, lw=2.2)
    for dr, col, mk, _ in DIRS:
        sub = df[df.direction == dr]
        sns.scatterplot(data=sub, x="ratio", y="y", color=col, marker=mk, s=22, edgecolor=S.INK, linewidth=0.4, ax=ax, zorder=3)
    ax.set_xscale("log", base=2)
    ax.set_xlim(0.35, 2.6)
    ax.set_xticks([0.5, 1, 2])
    ax.set_xticklabels(["0.5", "1", "2"])
    ax.minorticks_off()
    ax.set_yticks(range(len(PAIRS)))
    ax.set_yticklabels([PAIR_LABEL[p] for p, _ in PAIRS])
    ax.set_ylim(len(PAIRS) - 0.5, -1.9)
    ax.set_ylabel("")
    ax.set_xlabel("T3 amplitude ratio")
    ax.legend(handles=[Line2D([], [], marker=m, ls="", color=c, mec=S.INK, mew=0.4, ms=4.5, label=d.capitalize()) for d, c, m, _ in DIRS],
              loc="upper left", handletextpad=0.1, borderaxespad=0.0, labelspacing=0.2,
              bbox_to_anchor=(0.0, 1.03))


# ---------------------------------------------------------------- c
CLASSES = ["attenuated", "amplified", "opposite"]


def panel_c(ax):
    s = pd.read_csv(INP / "p55_specific_summary.tsv", sep="\t")
    s = s[s.set == "T3_c"].copy()
    s["Direction"] = s.direction.map({"up": "Induced", "down": "Repressed"})
    s["Class"] = s.cls.str.capitalize()
    cc = pd.read_csv(INP / "p55_contrast_counts.tsv", sep="\t")
    cc = cc[(cc.contrast == "c") & (cc.time == "T3")]
    assert int(cc[cc.variant == "baseline"].n_padj.iloc[0]) == int(s.n.sum())
    src(s[["cls", "direction", "n", "harvest", "sig_a_and_b"]].rename(
        columns={"cls": "class", "harvest": "harvest_sensitive", "sig_a_and_b": "sig_in_a_and_b"}), "c")
    sns.barplot(data=s, y="Class", x="n", hue="Direction", order=[c.capitalize() for c in CLASSES],
                hue_order=["Induced", "Repressed"], palette={"Induced": S.UP, "Repressed": S.DOWN},
                saturation=1, width=0.7, ax=ax, **S.OUTLINE)
    ax.set_ylabel("")
    ax.set_xlabel("P55 − mean(Dessie, P37) responders, T3")
    ax.set_xlim(0, 700)
    ax.legend(loc="lower right", handlelength=1.0, borderaxespad=0.0, title=None)


def main():
    S.set_theme()
    plt.rcParams.update({"mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic"})
    de = {g: load_de(g) for g in GENO}
    fig = S.figure(140)
    L, R = 0.075, 0.99
    ga = fig.add_gridspec(1, 3, left=L, right=R, top=0.94, bottom=0.6, wspace=0.08)
    axa = [fig.add_subplot(ga[0, i]) for i in range(3)]
    gb = fig.add_gridspec(1, 3, left=L, right=0.97, top=0.47, bottom=0.1, wspace=0.58,
                          width_ratios=[0.72, 0.96, 1.12])
    axb0, axb1, axc = (fig.add_subplot(gb[0, i]) for i in range(3))
    panel_a(axa, de)
    panel_b_lib(axb0)
    panel_b_ratio(axb1)
    panel_c(axc)
    S.letter(axa[0], "a", dx=-0.2, dy=1.06)
    S.letter(axb0, "b", dx=-0.4, dy=1.06)
    S.letter(axc, "c", dx=-0.42, dy=1.06)
    S.save(fig, OUT, "fig5_de_v5")
    print("wrote", OUT / "fig5_de_v5.png")


if __name__ == "__main__":
    main()
