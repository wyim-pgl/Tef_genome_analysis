#!/usr/bin/env python3
"""Fig. 7 (v5 redraw, 2026-11-23) - homoeolog expression ratios under drought.

Same data and filtering as figures/fig6_subgenome/fig6_subgenome.py (the old figure); only the drawing changed.
a  A fraction per clean homoeolog pair (pooled 71-library HEB fit, simulated-mapping-bias corrected), histogram;
   well-watered-only refit (35 libraries) as an outline; parity line at 0.5. Pairs lost in the v2 pair table
   (v1 jcvi A:B pairs minus v2 pairs) are removed, as before.
b  Pairs with a drought-shifted A:B ratio per genotype x timepoint, toward A vs toward B (paired bars).
   T0 bars (harvest-artefact check) are hatched and unfilled; tick label T0 with a dagger.
c  Mean T3 log2FC (A copy vs B copy) of the 447 conserved T3 triplets with a reproducible ratio shift,
   coloured by the curvula-like copy (n per copy in the legend). The old count panel d was cut (review
   2026-11-23); its counts go to source_data_c_counts.tsv and the caption.
Statistics that used to be printed inside panels go to outputs/CAPTION_v5.md.
Run: /home/wyim/miniconda3/envs/jcvi/bin/python scripts/fig7_subgenome_v5.py  (from any directory)
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib.patches import Patch

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE.parent))
import style_v5 as S  # noqa: E402

INP, OUT = HERE / "inputs", HERE / "outputs"
GENO = ["D", "P37", "P55"]
GENO_LABEL = {"D": "Dessie", "P37": "P37", "P55": "P55"}
TIMES = ["T0", "T1", "T2", "T3"]
AB = {"A": S.SUB_A, "B": S.SUB_B}


def pair_keys(name):
    df = pd.read_csv(INP / name, sep="\t", header=None, usecols=[0, 1], dtype=str)
    return set(df[0] + "|" + df[1])


def clean_frac(df, col, lost):
    keep = (~df["pair"].isin(lost)) & (df["clean"].astype(str).str.upper() == "TRUE") & df[col].notna()
    return df.loc[keep, col].astype(float).to_numpy()


def panel_a(ax):
    lost = pair_keys("jcvi_AB__AB_homoeolog_pairs.tsv") - pair_keys("AB_homoeolog_pairs.tsv")
    p2 = pd.read_csv(INP / "P2_HEB_bias_corrected.csv.gz")
    h7 = pd.read_csv(INP / "check7_baseline_heb.tsv", sep="\t")
    vpool = next(v for v in h7.variant.unique() if re.fullmatch(r"pooled\d+", v))
    vctl = next(v for v in h7.variant.unique() if re.fullmatch(r"control\d+", v))
    npool, nctl = (int(re.search(r"\d+$", v).group()) for v in (vpool, vctl))
    ctl = pd.read_csv(INP / f"P2_{vctl}.csv.gz")
    pooled = clean_frac(p2, "A_frac_vs_sim", lost)
    control = clean_frac(ctl, "A_frac", lost)
    bins = np.linspace(0, 1, 61)
    # Colour subgenome dominance: B-biased (< 0.5) terracotta, A-biased (>= 0.5) indigo
    sns.histplot(x=pooled[pooled < 0.5], bins=bins, color=S.SUB_B, alpha=0.82, linewidth=0, ax=ax,
                 label=f"Pooled ({npool}), toward B")
    sns.histplot(x=pooled[pooled >= 0.5], bins=bins, color=S.SUB_A, alpha=0.82, linewidth=0, ax=ax,
                 label=f"Pooled ({npool}), toward A")
    sns.histplot(x=control, bins=bins, element="step", fill=False, color=S.INK, linewidth=0.85, ax=ax,
                 label=f"Well-watered ({nctl})")
    top = max(np.histogram(pooled, bins)[0].max(), np.histogram(control, bins)[0].max())
    ax.vlines(0.5, 0, top * 1.08, color=S.INK, lw=0.7, ls=(0, (2, 2)))
    ax.text(0.20, top * 0.88, "B-biased", ha="center", va="top", color=S.INK, fontweight="normal")
    ax.text(0.80, top * 0.88, "A-biased", ha="center", va="top", color=S.INK, fontweight="normal")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, ax.get_ylim()[1] * 1.45)
    ax.set_xlabel("A fraction per homoeolog pair")
    ax.set_ylabel("Homoeolog pairs")
    ax.legend(title="Libraries", loc="upper right", handlelength=1.1, borderaxespad=0, fontsize=S.FS)
    sd = pd.concat([pd.DataFrame({"series": f"pooled{npool}_clean_v2lost_removed", "A_fraction_vs_sim": pooled}),
                    pd.DataFrame({"series": f"control{nctl}_clean_v2lost_removed", "A_fraction_vs_sim": control})])
    sd.to_csv(OUT / "source_data_a.tsv.gz", sep="\t", index=False, compression={"method": "gzip", "compresslevel": 9, "mtime": 0})
    shares = h7[h7.dev_thr == 0.1][["variant", "pairs", "n", "pct_A", "ci_lo", "ci_hi", "binom_p"]]
    shares.to_csv(OUT / "source_data_a_shares_dev010.tsv", sep="\t", index=False)
    in_p2 = sorted(lost & set(p2["pair"]))
    return dict(npool=npool, nctl=nctl, n_pooled=len(pooled), n_control=len(control), n_lost_in_p2=len(in_p2),
                shares=shares)


def panel_b(axes):
    summ = pd.read_csv(INP / "P3_simple_summary.csv")
    e3 = pd.read_csv(INP / "check4a_e3_noharvest.tsv", sep="\t")
    e3 = e3[e3["set"] == "all (E3)"].set_index("genotype")
    summ = summ[summ.term.isin(TIMES) & summ.genotype.isin(GENO)]
    for g in GENO:
        t3 = summ[(summ.genotype == g) & (summ.term == "T3")].iloc[0]
        assert int(t3.n_sig) == int(e3.loc[g, "n_sig"]), g
        assert int(t3.toward_A) + int(t3.toward_B) == int(t3.n_sig), g
    long = summ.melt(id_vars=["genotype", "term"], value_vars=["toward_A", "toward_B"],
                     var_name="direction", value_name="pairs")
    long["direction"] = long.direction.str[-1]
    ymax = long.pairs.max() * 1.08
    for i, (ax, g) in enumerate(zip(axes, GENO)):
        sub = long[long.genotype == g]
        sns.barplot(data=sub, x="term", y="pairs", hue="direction", order=TIMES, hue_order=["A", "B"],
                    palette=AB, saturation=1, errorbar=None, width=0.75, ax=ax, **S.OUTLINE)
        # T0 = harvest-artefact check: hatched, unfilled bars in the copy colour
        for cont, d in zip(ax.containers, ["A", "B"]):
            bar = cont.patches[TIMES.index("T0")]
            bar.set_facecolor("white")
            bar.set_edgecolor(AB[d])
            bar.set_hatch("//////")
            bar.set_linewidth(0.6)
        ax.set_ylim(0, ymax)
        ax.set_xlabel("")
        ax.set_xticks(range(len(TIMES)), ["T0\u2020"] + TIMES[1:])
        ax.set_title(GENO_LABEL[g], loc="center", color=S.INK, fontweight="normal")
        t1 = summ[(summ.genotype == g) & (summ.term == "T1")].iloc[0]
        ax.text(TIMES.index("T1"), max(t1.toward_A, t1.toward_B) + ymax * 0.02, f"{int(t1.n_sig)}",
                ha="center", va="bottom", color=S.INK)
        if i == 0:
            ax.set_ylabel("Pairs with shifted A:B ratio")
            ax.legend([Patch(facecolor=AB[d], **S.OUTLINE) for d in ["A", "B"]], ["A", "B"], title="Toward",
                      loc="upper left", handlelength=0.9, handletextpad=0.4, borderaxespad=0)
        else:
            ax.set_ylabel("")
            ax.tick_params(labelleft=False)
            ax.get_legend().remove()
    axes[1].set_xlabel("Sampling time")
    df = summ[["genotype", "term", "n_sig", "toward_A", "toward_B"]].rename(columns={"term": "timepoint"})
    df = df.merge(e3[["pct_A", "ci_lo", "ci_hi"]].add_prefix("T3_").reset_index(), on="genotype", how="left")
    df.loc[df.timepoint != "T3", ["T3_pct_A", "T3_ci_lo", "T3_ci_hi"]] = np.nan
    df["drawn_as"] = np.where(df.timepoint == "T0", "hatched (harvest-artefact check)", "filled")
    df.to_csv(OUT / "source_data_b.tsv", sep="\t", index=False)
    return e3


def load_triplets():
    rows = pd.read_csv(INP / "subgenome_divergent_conserved_T3.csv")
    rows["mean_lfcA_T3"] = rows[[f"lfcA_T3_{g}" for g in GENO]].mean(axis=1)
    rows["mean_lfcB_T3"] = rows[[f"lfcB_T3_{g}" for g in GENO]].mean(axis=1)
    return rows


def triplet_counts(rows):
    cnt = pd.DataFrame([
        {"measure": "ratio shift toward", "copy": "A", "n": int((rows.HEB_shift == "toward_A").sum())},
        {"measure": "ratio shift toward", "copy": "B", "n": int((rows.HEB_shift == "toward_B").sum())},
        {"measure": "curvula-like copy", "copy": "A", "n": int((rows.closer_to_curvula == "A").sum())},
        {"measure": "curvula-like copy", "copy": "B", "n": int((rows.closer_to_curvula == "B").sum())}])
    for m in cnt.measure.unique():
        assert cnt[cnt.measure == m].n.sum() == len(rows), m
    cnt.to_csv(OUT / "source_data_c_counts.tsv", sep="\t", index=False)
    return cnt


def panel_c(ax, rows, cnt):
    lim = float(np.ceil(max(rows.mean_lfcA_T3.abs().max(), rows.mean_lfcB_T3.abs().max()) + 0.3))
    ax.axhline(0, color=S.GREY, lw=0.5, zorder=0)
    ax.axvline(0, color=S.GREY, lw=0.5, zorder=0)
    ax.plot([-lim, lim], [-lim, lim], color=S.INK, lw=0.6, ls=(0, (3, 2)), zorder=0)
    sns.scatterplot(data=rows, x="mean_lfcA_T3", y="mean_lfcB_T3", hue="closer_to_curvula", hue_order=["A", "B"],
                    palette=AB, s=11, alpha=0.8, linewidth=0, ax=ax)
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_aspect("equal")
    ax.set_xticks([-6, -3, 0, 3, 6])
    ax.set_yticks([-6, -3, 0, 3, 6])
    ax.set_xlabel("A copy T3 log$_2$FC")
    ax.set_ylabel("B copy T3 log$_2$FC")
    ncl = cnt[cnt.measure == "curvula-like copy"].set_index("copy").n
    h, _ = ax.get_legend_handles_labels()
    ax.legend(h, [f"{c} ({ncl[c]})" for c in ["A", "B"]], title="Curvula-like", loc="upper left",
              handlelength=0.8, handletextpad=0.2, borderaxespad=0, markerscale=1.0)
    rows.to_csv(OUT / "source_data_c.tsv", sep="\t", index=False)


def panel_d(ax, e3, cnt):
    """Parity summary across baseline, drought-shift and triplet A-share estimates (with exact 95% CIs)."""
    from scipy.stats import binomtest
    h7 = pd.read_csv(INP / "check7_baseline_heb.tsv", sep="\t")
    h7c = h7[(h7.pairs == "clean") & (h7.dev_thr == 0.1)].set_index("variant")
    vpool = next(v for v in h7c.index if re.fullmatch(r"pooled\d+", v))
    vctl = next(v for v in h7c.index if re.fullmatch(r"control\d+", v))
    rows_d = []
    for var, lab in ((vpool, "Baseline pooled (71)"), (vctl, "Baseline control (35)")):
        r = h7c.loc[var]
        rows_d.append((lab, float(r.pct_A), float(r.ci_lo), float(r.ci_hi),
                       f"{int(r.toward_A):,}/{int(r.n):,}", "baseline"))
    for g in GENO:
        r = e3.loc[g]
        rows_d.append((f"T3 shift, {GENO_LABEL[g]}", float(r.pct_A), float(r.ci_lo), float(r.ci_hi),
                       f"{int(r.toward_A):,}/{int(r.n_sig):,}", "geno_" + g))
    c_map = cnt.set_index(["measure", "copy"]).n
    for meas, lab in (("ratio shift toward", "447 triplets: shift toward A"),
                      ("curvula-like copy", "447 triplets: curvula-like = A")):
        k = int(c_map.loc[(meas, "A")])
        n = int(c_map.loc[(meas, "A")] + c_map.loc[(meas, "B")])
        bt = binomtest(k, n, 0.5)
        ci = bt.proportion_ci(confidence_level=0.95, method="exact")
        rows_d.append((lab, 100 * k / n, 100 * ci.low, 100 * ci.high, f"{k}/{n}", "triplet"))
    df = pd.DataFrame(rows_d, columns=["label", "pct_A", "ci_lo", "ci_hi", "counts", "group"])
    df.to_csv(OUT / "source_data_d_parity.tsv", sep="\t", index=False)

    ax.axvline(50, color=S.INK, lw=0.7, ls=(0, (3, 2)), zorder=0)
    for i, r in df.iterrows():
        if r.group.startswith("geno_"):
            col = S.GENOTYPE[r.group.split("_")[1]]
        elif r.group == "baseline":
            col = S.SUB_A
        else:
            col = S.SUB_B
        ax.plot([r.ci_lo, r.ci_hi], [i, i], color=col, lw=1.3, zorder=2)
        fill = col if r.ci_lo > 50 or r.ci_hi < 50 else "white"
        ax.scatter([r.pct_A], [i], s=26, facecolor=fill, edgecolor=col, lw=1.0, zorder=3)
    ax.set_yticks(range(len(df)))
    ax.set_yticklabels(df.label)
    ax.set_ylim(len(df) - 0.5, -0.6)
    ax.set_xlim(44, 62)
    ax.set_xticks([45, 50, 55, 60])
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel("Share toward A (%, 95% CI)")
    ax.text(47.2, -0.55, "← Toward B", color=S.GREY, ha="center", va="bottom", fontweight="normal", fontsize=S.FS)
    ax.text(55.5, -0.55, "Toward A →", color=S.GREY, ha="center", va="bottom", fontweight="normal", fontsize=S.FS)


def main():
    S.set_theme()
    OUT.mkdir(exist_ok=True)
    H = 132
    fig = S.figure(H)
    f = lambda x, y, w, h: fig.add_axes([x / 180, 1 - (y + h) / H, w / 180, h / H])  # noqa: E731
    ax_a = f(14, 10, 66, 44)
    bw = 23
    axes_b = [f(103 + i * (bw + 2), 10, bw, 44) for i in range(3)]
    ax_c = f(18, 70, 46, 46)
    ax_d = f(112, 70, 44, 46)

    a = panel_a(ax_a)
    e3 = panel_b(axes_b)
    rows = load_triplets()
    cnt = triplet_counts(rows)
    panel_c(ax_c, rows, cnt)
    panel_d(ax_d, e3, cnt)
    fig.text(2 / 180, 1 - 4 / H, "a", fontsize=S.FS + 1, fontweight="bold", ha="left", va="top")
    fig.text(92 / 180, 1 - 4 / H, "b", fontsize=S.FS + 1, fontweight="bold", ha="left", va="top")
    fig.text(2 / 180, 1 - 63 / H, "c", fontsize=S.FS + 1, fontweight="bold", ha="left", va="top")
    fig.text(72 / 180, 1 - 63 / H, "d", fontsize=S.FS + 1, fontweight="bold", ha="left", va="top")
    S.save(fig, OUT, "fig7_subgenome_v5")
    print("a:", {k: v for k, v in a.items() if k != "shares"})
    print("b T3:", e3[["n_sig", "toward_A", "pct_A"]].to_string())
    print("c counts:", cnt.to_string(index=False))


if __name__ == "__main__":
    main()
