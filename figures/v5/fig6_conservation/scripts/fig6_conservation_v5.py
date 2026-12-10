#!/usr/bin/env python3
"""Fig. 6 (v5 redraw, 2026-11-23): drought responses conserved between tef and E. curvula (archived triplets).

a  T3 log2FC, curvula gene (x) vs tef A and B homoeologs pooled (y), per genotype; hexbin, log count.
b  Conserved responders (curvula significant, same direction in >= 2 of 3 tef genotypes), up/down diverging bars.
c  Focal term enrichment in the conserved-up / conserved-down sets: dot plot (term x set), size = k, colour = -log10 padj
   (Reds for up-set terms, Blues for down-set terms); open dots padj >= 0.05.
d  T3 leave-one-library-out robustness (24 single-library omissions): point = all libraries, line = range over
   omissions, open diamond = without curvula E_3_Rep3.

Same data and computations as figures/fig5_conservation/fig5_conservation.py; every value comes from ../inputs/.
Rerun: /home/wyim/miniconda3/envs/jcvi/bin/python scripts/fig6_conservation_v5.py   (from the figure folder)
"""
import csv
import gzip
import math
import re
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT.parent))
import style_v5 as S  # noqa: E402

import matplotlib as mpl  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import seaborn as sns  # noqa: E402

INP, OUT = ROOT / "inputs", ROOT / "outputs"
GENO = ["D", "P37", "P55"]
GENO_LABEL = {"D": "Dessie", "P37": "P37", "P55": "P55"}
TERMS = [("up", "IPR001932", "PP2C-type phosphatase"),
         ("up", "IPR003657", "WRKY"),
         ("up", "IPR000232", "HSF"),
         ("up", "IPR017930", "Myb"),
         ("up", "IPR006016", "UspA"),
         ("up", "IPR003441", "NAC"),
         ("down", "GO:0015979", "Photosynthesis"),
         ("down", "GO:0009523", "Photosystem II")]
DP55 = "D and P55 both (P37 T2 excluded)"
# (table key, set, x label)
COLS = [("T2dp", "all", "All"), ("T2dp", "noHarvestFlag", "No\nflag"),
        ("T2", "all", "All"), ("T2", "noHarvestFlag", "No\nflag"),
        ("T3", "all", "All"), ("T3", "noHarvestFlag", "No\nflag")]
GROUPS = [(0.5, "T2 Dessie+P55"), (2.5, "T2 +P37"), (4.5, "T3")]
LOO_TERMS = [("IPR003657", "IPR003657_up_all", "WRKY"), ("IPR000232", "IPR000232_up_all", "HSF"),
             ("GO:0015979", "GO:0015979_down_all", "Photosynthesis")]


def tsv(name):
    with open(INP / name) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def fnum(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def read_de(name):
    with gzip.open(INP / name, "rt") as fh:             # DE tables are stored gzip -9
        return {r["gene"]: (fnum(r["lfc_T3"]), fnum(r["padj_T3"])) for r in csv.DictReader(fh)}


GZ_PANELS = {"a"}                                          # source data > 1 MB is written gzip -9 (.tsv.gz)


def write(df, panel):
    if panel in GZ_PANELS:
        df.to_csv(OUT / f"source_data_{panel}.tsv.gz", sep="\t", index=False,
                  compression={"method": "gzip", "compresslevel": 9, "mtime": 0})
    else:
        df.to_csv(OUT / f"source_data_{panel}.tsv", sep="\t", index=False)


# ---------------------------------------------------------------- a
def panel_a(axes):
    de = {g: read_de(f"DE_simple_{g}.csv.gz") for g in GENO}
    ecurv = read_de("DE_simple_Ecurvula.csv.gz")
    with open(INP / "triplets.tsv") as fh:
        trip = [l.rstrip("\n").split("\t") for l in fh][1:]
    with open(INP / "cross_species_triplets.csv") as fh:
        cst = {(r["genotype"], r["time"]): r for r in csv.DictReader(fh)}
    pts, stats = [], []
    hb = None
    for ax, g in zip(axes, GENO):
        xs, ys = [], []
        for e, a, b in trip:
            if e not in ecurv or a not in de[g] or b not in de[g]:
                continue
            vals = (*ecurv[e], *de[g][a], *de[g][b])
            if None in vals:
                continue
            xs += [vals[0], vals[0]]
            ys += [vals[2], vals[4]]
            pts += [(g, e, a, "A", vals[0], vals[2]), (g, e, b, "B", vals[0], vals[4])]
        xs, ys = np.array(xs), np.array(ys)
        n = len(xs) // 2
        assert n == int(cst[(g, "T3")]["n"]), (g, n)
        rho = float(spearmanr(xs, ys).correlation)
        stats.append({"genotype": g, "n_triplets": n, "rho_pooled_AB": rho,
                      "points_outside_axes": int(((np.abs(xs) > 8) | (np.abs(ys) > 8)).sum())})
        # seaborn has no hexagonal binning; coloured log-count hexbin + quadrant guides
        hb = ax.hexbin(xs, ys, gridsize=45, extent=(-8, 8, -8, 8), cmap=S.CMAP_HIC, mincnt=1, linewidths=0,
                       bins="log", vmin=0.3, vmax=1000, zorder=2)
        ax.set_facecolor("white")
        ax.axhline(0, color=S.GREY, lw=0.45, zorder=3)
        ax.axvline(0, color=S.GREY, lw=0.45, zorder=3)
        ax.plot([-8, 8], [-8, 8], color=S.INK, lw=0.4, ls=":", alpha=0.45, zorder=3)
        ax.set(xlim=(-8, 8), ylim=(-8, 8), xticks=[-5, 0, 5], yticks=[-5, 0, 5], aspect="equal")
        ax.set_title(GENO_LABEL[g], loc="left", color=S.INK, fontweight="normal", pad=2)
        ax.text(0.04, 0.96, f"ρ = {rho:.3f}\nn = {n:,}", transform=ax.transAxes, ha="left", va="top",
                fontsize=S.FS, color=S.INK, zorder=4)
    axes[0].set_ylabel("tef log$_2$FC")
    axes[1].set_xlabel(r"$\it{E.\,curvula}$ log$_2$FC")
    for ax in axes[1:]:
        ax.set_yticklabels([])
    write(pd.DataFrame(pts, columns=["genotype", "curvula_gene", "tef_gene", "tef_copy",
                                     "curvula_T3_log2FC", "tef_T3_log2FC"]), "a")
    write(pd.DataFrame(stats), "a_rho")
    return hb, stats


# ---------------------------------------------------------------- b (Spearman ρ reference + Δρ; old Fig. 5e)
def panel_rho_bars(ax):
    """Compare tef–tef baseline Spearman ρ against E. curvula–tef similarity (with / without E_3_Rep3)."""
    tt = [r for r in tsv("check2_tef_tef_rho.tsv") if r["rho_pooled"]]
    bt = {(r["curvula"], r["genotype"]): float(r["rho_mean"])
          for r in tsv("p55_rho_curvula_bootstrap.tsv") if not r["stat"]}
    refs = [(re.sub(r"\bD\b", "Dessie", r["pair"]).replace("-", "–"), float(r["rho_pooled"]), S.GREY) for r in tt]
    for i, (lab, rv, col) in enumerate(refs):
        ax.scatter([rv], [i], marker="s", s=18, color=col, edgecolor=S.INK, lw=0.5, zorder=3)
    ax.axhline(len(refs) - 0.5, color=S.LIGHT, lw=0.6, ls="--", zorder=0)
    for j, g in enumerate(GENO):
        y = len(refs) + j
        r_all = bt[("with_E_3_Rep3", g)]
        r_wo = bt[("without_E_3_Rep3", g)]
        ax.plot([r_wo, r_all], [y, y], color=S.GENOTYPE[g], lw=1.2, zorder=2)
        ax.scatter([r_all], [y], marker="o", s=24, color=S.GENOTYPE[g], edgecolor=S.INK, lw=0.6, zorder=4)
        ax.scatter([r_wo], [y], marker="D", s=18, facecolor="white", edgecolor=S.GENOTYPE[g], lw=0.8, zorder=4)
    ax.set_yticks(range(len(refs) + len(GENO)))
    ax.set_yticklabels([r[0] for r in refs] + [f"curvula–{GENO_LABEL[g]}" for g in GENO])
    ax.set_ylim(len(refs) + len(GENO) - 0.4, -0.6)
    ax.set_xlim(0.22, 1.0)
    ax.set_xticks([0.3, 0.5, 0.7, 0.9])
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel(r"Spearman ρ", labelpad=1)


def panel_drho(ax):
    rows = tsv("p55_rho_curvula_bootstrap.tsv")
    sel = {(r["curvula"], r["genotype"]): r for r in rows if r["stat"] == "mean"}
    nn = {r["curvula"]: int(r["n"]) for r in rows}
    lr = [r for r in tsv("p55_rev1_rho_loo.tsv") if r["dropped"] != "none"]
    cmps = [("P55-D", "diff_P55_D", "P55 − Dessie"), ("P55-P37", "diff_P55_P37", "P55 − P37")]
    out = []
    for i, (c, col, _) in enumerate(cmps):
        v = [float(r[col]) for r in lr]
        ax.plot([min(v), max(v)], [i, i], color=S.LIGHT, lw=4.5, solid_capstyle="butt", zorder=1)
        for cv, dy, mk, face in (("with_E_3_Rep3", -0.13, "o", S.INK), ("without_E_3_Rep3", 0.13, "D", "white")):
            r = sel[(cv, c)]
            d, lo, hi = float(r["diff"]), float(r["ci_lo"]), float(r["ci_hi"])
            ax.plot([lo, hi], [i + dy, i + dy], color=S.INK, lw=0.8, zorder=2)
            ax.scatter([d], [i + dy], marker=mk, s=20 if mk == "o" else 16, facecolor=face, edgecolor=S.INK,
                       linewidth=0.7, zorder=3)
            out.append({"comparison": c, "curvula_fit": cv, "n_triplets": nn[cv], "rho_difference_mean_AB": d,
                        "ci95_lo": lo, "ci95_hi": hi, "loo_min": min(v), "loo_max": max(v), "n_omissions": len(v)})
    ax.axvline(0, color=S.GREY, lw=0.6, ls="--", zorder=0)
    ax.set_yticks([0, 1])
    ax.set_yticklabels([c[2] for c in cmps])
    ax.set_ylim(1.6, -0.6)
    ax.set_xlim(-0.15, 0.15)
    ax.set_xticks([-0.1, 0, 0.1])
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel(r"Δρ ($\it{E.\,curvula}$)", labelpad=1)
    h = [plt.Line2D([], [], color=S.LIGHT, lw=4),
         plt.Line2D([], [], marker="o", color=S.INK, lw=0.8, ms=4),
         plt.Line2D([], [], marker="D", mfc="white", mec=S.INK, color=S.INK, lw=0.8, ms=3.6)]
    ax.legend(h, ["LOO range (n = 24)", "All (95% CI)", "−1 curvula rep (95% CI)"], loc="upper right",
              bbox_to_anchor=(1.02, -0.52), ncol=2, handlelength=1.1, handletextpad=0.35, borderaxespad=0,
              labelspacing=0.2, columnspacing=0.7)
    write(pd.DataFrame(out), "b")


# ---------------------------------------------------------------- c (conserved responders)
def panel_b(ax):
    with open(INP / "conserved_drought_triplets.csv") as fh:
        rows = list(csv.DictReader(fh))
    c = {t: Counter(r[f"conserved_{t}"] for r in rows if r[f"conserved_{t}"]) for t in ("T2", "T3")}
    m = None
    with open(INP / "robustness.txt") as fh:
        for line in fh:
            m = m or re.search(re.escape(DP55) + r"\s+T2: conserved\s+(\d+) \(up (\d+) / down (\d+)\)", line)
    c1 = {r["variant"]: r for r in tsv("check1_conserved_T3.tsv")}
    wo = c1["without E_3_Rep3"]
    assert int(c1["with E_3_Rep3"]["up"]) == c["T3"]["up"] and int(c1["with E_3_Rep3"]["down"]) == c["T3"]["down"]
    df = pd.DataFrame([("T2 D+P55", int(m.group(2)), int(m.group(3))),
                       ("T2 +P37", c["T2"]["up"], c["T2"]["down"]),
                       ("T3", c["T3"]["up"], c["T3"]["down"]),
                       ("T3 −E_3_Rep3", int(wo["up"]), int(wo["down"]))], columns=["set", "up", "down"])
    long = pd.concat([df.assign(dir="UP", value=df["up"]), df.assign(dir="DOWN", value=-df["down"])])
    sns.barplot(data=long, x="set", y="value", hue="dir", dodge=False, palette={"UP": S.UP, "DOWN": S.DOWN}, saturation=1, **S.OUTLINE,
                ax=ax)
    if ax.get_legend():
        ax.get_legend().remove()
    for bar in ax.patches:  # narrower bars (seaborn 0.12 barplot has no width argument)
        w = bar.get_width(); bar.set_x(bar.get_x() + w * 0.2); bar.set_width(w * 0.6)
    top, bot = df["up"].max(), df["down"].max()
    ax.axhline(0, color=S.INK, lw=0.6)
    ax.set_ylim(-bot * 1.15, top * 1.12)
    ax.set_yticks([-500, 0, 500, 1000])
    ax.set_yticklabels(["500", "0", "500", "1,000"])
    ax.set_xlabel("")
    ax.set_ylabel("Conserved triplets")
    ax.tick_params(axis="x", length=0)
    ax.set_xticklabels(["T2\nDessie\n+P55", "T2\n+P37", "T3", "T3\n−1 rep"])
    ax.text(0.99, 0.99, "Up", color=S.INK, transform=ax.transAxes, ha="right", va="top", fontweight="normal")
    ax.text(0.99, 0.01, "Down", color=S.INK, transform=ax.transAxes, ha="right", va="bottom", fontweight="normal")
    write(df.assign(primary=[True, False, False, False]), "c")
    return df


# ---------------------------------------------------------------- c
def load_enrich():
    tab = {}
    for t in ("T2", "T3"):
        for d in ("up", "down"):
            for s in ("all", "noHarvestFlag"):
                with open(INP / f"conserved_enrich_{t}_{d}_{s}.csv") as fh:
                    for r in csv.DictReader(fh):
                        tab[(t, d, s, r["id"])] = r
    for r in tsv("robustness_terms.tsv"):
        if r["variant"] == DP55 and r["time"] == "T2":
            tab[("T2dp", r["dir"], r["bg"], r["term"])] = r
    return tab


def panel_c(ax, cax_up, cax_dn):
    tab = load_enrich()
    rec = []
    for i, (d, tid, name) in enumerate(TERMS):
        for j, (t, s, lab) in enumerate(COLS):
            r = tab.get((t, d, s, tid))
            if r is None:
                continue
            rec.append({"term": name, "id": tid, "direction": d, "timepoint": t, "set": s, "col": j, "row": i,
                        "k": int(r["k"]), "K": int(r["K"]), "fold": float(r["fold"]), "padj": float(r["padj"])})
    df = pd.DataFrame(rec)
    df["mlog10_padj"] = -np.log10(df["padj"].clip(lower=1e-300))
    df["significant"] = df["padj"] < 0.05
    vmax = math.ceil(df["mlog10_padj"].max())
    norm = mpl.colors.Normalize(0, vmax)
    cmaps = {"up": plt.get_cmap("Reds"), "down": plt.get_cmap("Blues")}
    size = lambda k: 4 + 7 * k  # noqa: E731  marker area (pt^2) grows linearly with k
    for d in ("up", "down"):
        sub = df[(df.direction == d) & df.significant]
        sns.scatterplot(data=sub, x="col", y="row", hue="mlog10_padj", hue_norm=norm, palette=cmaps[d],
                        size="k", sizes=(size(sub.k.min()), size(sub.k.max())), size_norm=(sub.k.min(), sub.k.max()),
                        edgecolor=S.INK, linewidth=0.4, legend=False, ax=ax, zorder=3)
    ns = df[~df.significant]
    sns.scatterplot(data=ns, x="col", y="row", s=[size(k) for k in ns.k], facecolor="white", edgecolor=S.GREY,
                    linewidth=0.5, legend=False, ax=ax, zorder=3)
    present = set(zip(df["col"], df["row"]))
    for i in range(len(TERMS)):
        for j in range(len(COLS)):
            if (j, i) not in present:
                ax.text(j, i, "–", ha="center", va="center", color=S.LIGHT, fontsize=S.FS, zorder=2)
    ax.axhline(5.5, color=S.GREY, lw=0.6, alpha=0.5)
    for xv in (1.5, 3.5):
        ax.axvline(xv, color=S.LIGHT, lw=0.5)
    ax.set_xticks(range(len(COLS)))
    ax.set_xticklabels([c[2] for c in COLS])
    ax.set_yticks(range(len(TERMS)))
    ax.set_yticklabels([n for _, _, n in TERMS])
    ax.set_xlim(-0.5, len(COLS) - 0.5)
    ax.set_ylim(len(TERMS) - 0.5, -0.5)
    ax.set_xlabel("")
    ax.set_ylabel("")
    ax.tick_params(length=0)
    sns.despine(ax=ax, left=True, bottom=True)
    for xg, lab in GROUPS:
        ax.text(xg, -0.75, lab, ha="center", va="bottom")
    for cax, d, lab in ((cax_up, "up", "Up"), (cax_dn, "down", "Down")):
        cb = plt.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=cmaps[d]), cax=cax, orientation="horizontal")
        cb.set_ticks([0, vmax // 2, vmax])
        cb.outline.set_linewidth(0.4)
        cax.set_title(lab, color=S.INK, fontweight="normal", pad=2, loc="center")
    cax_dn.set_xlabel("−log$_{10}$ padj", labelpad=1)
    write(df.drop(columns=["col", "row"]), "d")
    return df, size


def size_legend(ax, size, ks=(2, 8, 14, 22)):
    h = [plt.scatter([], [], s=size(k), facecolor=S.LIGHT, edgecolor=S.INK, linewidth=0.4) for k in ks]
    h.append(plt.scatter([], [], s=size(8), facecolor="white", edgecolor=S.GREY, linewidth=0.5))
    ax.legend(h, [str(k) for k in ks] + ["n.s."], title="Genes", loc="upper left",
              bbox_to_anchor=(0, 1), handletextpad=0.3, labelspacing=0.7, borderaxespad=0)
    ax.axis("off")


# ---------------------------------------------------------------- d
def panel_d(ax):
    rows = tsv("check9_loo_T3.tsv")
    base = next(r for r in rows if r["lib"] == "baseline")
    loo = [r for r in rows if r["lib"] != "baseline"]
    wo = {r["variant"]: r for r in tsv("check1_conserved_T3.tsv")}["without E_3_Rep3"]
    out = []
    for tid, col, name in LOO_TERMS:
        v = [float(r[col]) for r in loo]
        out.append({"term": name, "id": tid, "padj_all_libraries": float(base[col]), "padj_loo_min": min(v),
                    "padj_loo_max": max(v), "loo_significant": sum(x < 0.05 for x in v), "loo_n": len(v),
                    "lost_in": ";".join(r["lib"] for r in loo if float(r[col]) >= 0.05),
                    "padj_without_E_3_Rep3": float(wo[col])})
    df = pd.DataFrame(out)
    lg = lambda x: -np.log10(x)  # noqa: E731
    for i, r in df.iterrows():
        col = S.DOWN if r["id"].startswith("GO") else S.UP
        ax.plot([lg(r.padj_loo_max), lg(r.padj_loo_min)], [i, i], color=col, lw=1.8, solid_capstyle="butt")
    sns.scatterplot(x=lg(df.padj_all_libraries), y=df.index, color=S.INK, s=22, zorder=3, ax=ax, legend=False)
    sns.scatterplot(x=lg(df.padj_without_E_3_Rep3), y=df.index, marker="D", facecolor="white", edgecolor=S.INK,
                    linewidth=0.7, s=18, zorder=4, ax=ax, legend=False)
    ax.axvline(lg(0.05), color=S.GREY, ls="--", lw=0.6)
    ax.set_yticks(df.index)
    ax.set_yticklabels(df.term)
    ax.set_ylim(len(df) - 0.5, -0.5)
    ax.set_xlabel("−log$_{10}$ padj")
    ax.set_xlim(0, 8.8)
    ax.set_xticks([0, 2, 4, 6, 8])
    ax.tick_params(axis="y", length=0)
    h = [plt.Line2D([], [], color=S.GREY, lw=1.8),
         plt.Line2D([], [], marker="o", color=S.INK, ls="none", ms=4),
         plt.Line2D([], [], marker="D", mfc="white", mec=S.INK, ls="none", ms=3.6)]
    ax.legend(h, ["LOO range (n = 24)", "All libraries", "−1 curvula rep"], loc="upper left",
              bbox_to_anchor=(0.0, -0.34), ncol=2, handlelength=1.2, handletextpad=0.4, borderaxespad=0,
              labelspacing=0.3, columnspacing=0.9)
    write(df, "e")
    return df


def mm_axes(fig, x, y, w, h, H):
    """Axes placed in mm from the lower-left corner of a 180 x H mm figure."""
    return fig.add_axes([x / S.DOUBLE_MM, y / H, w / S.DOUBLE_MM, h / H])


def main():
    S.set_theme()
    mpl.rcParams.update({"mathtext.fontset": "custom", "mathtext.it": "Arial:italic", "mathtext.rm": "Arial"})
    H = 178
    fig = S.figure(H)
    sq, y1 = 30.5, H - 39
    axes_a = [mm_axes(fig, 13 + i * (sq + 2.0), y1, sq, sq, H) for i in range(3)]
    cax_a = mm_axes(fig, 13 + 3 * sq + 2 * 2.0 + 1.5, y1, 2.2, sq * 0.85, H)
    ax_b1 = mm_axes(fig, 145, H - 30, 33, 22, H)
    ax_b2 = mm_axes(fig, 145, H - 55, 33, 16, H)
    ax_c = mm_axes(fig, 16.5, 72, 49.5, 41, H)
    ax_e = mm_axes(fig, 28, 19, 38, 32, H)
    ax_d = mm_axes(fig, 99, 14, 53, 82, H)
    ax_leg = mm_axes(fig, 157, 64, 21, 34, H)
    cax_up = mm_axes(fig, 159, 41, 17, 2.2, H)
    cax_dn = mm_axes(fig, 159, 24, 17, 2.2, H)

    hb, rho = panel_a(axes_a)
    cb = fig.colorbar(hb, cax=cax_a)
    cb.set_ticks([1, 10, 100, 1000])
    cb.set_ticklabels(["1", "10", "10²", "10³"])
    cb.ax.minorticks_off()
    cax_a.set_title("Count", loc="left", pad=6)
    cb.outline.set_linewidth(0.4)
    panel_rho_bars(ax_b1)
    panel_drho(ax_b2)
    panel_b(ax_c)
    _, size = panel_c(ax_d, cax_up, cax_dn)
    size_legend(ax_leg, size)
    panel_d(ax_e)

    fig.text(2 / 180, (H - 3) / H, "a", fontsize=S.FS + 1, fontweight="bold", ha="left", va="top")
    fig.text(124 / 180, (H - 3) / H, "b", fontsize=S.FS + 1, fontweight="bold", ha="left", va="top")
    fig.text(2 / 180, 117 / H, "c", fontsize=S.FS + 1, fontweight="bold", ha="left", va="top")
    fig.text(72 / 180, 104 / H, "d", fontsize=S.FS + 1, fontweight="bold", ha="left", va="top")
    fig.text(2 / 180, 56 / H, "e", fontsize=S.FS + 1, fontweight="bold", ha="left", va="top")
    S.save(fig, OUT, "fig6_conservation_v5")
    print({r["genotype"]: round(r["rho_pooled_AB"], 3) for r in rho})


if __name__ == "__main__":
    main()
