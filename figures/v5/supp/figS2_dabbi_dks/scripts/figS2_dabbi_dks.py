#!/usr/bin/env python3
"""Fig. S2 (v5.2): Dabbi vs PI-494237 hap1 dotplot and per-chromosome dKs (moved from Fig. 3 v5, 2026-11-23).

  a  gene-level jcvi.graphics.dotplot of the Dabbi-hap1 jcvi anchors (dabbi_hap1.anchors, from
     figures/v5/fig3_synteny/scripts/make_jcvi_inputs.py), blocks coloured by orientation (forward grey, reverse ink),
     read-supported candidate inversions circled
  b  dKs(B - A) per homoeologous chromosome pair and genome-wide, median + bootstrap 95% CI (seaborn)
Same data as figures/fig2_synteny/fig2_synteny.py panels a and d. Every value is read from ../inputs/.

Run: /home/wyim/miniconda3/envs/jcvi/bin/python scripts/figS2_dabbi_dks.py
"""
import json
import re
import gzip
import shutil
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parents[1]
INP, OUT = HERE / "inputs", HERE / "outputs"
sys.path.insert(0, str(HERE.parents[1]))
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.collections import LineCollection  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
import seaborn as sns  # noqa: E402
from jcvi.formats.bed import Bed  # noqa: E402
from jcvi.graphics.dotplot import Palette, dotplot  # noqa: E402
import style_v5 as S  # noqa: E402

S.set_theme()
plt.rcParams["text.usetex"] = False
import logging  # noqa: E402
logging.getLogger("fontTools").setLevel(logging.WARNING)
plt.rcParams.update({"mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic"})
NAME = {"oth": "O. thomaeum", "sbi": "S. bicolor", "osa": "O. sativa", "zjn": "Z. japonica"}
COL = {k: S.SPECIES[k] for k in NAME}
MIN_N = 30
CAP = []


def cap(panel, key, value):
    CAP.append({"panel": panel, "key": key, "value": value})


def chr_key(c):
    m = re.search(r"(\d+)([AB])$", c)
    return (m.group(2), int(m.group(1)))


def tsv(name, **kw):
    return pd.read_csv(INP / name, sep="\t", **kw)


def alignment_stats():
    """Whole-genome alignment numbers for the caption (minimap2 PAF; same filter as dna_summarize.selected)."""
    paf = tsv("hap1_vs_dabbi.paf_cols1-12_tp.tsv", header=None)
    sel = paf[(paf[12] == "P") & (paf[11] >= 20) & (paf[11] < 255) & (paf[10] >= 1000)]
    cov = tsv("coverage.tsv")
    cov = cov[cov.scope == "primary_mapq20_block1kb"].groupby("axis")[["covered_bp", "length_bp"]].sum()
    summ = json.loads((INP / "summary.json").read_text())
    lens = tsv("chromosome_lengths.tsv").groupby("assembly").length_bp.sum()
    cap("a", "paf_records_selected", len(sel))
    cap("a", "paf_records_total", len(paf))
    cap("a", "paf_reverse_records", int((sel[4] == "-").sum()))
    cap("a", "coverage_hap1", f"{cov.loc['query', 'covered_bp'] / cov.loc['query', 'length_bp']:.1%}")
    cap("a", "coverage_dabbi", f"{cov.loc['target', 'covered_bp'] / cov.loc['target', 'length_bp']:.1%}")
    cap("a", "approx_identity", f"{summ['totals']['approx_alignment_identity']:.4f}")
    cap("a", "hap1_Mb", f"{lens['PI494237_hap1'] / 1e6:.0f}")
    cap("a", "dabbi_Mb", f"{lens['Dabbi'] / 1e6:.0f}")


def panel_a(fig, rrect):
    """Gene-level dotplot of Dabbi-hap1 jcvi anchors using native jcvi.graphics.dotplot + A/B & inversion markup."""
    qbed, sbed = Bed(str(INP / "jcvi_dabbi.bed.gz")), Bed(str(INP / "jcvi_hap1.bed.gz"))
    rx, ry, rw, rh = rrect
    root = fig.add_axes([rx, ry, rw, rh], zorder=0)
    ax_f = [rx + 0.18 * rw, ry + 0.14 * rh, 0.68 * rw, 0.68 * rh]
    ax = fig.add_axes(ax_f, zorder=1)
    with tempfile.TemporaryDirectory() as tmp:
        anchors = str(Path(tmp) / "dabbi_hap1.anchors")
        with gzip.open(INP / "dabbi_hap1.anchors.gz", "rb") as fi, open(anchors, "wb") as fo:
            shutil.copyfileobj(fi, fo)
        palette = Palette.from_block_orientation(anchors, qbed, sbed, forward_color=S.DOWN, reverse_color=S.UP)
        dotplot(anchors, qbed, sbed, fig, root, ax, palette=palette, minfont=5, sep=True,
                sepcolor=S.JCVI_SEP, chrlw=0.32, title="", genomenames="Dabbi_hap1",
                sample_number=10 ** 6, usetex=False)
    for c in ax.collections:
        c.set_sizes([1.6])

    # Keep JCVI's native breaks & green grid; clean JCVI's C01 text by matching exact coordinates
    qb = list(qbed.get_breaks())
    sb = list(sbed.get_breaks())
    xs_, ys_ = len(qbed), len(sbed)
    for t in list(root.texts):
        px, py = t.get_position()
        if abs(py - 0.91) < 1e-4:
            pos = ((px - 0.10) / 0.80) * xs_
            hit = min(qb, key=lambda r: abs((r[1] + r[2]) / 2 - pos))
            sid, beg, end = hit
            num = int(re.search(r"(\d+)$", sid).group(1))
            sg = "A" if "A" in sid else "B"
            t.set_position((0.18 + ((beg + end) / 2 / xs_) * 0.68, 0.862))
            t.set_rotation(0)
            t.set_ha("center")
            t.set_va("bottom")
            t.set_text(str(num) if num in (1, 3, 5, 7, 10) else "")
            t.set_fontsize(S.FS)
            t.set_color(S.SUB_A if sg == "A" else S.SUB_B)
        elif abs(px - 0.91) < 1e-4:
            pos = ((0.90 - py) / 0.80) * ys_
            hit = min(sb, key=lambda r: abs((r[1] + r[2]) / 2 - pos))
            sid, beg, end = hit
            num = int(re.search(r"(\d+)$", sid).group(1))
            sg = "A" if "A" in sid else "B"
            t.set_position((0.892, 0.82 - ((beg + end) / 2 / ys_) * 0.68))
            t.set_ha("left")
            t.set_va("center")
            t.set_text(str(num) if num in (1, 3, 5, 7, 10) else "")
            t.set_fontsize(S.FS)
            t.set_color(S.SUB_A if sg == "A" else S.SUB_B)
        else:
            t.set_fontsize(S.FS)

    ax.tick_params(labelsize=S.FS, labelcolor=S.GREY)
    ax.set_xlabel("Dabbi reference (gene order)", fontsize=S.FS)
    ax.set_ylabel("PI-494237 hap1 (gene order)", fontsize=S.FS)

    n_rev = sum(1 for v in palette.values() if v == S.UP)
    inv = tsv("inv_read_supported.tsv")
    qo, so = qbed.order, sbed.order
    xs = [(qo[a][0] + qo[b][0]) / 2 for a, b in zip(inv.dabbi_gene_first, inv.dabbi_gene_last)]
    ys = [(so[a][0] + so[b][0]) / 2 for a, b in zip(inv.hap1_gene_first, inv.hap1_gene_last)]
    ax.scatter(xs, ys, s=46, facecolor="none", edgecolor=S.GENOTYPE["D"], lw=1.2, zorder=5)
    inv.assign(x_rank=xs, y_rank=ys).to_csv(OUT / "source_data_a_inversions.tsv", sep="\t", index=False)

    # Markup: subgenome A/B dashed boundary + thin subgenome strips along top & right
    xb = next(b for sid, b, e in qb if sid == "DB01")
    yb = next(b for sid, b, e in sb if sid == "HB01")
    ax.axvline(xb, color=S.SUB_B, lw=0.8, ls=(0, (3, 2)), zorder=3)
    ax.axhline(yb, color=S.SUB_B, lw=0.8, ls=(0, (3, 2)), zorder=3)
    from matplotlib.patches import Rectangle
    fxa, fya = xb / xs_, yb / ys_
    root.add_patch(Rectangle((0.18, 0.83), 0.68 * fxa, 0.02, fc=S.SUB_A, ec="white", lw=0.4))
    root.add_patch(Rectangle((0.18 + 0.68 * fxa, 0.83), 0.68 * (1 - fxa), 0.02, fc=S.SUB_B, ec="white", lw=0.4))
    root.add_patch(Rectangle((0.865, 0.82 - 0.68 * fya), 0.018, 0.68 * fya, fc=S.SUB_A, ec="white", lw=0.4))
    root.add_patch(Rectangle((0.865, 0.14), 0.018, 0.68 * (1 - fya), fc=S.SUB_B, ec="white", lw=0.4))
    root.text(0.18 + 0.34 * fxa, 0.93, "Dabbi A", ha="center", va="bottom", color=S.SUB_A, fontweight="bold", fontsize=S.FS)
    root.text(0.18 + 0.68 * fxa + 0.34 * (1 - fxa), 0.93, "Dabbi B", ha="center", va="bottom", color=S.SUB_B, fontweight="bold", fontsize=S.FS)
    root.text(0.96, 0.82 - 0.34 * fya, "A", ha="left", va="center", color=S.SUB_A, fontweight="bold", fontsize=S.FS)
    root.text(0.96, 0.14 + 0.34 * (1 - fya), "B", ha="left", va="center", color=S.SUB_B, fontweight="bold", fontsize=S.FS)

    leg_h = [Line2D([], [], marker="o", ls="none", color=S.DOWN, ms=3.5),
             Line2D([], [], marker="o", ls="none", color=S.UP, ms=3.5),
             Line2D([], [], marker="o", ls="none", mfc="none", mec=S.GENOTYPE["D"], mew=1.2, ms=5.5)]
    ax.legend(leg_h, ["forward block", "reverse block", "read-supported inversion (n = 9)"],
              loc="upper left", bbox_to_anchor=(-0.05, -0.15), ncol=2, handletextpad=0.3, columnspacing=0.9)
    ac = [l.split()[:2] for l in gzip.open(INP / "dabbi_hap1.anchors.gz", "rt") if not l.startswith("#")]
    pd.DataFrame([{"dabbi_gene": q, "hap1_gene": s_, "x_rank": qo[q][0], "y_rank": so[s_][0]} for q, s_ in ac]
                 ).to_csv(OUT / "source_data_a.tsv.gz", sep="\t", index=False,
                          compression={"method": "gzip", "compresslevel": 9, "mtime": 0})
    cap("a", "anchors", len(ac))
    cap("a", "blocks", len(palette))
    cap("a", "reverse_blocks", n_rev)
    cap("a", "read_supported_inversions", len(inv))
    alignment_stats()
    return ax


def panel_b(ax):
    d_all = tsv("ab_symmetry.tsv")
    d = d_all[d_all.A_chromosome != "ALL"].copy()      # genome-wide values are in Fig. 3c
    sps = ["oth", "sbi", "osa", "zjn"]
    num = lambda c: int(re.search(r"(\d+)A$", c).group(1))
    chroms = sorted({c for c in d.A_chromosome if c != "ALL"}, key=num)
    xpos = {c: i + 1 for i, c in enumerate(chroms)}
    off = dict(zip(sps, np.linspace(-0.27, 0.27, len(sps))))
    d["x"] = d.A_chromosome.map(xpos) + d.outgroup.map(off)
    d["on_scale"] = d.n >= MIN_N
    d["ci_excludes_0"] = (d.ci95_low > 0) | (d.ci95_high < 0)
    on = d[d.on_scale]
    ax.vlines(on.x, on.ci95_low, on.ci95_high, colors=on.outgroup.map(COL), lw=0.8)
    for sp in sps:
        s = on[on.outgroup == sp]
        for ex, fc in ((True, COL[sp]), (False, "white")):
            q = s[s.ci_excludes_0 == ex]
            sz = np.where(q.A_chromosome == "ALL", 22, 12)
            sns.scatterplot(x=q.x, y=q.median_dKs_B_minus_A, s=sz, color=fc, edgecolor=COL[sp], linewidth=0.8,
                            ax=ax, legend=False, zorder=3)
    ax.axhline(0, color=S.INK, lw=0.6, zorder=0)
    ytop = on.ci95_high.max() * 1.15
    ax.set_ylim(on.ci95_low.min() * 1.15, ytop)
    low = d[~d.on_scale]
    ax.scatter(low.x, [ytop * 0.96] * len(low), marker="^", s=14, facecolor="white",
               edgecolor=low.outgroup.map(COL), lw=0.8, zorder=3, clip_on=False)
    ax.set_xlim(0.4, len(chroms) + 0.6)
    ax.set_xticks([xpos[c] for c in chroms], [str(num(c)) for c in chroms])
    ax.set_xlabel("Homoeologous chromosome pair")
    ax.set_ylabel("ΔKs (B − A)")
    h = [Line2D([], [], marker="o", ls="none", mfc=COL[s], mec=COL[s], ms=4) for s in sps]
    leg = ax.legend(h, [NAME[s] for s in sps], ncol=2, loc="lower left", bbox_to_anchor=(0, 1.0),
                    handletextpad=0.1, columnspacing=0.9, borderaxespad=0.1)
    for t in leg.get_texts():
        t.set_style("italic")
    for _, r in d.iterrows():
        tag = "ALL" if r.A_chromosome == "ALL" else f"{num(r.A_chromosome)}A"
        if r.A_chromosome == "ALL" or r.ci_excludes_0 or not r.on_scale:
            cap("b", f"{r.outgroup}_{tag}", f"{r.median_dKs_B_minus_A:+.4f} [{r.ci95_low:.4f}, {r.ci95_high:.4f}], "
                                           f"n = {r.n}")
    pc = d[d.A_chromosome != "ALL"]
    cap("b", "per_chrom_CIs_excluding_0", f"{int((pc.ci_excludes_0 & pc.on_scale).sum())} of {len(pc)}")
    d.to_csv(OUT / "source_data_b.tsv", sep="\t", index=False)


def main():
    OUT.mkdir(exist_ok=True)
    W, H = 180, 108
    fig = S.figure(H)
    panel_a(fig, [0.005, 0.08, 0.51, 0.90])
    ax_b = fig.add_axes([108 / W, 24 / H, 70 / W, 62 / H])
    panel_b(ax_b)
    fig.text(2 / W, 1 - 2 / H, "a", fontsize=S.FS + 1, fontweight="bold", ha="left", va="top")
    fig.text(98 / W, 1 - 2 / H, "b", fontsize=S.FS + 1, fontweight="bold", ha="left", va="top")
    S.save(fig, OUT, "figS2_dabbi_dks")
    pd.DataFrame(CAP).to_csv(OUT / "caption_numbers.tsv", sep="\t", index=False)
    print("wrote", OUT / "figS2_dabbi_dks.png")


if __name__ == "__main__":
    main()
