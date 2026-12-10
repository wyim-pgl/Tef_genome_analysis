#!/usr/bin/env python3
"""Fig. 4 (v5.2 redraw): harvest clock index, T0 DE surge, and gene-level drought marker pheatmap.

Panels:
  a  per-library dawn-minus-dusk index, per line
  b  T0 drought - control DE genes at padj < 0.05 (main model)
  c  all quantified annotated marker genes across D, P37, P55, and E. curvula (R pheatmap)
Run: /home/wyim/miniconda3/envs/jcvi/bin/python figures/v5/fig4_design_clock/scripts/fig4_design_clock_v5.py
"""
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from pypdf import PdfReader, PdfWriter, Transformation
import seaborn as sns

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT.parent))
import style_v5 as S  # noqa: E402

INP, OUT = ROOT / "inputs", ROOT / "outputs"
RSCRIPT = Path("/home/wyim/miniconda3/envs/R/bin/Rscript")
TIMES = ["T0", "T1", "T2", "T3"]
GENO = ["D", "P37", "P55"]
LINES = ["D", "P37", "P55", "E"]
LINE_NAME = {"D": "Dessie", "P37": "P37", "P55": "P55", "E": "E. curvula"}
JITTER_SEED = 20261126                              # seaborn stripplot jitter draws from np.random (global)

S.set_theme()


def write_src(df: pd.DataFrame, panel: str) -> None:
    df.to_csv(OUT / f"source_data_{panel}.tsv", sep="\t", index=False)


# ------------------------------------------------------------------------------------------- a
IDX_RE = re.compile(r"^\s*(D|P37|P55)?\s*(T[0-3])\s+control\s+(.+?)\s*\|\s*drought\s+(.+?)\s*$")


def parse_index(path, line_default=None, after="dawn-minus-dusk index"):
    out, on = {}, False
    for l in open(path):
        if after in l:
            on = True
            continue
        if not on:
            continue
        m = IDX_RE.match(l)
        if not m:
            if out and l.strip() == "":
                break
            continue
        line = m.group(1) or line_default
        out[(line, m.group(2), "control")] = [float(x) for x in m.group(3).split()]
        out[(line, m.group(2), "drought")] = [float(x) for x in m.group(4).split()]
    return out


def panel_a(axes):
    idx = parse_index(INP / "clock_phase_report.txt")
    idx.update(parse_index(INP / "report.txt", line_default="E", after="curvula dawn-minus-dusk index"))
    assert len(idx) == 32 and sum(map(len, idx.values())) == 95, "expected 95 analysed libraries"
    pts = pd.DataFrame([{"line": l, "time": t, "condition": c, "library": k + 1, "index": v}
                        for (l, t, c), vals in idx.items() for k, v in enumerate(vals)])
    lo, hi = pts["index"].min() - 0.4, pts["index"].max() + 0.4
    np.random.seed(JITTER_SEED)                       # reproducible jitter positions (values unchanged)
    for ax, line in zip(axes, LINES):
        sub = pts[pts.line == line]
        ax.axhline(0, color=S.LIGHT, lw=0.6, zorder=0)
        sns.stripplot(data=sub, x="time", y="index", hue="condition", hue_order=["control", "drought"],
                      order=TIMES, palette=S.CONDITION, dodge=True, jitter=0.12, size=3.6,
                      linewidth=S.OUTLINE["linewidth"], edgecolor=S.INK, ax=ax, legend=False)
        ax.set_ylim(lo, hi)
        ax.set_xlabel("")
        ax.set_ylabel("")
        ax.set_title(LINE_NAME[line], style="italic" if line == "E" else "normal")
        if ax is not axes[0]:
            ax.set_yticklabels([])
    axes[0].set_ylabel("Dawn − dusk clock index")
    h = [Line2D([], [], marker="o", ls="none", mfc=S.CONDITION[c], mec=S.INK, mew=0.4, ms=4.5)
         for c in ("control", "drought")]
    axes[-1].legend(h, ["Control", "Drought"], loc="upper right", bbox_to_anchor=(1.02, 1.0), handletextpad=0.1,
                    borderaxespad=0, labelspacing=0.2)
    write_src(pts, "a")
    return pts


# ------------------------------------------------------------------------------------------- b
def panel_b(ax):
    summ = pd.read_csv(INP / "DE_simple_summary.csv")
    rec = []
    for g in GENO:
        p = pd.read_csv(INP / f"DE_simple_{g}.csv.gz", usecols=["padj_T0"])["padj_T0"].dropna()
        sig = int((p < 0.05).sum())
        ref = int(summ.loc[(summ.genotype == g) & (summ.term == "T0"), "n_padj"].iloc[0])
        assert sig == ref, (g, sig, ref)
        rec.append({"genotype": g, "padj_lt_0.05": sig, "tested_finite_padj": len(p), "fraction": sig / len(p)})
    df = pd.DataFrame(rec)
    sns.barplot(data=df, y="genotype", x="padj_lt_0.05", hue="genotype", palette=S.GENOTYPE, dodge=False,
                saturation=1, width=0.48, ax=ax, **S.OUTLINE)
    ax.set_yticklabels([LINE_NAME[g] for g in df["genotype"]])
    if ax.get_legend():
        ax.get_legend().remove()
    ax.set_xlim(0, 12000)
    ax.set_xticks([0, 5000, 10000])
    ax.set_xticklabels(["0", "5k", "10k"])
    ax.set_xlabel("T0 DE genes (padj < 0.05)")
    ax.set_ylabel("")
    ax.tick_params(axis="y", length=0)
    write_src(df, "b")
    return df


# ------------------------------------------------------------------------------------------- c
def build_panel_c_pdf(out_pdf: Path) -> None:
    """Render all quantified individual drought marker genes via R pheatmap as a vector PDF."""
    in_tsv = INP / "marker_genes_all_lfc.tsv"
    src_c = OUT / "source_data_c.tsv"
    r_script = Path(__file__).resolve().parent / "fig4c_pheatmap.R"
    env = {**os.environ, "DISPLAY": ""}
    subprocess.run([str(RSCRIPT), str(r_script), str(in_tsv), str(out_pdf), str(src_c)], check=True, env=env)
    old_d = OUT / "source_data_d.tsv"
    if old_d.exists():
        old_d.unlink()


def main():
    H = 206
    fig = S.figure(H)

    def y(mm):
        return 1 - mm / H

    ga = fig.add_gridspec(1, 4, wspace=0.08, left=0.085, right=0.66, top=y(7), bottom=y(47))
    axes_a = [fig.add_subplot(ga[0, i]) for i in range(4)]
    panel_a(axes_a)
    gb = fig.add_gridspec(1, 1, left=0.78, right=0.985, top=y(10), bottom=y(44))
    ax_b = fig.add_subplot(gb[0, 0])
    panel_b(ax_b)
    S.letter(axes_a[0], "a", dx=-0.5, dy=1.08)
    S.letter(ax_b, "b", dx=-0.38, dy=1.14)
    fig.text(0.015, y(57.5), "c", fontsize=S.FS + 1, fontweight="bold", ha="left", va="bottom")
    S.save(fig, OUT, "fig4_design_clock_v5")

    # Overlay pure vector R pheatmap PDF onto bottom of fig4_design_clock_v5.pdf, then re-rasterize PNG/SVG
    with tempfile.TemporaryDirectory() as td:
        heat_pdf = Path(td) / "fig4c_pheatmap.pdf"
        build_panel_c_pdf(heat_pdf)
        out_pdf = OUT / "fig4_design_clock_v5.pdf"
        r_base = PdfReader(str(out_pdf))
        r_heat = PdfReader(str(heat_pdf))
        page = r_base.pages[0]
        pt_per_mm = 72.0 / 25.4
        page.merge_transformed_page(r_heat.pages[0], Transformation().translate(tx=1.0 * pt_per_mm, ty=1.0 * pt_per_mm))
        writer = PdfWriter()
        writer.add_page(page)
        with open(out_pdf, "wb") as fh:
            writer.write(fh)
        w_pt, h_pt = map(float, PdfReader(str(out_pdf)).pages[0].mediabox.upper_right)
        assert abs(w_pt * 25.4 / 72 - S.DOUBLE_MM) < 0.2 and abs(h_pt * 25.4 / 72 - H) < 0.2, (w_pt, h_pt)
        subprocess.run(["pdftoppm", "-png", "-r", "600", "-singlefile", str(out_pdf),
                        str(OUT / "fig4_design_clock_v5")], check=True)
        subprocess.run(["pdftocairo", "-svg", str(out_pdf), str(OUT / "fig4_design_clock_v5.svg")], check=True)


if __name__ == "__main__":
    main()
