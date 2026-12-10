"""Shared style for the v5 figure set (2026-11-23 redraw).

Author request (2026-11-23): redraw every figure; statistical panels with seaborn, genome panels
(karyotype/synteny, dotplot, Ks, chromosome painting, landscape) with jcvi; little text inside figures
(summaries belong in the caption or main text); calmer, consistent colours.

Palette: Okabe-Ito (colour-blind safe). One colour per category across all figures.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import seaborn as sns

V5 = Path(__file__).resolve().parent
MM = 1 / 25.4
DOUBLE_MM, SINGLE_MM, MAX_H_MM = 180, 80, 230
FS = 8           # every text >= 8 pt at print size (TPG/Wiley)

# ---- palette (v5.1, 2026-11-23: muted; author found v5 colours garish and confusable) ----
# Hue families are reserved: subgenome = indigo (A) / terracotta (B); haplotype = lightness within the
# subgenome hue (hap1 dark, hap2 light); genotypes and species use other hues; BUSCO/QC categories are greys.
GREY, LIGHT, INK = "#8A8A8A", "#DADADA", "#222222"
SUB_A, SUB_B = "#4C5B9C", "#B5523B"                  # subgenome A / B (hap1 shade)
SUB_A2, SUB_B2 = "#A9B1D8", "#E2A897"                # same subgenome, hap2 shade
SUBHAP = {("A", "hap1"): SUB_A, ("A", "hap2"): SUB_A2, ("B", "hap1"): SUB_B, ("B", "hap2"): SUB_B2}
HAP = {"hap1": "#3A3A3A", "hap2": "#A0A0A0"}        # haplotype alone (no subgenome split)
GENOTYPE = {"D": "#C9952B", "P37": "#3C8C98", "P55": "#8B5A8C"}   # mustard / steel teal / plum
CURVULA = "#5F9A5B"                                  # sage green
CONDITION = {"control": "#BDBDBD", "drought": "#2B2B2B"}   # neutral pair; hue reserved for subgenome/genotype
UP, DOWN = "#B2182B", "#2166AC"                      # RdBu ends
CMAP_DIV, CMAP_SEQ, CMAP_HIC = "RdBu_r", "Blues", "YlOrRd"
BUSCO = {"S": "#4D4D4D", "D": "#6FA8DC", "F": "#C9952B", "M": "#FFFFFF"}   # dark grey / muted blue / mustard / white
DABBI = "#CFCFCF"
FLOWCELL = ["#FFFFFF", "#CFCFCF", "#8F8F8F", "#4A4A4A", "#FFFFFF"]   # unordered flowcell fills (Fig. 3a); 5th drawn dotted
SPECIES = {"teff": INK, "ecurv": CURVULA, "oth": "#6FA8DC", "sbi": "#7A5C3E",
           "osa": "#999933", "zjn": GREY}
GENOMESCOPE = {"bg": "#E2E2E2", "hist": "#56B4E9", "full": "#000000", "uniq": "#F0E442", "err": "#D55E00"}
PANEL_TINT = {"bg": "#FAFAFA", "band": "#F5F5F5", "row": "#F6F6F6", "sig": "#F2F6FA", "parity": "#F2F2F2"}
JCVI_SEP = "#D0D0D0"
OI = dict(black=INK)                                 # back-compat alias
OUTLINE = dict(edgecolor=INK, linewidth=0.4)         # thin outline for bars / tiles


def set_theme():
    for p in ("/mnt/c/Windows/Fonts/arial.ttf", "/mnt/c/Windows/Fonts/arialbd.ttf",
              "/mnt/c/Windows/Fonts/ariali.ttf"):
        if Path(p).exists():
            font_manager.fontManager.addfont(p)
    sns.set_theme(style="ticks", context="paper", font="Arial", rc={
        "font.size": FS, "axes.titlesize": FS, "axes.labelsize": FS, "xtick.labelsize": FS,
        "ytick.labelsize": FS, "legend.fontsize": FS, "legend.title_fontsize": FS,
        "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
        "axes.titleweight": "normal", "axes.titlelocation": "left"})


def figure(h_mm, w_mm=DOUBLE_MM):
    assert w_mm in (DOUBLE_MM, SINGLE_MM) and h_mm <= MAX_H_MM
    return plt.figure(figsize=(w_mm * MM, h_mm * MM))


def letter(ax, s, dx=-0.08, dy=1.04):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=FS + 1, fontweight="bold", va="bottom", ha="left")


def save(fig, outdir, name):
    outdir = Path(outdir); outdir.mkdir(parents=True, exist_ok=True)
    small = [t.get_text() for t in fig.findobj(matplotlib.text.Text)
             if t.get_visible() and t.get_text().strip() and t.get_fontsize() < FS - 0.01]
    if small:
        raise SystemExit(f"text below {FS} pt: {small[:5]}")
    for ext, kw in (("pdf", {}), ("png", {"dpi": 600}), ("svg", {})):
        fig.savefig(outdir / f"{name}.{ext}", metadata={"Creator": None} if ext != "png" else None, **kw)
