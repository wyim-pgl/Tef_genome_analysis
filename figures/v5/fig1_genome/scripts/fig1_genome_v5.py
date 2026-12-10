#!/usr/bin/env python3
"""Fig. 1 (v5.1, 2026-11-23): A chromosome-scale assembly of PI-494237 resolves subgenomes A and B in two haplotype
assemblies.

a  Circos (pyCirclize 1.10.0): 40 chromosomes as sectors in four sets (hap1 A, hap1 B, hap2 A, hap2 B; SUBHAP
   colours). Tracks outside -> in: chromosome band, gene density, LTR-RT coverage, GC (all 1-Mb bins; gaps and
   satellite arrays are in Fig. S2); inner links = hap1 A-B
   homoeolog synteny blocks built from the jcvi 1:1 homoeolog pairs.
b  QC per subgenome x haplotype (seaborn; SUBHAP colours, thin outlines; BUSCO categories in BUSCO greys).
   Six groups incl. Dabbi A/B (hatched DABBI grey). Merqury QV per subgenome; k-mer completeness for A+B only (Q29.37).
c  Hi-C, curated hap1, 500-kb bins, drawn in the jcvi.assembly.hic heatmap style (log(n+1), white chromosome
   breaks, squares around groups; colormap CMAP_HIC as in Fig. S1) re-implemented with imshow because jcvi.assembly.hic does not
   import (cmmodule missing). Groups = homoeologous pairs (iA + iB).
d  HiFi 21-mer spectrum (organellar k-mers removed), jcvi.assembly.kmer.KmerSpectrum reader, jcvi histogram look.

Every value is read from ../inputs/. Run:
  PYTHONPATH=/mnt/f/scratch/pyenvs/pycirclize_1.10.0 /home/wyim/miniconda3/envs/jcvi/bin/python scripts/fig1_genome_v5.py
"""
import csv
import gzip
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
INP, OUT = ROOT / "inputs", ROOT / "outputs"
sys.path.insert(0, str(ROOT.parent))
import style_v5 as S  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
import seaborn as sns  # noqa: E402
from matplotlib.patches import Patch, Rectangle  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.transforms import blended_transform_factory  # noqa: E402
from pycirclize import Circos  # noqa: E402
import matplotlib  # noqa: E402

matplotlib.rcParams["savefig.bbox"] = None   # pyCirclize sets 'tight' on import, which changes the page size

S.set_theme()
GROUPS = [("hap1", "A"), ("hap1", "B"), ("hap2", "A"), ("hap2", "B")]
CIRCOS_GROUPS = [("hap1", "A"), ("hap1", "B"), ("hap2", "B"), ("hap2", "A")]
GCOL = [S.SUBHAP[(s, h)] for h, s in GROUPS]
GLAB = [f"{h} {s}" for h, s in GROUPS]
OUTL = dict(edgecolor=S.INK, linewidth=0.4)
SD = {}


def read_tsv(name):
    with open(INP / name) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def num(chrom):                       # 'Teff1H10B' / 'h1_10B' -> 10
    s = chrom.split("H")[-1] if "H" in chrom else chrom.split("_")[-1]
    return int(s[:-1])


# --------------------------------------------------------------------------- a
def load_gene_pos(bed_files):
    pos = {}
    for b in bed_files:                                         # inputs > 1 MB are stored gzip -9
        for line in gzip.open(INP / b, "rt"):
            f = line.split("\t")
            pos[f[3]] = (f[0], int(f[1]) / 1e6)
    return pos


def homoeolog_blocks(bed_a, bed_b, pairs_tsv, hap_tag):
    pos = load_gene_pos((bed_a, bed_b))
    pairs = []
    for line in open(INP / pairs_tsv):
        a, b = line.split()[:2]
        if a in pos and b in pos:
            pairs.append((pos[a], pos[b]))
    pairs.sort()
    blocks, cur = [], []

    def flush():
        if len(cur) >= 10:
            bpos = [p[1][1] for p in cur]
            inv = len(cur) > 2 and np.corrcoef([p[0][1] for p in cur], bpos)[0, 1] < 0
            b0, b1 = min(bpos), max(bpos)
            blocks.append({"link_type": f"{hap_tag}_AB", "A_chrom": cur[0][0][0],
                           "A_start": min(p[0][1] for p in cur), "A_end": max(p[0][1] for p in cur),
                           "B_chrom": cur[0][1][0], "B_start": b1 if inv else b0,
                           "B_end": b0 if inv else b1, "n_pairs": len(cur), "inverted": int(inv)})

    for p in pairs:
        if cur and (p[0][0] != cur[-1][0][0] or p[1][0] != cur[-1][1][0]
                    or abs(p[0][1] - cur[-1][0][1]) > 1 or abs(p[1][1] - cur[-1][1][1]) > 1):
            flush()
            cur = []
        cur.append(p)
    flush()
    return pd.DataFrame(blocks), len(pairs)


def hap1_hap2_blocks():
    pos = load_gene_pos(("subgA.bed.gz", "subgB.bed.gz", "hap2_subgA.bed.gz", "hap2_subgB.bed.gz"))
    blocks, cur = [], []

    def flush():
        if len(cur) >= 10:
            p0 = [p[0][1] for p in cur]
            p1 = [p[1][1] for p in cur]
            inv = len(cur) > 2 and np.corrcoef(p0, p1)[0, 1] < 0
            q0, q1 = min(p1), max(p1)
            blocks.append({"link_type": "hap1_hap2", "A_chrom": cur[0][0][0],
                           "A_start": min(p0), "A_end": max(p0), "B_chrom": cur[0][1][0],
                           "B_start": q1 if inv else q0, "B_end": q0 if inv else q1,
                           "n_pairs": len(cur), "inverted": int(inv)})

    for line in gzip.open(INP / "HAP1.HAP2.anchors.gz", "rt"):
        if line.startswith("#"):
            flush()
            cur = []
            continue
        f = line.split()
        if len(f) >= 2 and f[0] in pos and f[1] in pos:
            cur.append((pos[f[0]], pos[f[1]]))
    flush()
    return pd.DataFrame(blocks), sum(b["n_pairs"] for b in blocks)


def panel_a(ax):
    bins = pd.read_csv(INP / "circos_bins_1Mb.tsv", sep="\t")
    pc = {r["original_id"].split("_")[-1]: r for r in read_tsv("per_chromosome.tsv")
          if r["assembly"] in ("PI494237_hap1", "PI494237_hap2")}
    length = bins.groupby("chrom").end0.max() / 1e6
    for c, r in pc.items():                       # bins cover each chromosome exactly
        assert abs(length[c] * 1e6 - int(r["length_bp"])) < 1, c
    # Alternate 1..10 vs 10..1 across opposite quadrants so A-B and hap1-hap2 ribbons arch cleanly without a central hub tangle
    order = []
    for h, s in CIRCOS_GROUPS:
        nums = range(10, 0, -1) if (h, s) in (("hap1", "B"), ("hap2", "A")) else range(1, 11)
        order.extend(f"Teff{h[-1]}H{i}{s}" for i in nums)
    sectors = {c: length[c] for c in order}
    space = []
    for k in range(len(order) - 1):
        space.append(3.2 if (k + 1) % 10 == 0 else 0.7)
    circos = Circos(sectors, start=7, end=353, space=space, endspace=False)   # 14-degree top gap: track key
    gmax = bins.genes.max()
    gc_lo, gc_hi = np.percentile(bins.gc_frac[bins.acgt_bp > 5e5], [0.5, 99.5])
    R = dict(band=(92, 96), gene=(79, 90), ltr=(66, 77), gc=(53, 64))
    for sec in circos.sectors:
        c = sec.name
        hap = "hap1" if c[4] == "1" else "hap2"
        sub = c[-1]
        col = S.SUBHAP[(sub, hap)]
        b = bins[bins.chrom == c]
        x = ((b.start0 + b.end0) / 2 / 1e6).values
        band = sec.add_track(R["band"])
        band.axis(fc=col, ec=S.INK, lw=0.3)
        sec.text(str(num(c)), r=101.0, size=S.FS, adjust_rotation=False, ha="center", va="center")
        tg = sec.add_track(R["gene"])
        tg.axis(fc="none", ec=S.LIGHT, lw=0.3)
        tg.bar(x, b.genes.values, width=1.0, vmin=0, vmax=gmax, color=col, lw=0)
        tl = sec.add_track(R["ltr"])
        tl.axis(fc="none", ec=S.LIGHT, lw=0.3)
        tl.fill_between(x, b.ltr_frac.values, vmin=0, vmax=1, color=S.GREY, lw=0)
        tc = sec.add_track(R["gc"])
        tc.axis(fc="none", ec=S.LIGHT, lw=0.3)
        tc.line(x, np.clip(b.gc_frac.values, gc_lo, gc_hi), vmin=gc_lo, vmax=gc_hi, color=S.INK, lw=0.5)

    bl_h1, n_h1 = homoeolog_blocks("subgA.bed.gz", "subgB.bed.gz", "AB_homoeolog_pairs.tsv", "hap1")
    bl_h2, n_h2 = homoeolog_blocks("hap2_subgA.bed.gz", "hap2_subgB.bed.gz", "hap2_AB_homoeolog_pairs.tsv", "hap2")
    bl_h12, n_h12 = hap1_hap2_blocks()

    for _, bl in bl_h12.iterrows():
        circos.link((bl.A_chrom, bl.A_start, bl.A_end), (bl.B_chrom, bl.B_start, bl.B_end), r1=50, r2=50,
                    color=S.GREY, alpha=0.25, lw=0)
    for _, bl in bl_h1.iterrows():
        circos.link((bl.A_chrom, bl.A_start, bl.A_end), (bl.B_chrom, bl.B_start, bl.B_end), r1=50, r2=50,
                    color=S.SUB_A, alpha=0.36, lw=0)
    for _, bl in bl_h2.iterrows():
        circos.link((bl.A_chrom, bl.A_start, bl.A_end), (bl.B_chrom, bl.B_start, bl.B_end), r1=50, r2=50,
                    color=S.SUB_B, alpha=0.36, lw=0)

    # Outer group arc bars and crisp unclipped group labels for all four subgenome x haplotype quadrants
    for gi, (h, s) in enumerate(CIRCOS_GROUPS):
        secs = order[gi * 10:(gi + 1) * 10]
        d0 = circos.get_sector(secs[0]).deg_lim[0]
        d1 = circos.get_sector(secs[-1]).deg_lim[1]
        circos.line(r=108.5, deg_lim=(d0, d1), color=S.SUBHAP[(s, h)], lw=2.2)
        circos.text(f"{h} {s}", r=116.5, deg=(d0 + d1) / 2, size=S.FS, fontweight="bold",
                    color=S.INK, adjust_rotation=True)
    for key, lab in (("gene", "Genes"), ("ltr", "LTR-RT"), ("gc", "GC")):
        circos.text(lab, r=sum(R[key]) / 2, deg=0, size=S.FS, ha="center", va="center")
    circos.plotfig(ax=ax)
    ax.set_rlim(0, 125)
    # Compact ribbon key at lower-left outside ring
    link_h = [Patch(fc=S.SUB_A, alpha=0.55, ec="none", label="hap1 A–B"),
              Patch(fc=S.SUB_B, alpha=0.55, ec="none", label="hap2 A–B"),
              Patch(fc=S.GREY, alpha=0.45, ec="none", label="hap1 ↔ hap2")]
    ax.legend(handles=link_h, loc="lower left", bbox_to_anchor=(0.015, -0.04), frameon=False,
              borderaxespad=0, handlelength=1.1, handletextpad=0.35, labelspacing=0.18)

    all_blocks = pd.concat([bl_h1, bl_h2, bl_h12], ignore_index=True)
    SD["a_bins"] = bins
    SD["a_links"] = all_blocks
    SD["a_scales"] = {"genes_per_Mb_max": int(gmax), "gc_lo": gc_lo, "gc_hi": gc_hi,
                      "n_pairs_hap1_AB": n_h1, "n_blocks_hap1_AB": len(bl_h1),
                      "n_pairs_hap2_AB": n_h2, "n_blocks_hap2_AB": len(bl_h2),
                      "n_pairs_hap1_hap2": n_h12, "n_blocks_hap1_hap2": len(bl_h12)}
    return SD["a_scales"]


# --------------------------------------------------------------------------- b
B_GROUPS = GROUPS + [("Dabbi", "A"), ("Dabbi", "B")]
B_LAB = [f"{h} {s}" for h, s in B_GROUPS]
X6 = [0, 1, 2.5, 3.5, 5, 6]                       # three pairs (hap1, hap2, Dabbi), gap between pairs


def bstyle(i):
    """Bar style for group i: PI-494237 = SUBHAP fill + thin dark outline; Dabbi = DABBI grey, SUB_A/SUB_B edge."""
    h, s = B_GROUPS[i]
    if h == "Dabbi":
        return dict(color=S.DABBI, edgecolor=S.SUB_A if s == "A" else S.SUB_B, linewidth=0.8, hatch="////")
    return dict(color=S.SUBHAP[(s, h)], **OUTL)


def qc_rows():
    qc = {(r["haplotype"].lower(), r["subgenome"]): r for r in read_tsv("qc_by_subgenome_haplotype.tsv")}
    return [qc.get((h.lower(), s)) for h, s in B_GROUPS]          # None = row not delivered yet (Dabbi pending)


def value(row, col, scale=1.0):
    if row is None:
        return "pending"
    v = row.get(col, "")
    if v in ("", "NA", "nan", "n.a.", None):
        return "n.a."
    return float(v) * scale


def xgroups(ax):
    ax.set_xticks(X6, ["A", "B"] * 3)
    ax.set_xlabel("")
    ax.set_xlim(-0.7, 6.7)
    tr = blended_transform_factory(ax.transData, ax.transAxes)
    for x, h in ((0.5, "hap1"), (2.95, "hap2"), (5.6, "Dabbi")):
        ax.text(x, -0.2, h, transform=tr, ha="center", va="top")
    ax.tick_params(axis="x", length=0, pad=2)


def bar6(ax, vals, ylab, ylim=None, dots=False):
    """vals: list of 6 numbers or 'n.a.' / 'pending'. Missing values get a mark, never a zero bar.
    dots=True: outlined lollipop markers instead of bars (for truncated axes, which bars would exaggerate)."""
    for i, v in enumerate(vals):
        if isinstance(v, float):
            if dots:
                st = bstyle(i)
                ax.plot(X6[i], v, "o", ms=5, mfc=st["color"], mec=st["edgecolor"], mew=0.6, zorder=3)
            else:
                ax.bar(X6[i], v, width=0.8, **bstyle(i))
    ax.set_ylabel(ylab)
    if ylim:
        ax.set_ylim(*ylim)
    else:
        ax.set_ylim(0, max(v for v in vals if isinstance(v, float)) * 1.12)
    ax.margins(y=0)
    tr = blended_transform_factory(ax.transData, ax.transAxes)
    for i, v in enumerate(vals):
        if not isinstance(v, float):
            ax.text(X6[i], 0.03, v, transform=tr, rotation=90, ha="center", va="bottom", color=S.GREY)
    xgroups(ax)


def pending(ax, title):
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(True)
        sp.set_linestyle((0, (2, 2)))
        sp.set_linewidth(0.6)
        sp.set_color(S.GREY)
    ax.text(0.5, 0.5, "per subgenome:\npending", transform=ax.transAxes, ha="center", va="center", color=S.GREY)
    ax.set_title(title, loc="center", pad=3)


def panel_b(ax):
    rows = qc_rows()
    rec = []
    a = ax["busco"]
    cats = [("S", "BUSCO_S_n", "Complete, single"), ("D", "BUSCO_D_n", "Complete, duplicated"),
            ("F", "BUSCO_F_n", "Fragmented"), ("M", "BUSCO_M_n", "Missing")]
    for i, r in enumerate(rows):
        cnt = [value(r, col) for _, col, _ in cats]                  # percentages from counts (n = sum)
        vals = [100 * c / sum(cnt) for c in cnt] if all(isinstance(c, float) for c in cnt) else cnt
        if isinstance(cnt[0], float):
            rec.append({"metric": "BUSCO n (S+D+F+M)", "group": B_LAB[i], "value": sum(cnt)})
            rec.append({"metric": "BUSCO complete n (S+D)", "group": B_LAB[i], "value": cnt[0] + cnt[1]})
        if not all(isinstance(v, float) for v in vals):
            a.text(2, i, vals[0] if isinstance(vals[0], str) else "n.a.", va="center", ha="left", color=S.GREY)
            continue
        left = 0.0
        for (k, _, lab), v in zip(cats, vals):
            a.barh(i, v, left=left, color=S.BUSCO[k], height=0.66, linewidth=0, label=lab if i == 0 else None)
            left += v
            rec.append({"metric": f"BUSCO {lab} (%)", "group": B_LAB[i], "value": v})
        a.barh(i, 100.0, left=0.0, facecolor="none", height=0.66, **OUTL)
    a.set_yticks(range(6), B_LAB)
    for i in range(6):                            # colour key next to each row label
        a.add_patch(Rectangle((-0.04, i - 0.3), 0.028, 0.6,
                              transform=blended_transform_factory(a.transAxes, a.transData),
                              clip_on=False, **{k: v for k, v in bstyle(i).items() if k != "color"},
                              fc=bstyle(i)["color"]))
    a.tick_params(axis="y", length=0, pad=11)
    a.set_ylim(5.6, -0.6)
    a.set_xlim(90, 100)
    a.set_xticks([90, 92, 94, 96, 98, 100])
    a.set_xlabel("BUSCO genes (%, 90–100)")
    leg_h = [Patch(facecolor=S.BUSCO[k], label=lab, **OUTL) for k, _, lab in cats]
    a.legend(handles=leg_h, ncol=2, loc="lower left", bbox_to_anchor=(0, 1.0), handlelength=1.0, columnspacing=0.8,
             borderaxespad=0.2)
    # Merqury QV per subgenome (Dabbi: no raw reads deposited -> NA -> "n.a." mark)
    qv = [value(r, "merqury_QV") for r in rows]
    fv = [x for x in qv if isinstance(x, float)]
    bar6(ax["qv"], qv, "Merqury QV", (min(fv) - 2, max(fv) + 1), dots=True)
    rec += [{"metric": "Merqury QV (per subgenome)", "group": g, "value": x} for g, x in zip(B_LAB, qv)]
    # k-mer completeness: share of ALL solid HiFi k-mers found in the set, so only A+B per haplotype is meaningful
    mq = {(r["haplotype"], r["subgenome"]): r for r in read_tsv("merqury_by_subgenome.tsv")}
    a = ax["comp"]
    comp = [float(mq[(h, "A+B")]["kmer_completeness_pct"]) for h in ("hap1", "hap2")]
    for x, v, h in zip((0, 1), comp, ("hap1", "hap2")):         # dots: the axis is truncated at 95 %
        a.plot(x, v, "o", ms=5, mfc=S.HAP[h], mec=S.INK, mew=0.6, zorder=3)
    a.text(2, 0.03, "n.a.", transform=blended_transform_factory(a.transData, a.transAxes), rotation=90,
           ha="center", va="bottom", color=S.GREY)
    a.set_xticks([0, 1, 2], ["hap1", "hap2", "Dabbi"], rotation=90)
    a.tick_params(axis="x", length=0, pad=2)
    a.set_xlim(-0.6, 2.6)
    a.set_ylim(95, 100)
    a.set_ylabel("Completeness, A+B (%)")
    rec += [{"metric": "Merqury k-mer completeness, A+B chromosomes (%)", "group": h, "value": v}
            for h, v in zip(("hap1", "hap2"), comp)]
    rec.append({"metric": "Merqury k-mer completeness, A+B chromosomes (%)", "group": "Dabbi", "value": "n.a."})
    lai = [value(r, "LAI_mono") for r in rows]
    panels = [("telo", "telomere_ends_positive_primary", 1, "Telomere ends (of 20)", (0, 20)),
              ("n50", "gap_delimited_segment_N50_bp", 1e-6, "Contig N50 (Mb)", None),
              ("len", "total_length_bp", 1e-6, "Length (Mb)", None),
              ("gaps", "gap_runs_n", 1, "Gaps (N runs)", None)]
    bar6(ax["lai"], lai, "LAI")
    rec += [{"metric": "LAI (per subgenome)", "group": g, "value": v} for g, v in zip(B_LAB, lai)]
    for key, col, sc, lab, lim in panels:
        v = [value(r, col, sc) for r in rows]
        bar6(ax[key], v, lab, lim)
        rec += [{"metric": lab, "group": g, "value": x} for g, x in zip(B_LAB, v)]
    # genes and LTR-RT coverage per set (hap1/hap2 from the circos bins; Dabbi from its gene BED and the same
    # LAI-pipeline RepeatMasker run)
    bins = pd.read_csv(INP / "circos_bins_1Mb.tsv", sep="\t")
    bins["sub"] = bins.chrom.str[-1]
    g = bins.groupby(["hap", "sub"]).agg(genes=("genes", "sum"), ltr=("ltr_bp", "sum"), acgt=("acgt_bp", "sum"))
    db_genes = pd.read_csv(INP / "dabbi.bed.gz", sep="\t", header=None)[0].astype(str).str[-1].value_counts()
    dl = pd.read_csv(INP / "dabbi_ltr_by_chrom.tsv", sep="\t")
    dl["sub"] = dl.chrom.str[-1]
    dls = dl.groupby("sub")[["ltr_bp", "acgt_bp"]].sum()
    pts = []
    for i, (h, sg) in enumerate(B_GROUPS):
        if h == "Dabbi":
            pts.append((int(db_genes[sg]), 100 * dls.loc[sg, "ltr_bp"] / dls.loc[sg, "acgt_bp"]))
        else:
            r = g.loc[(h, sg)]
            pts.append((int(r.genes), 100 * r.ltr / r.acgt))
    a = ax["glt"]
    for i, (ng, lp) in enumerate(pts):
        st = bstyle(i)
        a.plot(ng / 1000, lp, "s" if B_GROUPS[i][0] == "Dabbi" else "o", ms=5, mfc=st["color"],
               mec=st["edgecolor"], mew=0.8 if B_GROUPS[i][0] == "Dabbi" else 0.6)
        rec += [{"metric": "genes on the ten chromosomes", "group": B_LAB[i], "value": ng},
                {"metric": "LTR-RT coverage (% of ACGT bp)", "group": B_LAB[i], "value": round(lp, 3)}]
    a.set_xlabel("Genes (×1,000)")
    a.set_ylabel("LTR-RT (%)")
    a.set_xlim(29, 36)
    a.set_ylim(17, 24)
    shape_h = [Line2D([], [], marker="o", ls="", ms=4.5, mfc="white", mec=S.INK, mew=0.6, label="P37"),
               Line2D([], [], marker="s", ls="", ms=4.5, mfc=S.DABBI, mec=S.INK, mew=0.8, label="Dabbi")]
    a.legend(handles=shape_h, loc="lower right", frameon=False, borderaxespad=0.3,
             handletextpad=0.2, labelspacing=0.15, fontsize=S.FS)
    SD["b"] = pd.DataFrame(rec)


# --------------------------------------------------------------------------- c
def panel_c(ax, cax):
    bins = read_tsv("bins_v2.tsv")
    qc = json.loads((INP / "qc.json").read_text())
    n = len(bins)
    c = pd.read_csv(INP / "contacts_500kb_v2.tsv.gz", sep="\t")
    m = np.zeros((n, n))
    np.add.at(m, (c.bin1.values, c.bin2.values), c.pairs.values)
    off = c.bin1.values != c.bin2.values
    np.add.at(m, (c.bin2.values[off], c.bin1.values[off]), c.pairs.values[off])
    assert int(c.pairs.sum()) == qc["counts"]["v2_unique_matrix_pairs"]
    B = np.log1p(m)
    im = ax.imshow(B, cmap=S.CMAP_HIC, vmin=0, vmax=float(B.max()), interpolation="nearest")
    seqs = list(dict.fromkeys(r["seqid"] for r in bins))
    start = {s: min(int(r["bin"]) for r in bins if r["seqid"] == s) for s in seqs}
    end = {s: max(int(r["bin"]) for r in bins if r["seqid"] == s) + 1 for s in seqs}
    for s in seqs[1:]:                                              # light chromosome dividers
        ax.axhline(start[s] - 0.5, color="white", lw=0.22, alpha=0.55)
        ax.axvline(start[s] - 0.5, color="white", lw=0.22, alpha=0.55)
    for s in seqs:                                                  # clean 1A..10A on both axes (no 10A/9B/10B collision)
        mid = (start[s] + end[s] - 1) / 2
        lab = s.replace("Teff1H", "")
        is_b = s.endswith("B")
        if not is_b:
            ax.text(mid, n + n * 0.025, lab, ha="center", va="top", rotation=90)
            ax.text(-n * 0.048, mid, lab, ha="right", va="center")
        col = S.SUB_B if is_b else S.SUB_A
        ax.add_patch(Rectangle((start[s] - 0.5, -n * 0.036), end[s] - start[s], n * 0.024, fc=col, ec="none",
                               clip_on=False))
        ax.add_patch(Rectangle((-n * 0.036, start[s] - 0.5), n * 0.024, end[s] - start[s], fc=col, ec="none",
                               clip_on=False))
    mids = [(start[s] + end[s] - 1) / 2 for s in seqs]
    ax.set_xlim(-0.5, n - 0.5)
    ax.set_ylim(n - 0.5, -0.5)
    ax.set_xticks(mids)
    ax.set_xticklabels([])
    ax.set_yticks(mids)
    ax.set_yticklabels([])
    ax.tick_params(length=1.5, width=0.4, pad=0)
    for sp in ax.spines.values():
        sp.set_visible(True)
        sp.set_linewidth(0.5)
    cb = plt.colorbar(im, cax=cax)
    cb.set_label("ln(read pairs + 1)")
    cb.outline.set_linewidth(0.4)
    iu = np.triu_indices(n)
    keep = m[iu] > 0
    SD["c"] = pd.DataFrame({"bin1": iu[0][keep], "bin2": iu[1][keep], "pairs": m[iu][keep].astype(int)})
    return {"total_pairs": int(c.pairs.sum()), "ln_min": 0.0, "ln_max": round(float(B.max()), 3)}


# --------------------------------------------------------------------------- d
def panel_d(ax):
    curves = pd.read_csv(INP / "gs_p4_curves.tsv", sep="\t")
    st = pd.read_csv(INP / "gs_p4_stats.tsv", sep="\t").iloc[0]
    xlim = min(float(st["x_limit_orig"]), 56.0)
    ylim = float(st["y_limit_orig"]) / 1e6
    d = curves[curves["coverage"] <= int(np.ceil(xlim))].copy()
    x = d["coverage"].to_numpy()
    obs = d["observed"].to_numpy() / 1e6
    full = d["full_model"].to_numpy() / 1e6
    uniq = d["unique_seq"].to_numpy() / 1e6
    err = d["errors"].to_numpy() / 1e6

    # Clean journal style for GenomeScope 2.0 tetraploid model (p=4, k=21, -l 9) using muted v5 palette tokens
    ax.set_facecolor("white")
    ax.vlines(x, 0, obs, color=S.SUB_A2, lw=1.5, zorder=1)
    kcov = float(st["akcov"])
    for mult in range(1, int(st["p"]) + 1):
        ax.axvline(kcov * mult, color=S.GREY, ls=(0, (3, 2)), lw=0.6, zorder=2)
    ax.plot(x, uniq, color=S.GENOTYPE["D"], lw=1.4, zorder=3)
    ax.plot(x, full, color=S.INK, lw=1.2, zorder=4)
    err_mask = np.isfinite(err)
    ax.plot(x[err_mask], np.minimum(err[err_mask], ylim), color=S.SUB_B, lw=1.2, zorder=5)

    ax.set_xlim(0, xlim)
    ax.set_ylim(0, ylim)
    ax.set_xlabel("Coverage")
    ax.set_ylabel("Frequency (millions)")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    len_1c = float(st["atotal_len"]) * 2 / 1e6
    aabb = float(st["ab_or_aabb_pct"])
    ax.set_title(
        f"GenomeScope 2.0 (p = {int(st['p'])}, k = {int(st['k'])})\n"
        f"1C = {len_1c:.1f} Mb · aabb {aabb:.1f}%",
        loc="left", fontsize=S.FS, pad=3,
    )
    handles = [
        Line2D([], [], color=S.SUB_A2, lw=1.8, label="Observed"),
        Line2D([], [], color=S.INK, lw=1.2, label="Full model"),
        Line2D([], [], color=S.GENOTYPE["D"], lw=1.4, label="Unique seq."),
        Line2D([], [], color=S.SUB_B, lw=1.2, label="Errors"),
        Line2D([], [], color=S.GREY, ls=(0, (3, 2)), lw=0.6, label="1×–4× peaks"),
    ]
    ax.legend(handles=handles, loc="upper right", frameon=False,
              handlelength=1.3, handletextpad=0.4, labelspacing=0.22,
              borderaxespad=0.2, fontsize=S.FS)
    SD["d"] = d
    return {"p": int(st["p"]), "k": int(st["k"]), "akcov": round(kcov, 3),
            "monoploid_len_Mb": round(float(st["atotal_len"]) / 1e6, 2),
            "len_1c_Mb": round(len_1c, 2),
            "len_1c_range_Mb": (round(float(st["len_lo"]) * 2 / 1e6, 1), round(float(st["len_hi"]) * 2 / 1e6, 1)),
            "aabb_pct": round(aabb, 2),
            "uniq_pct": round(float(st["uniq_pct"]), 1), "error_pct": round(float(st["error_pct"]), 3)}


def check_pdf_size(pdf, w_mm, h_mm):
    import re
    box = re.search(rb"/MediaBox\s*\[\s*0\s+0\s+([\d.]+)\s+([\d.]+)\s*\]", pdf.read_bytes())
    w, h = (float(v) / 72 * 25.4 for v in box.groups())
    assert abs(w - w_mm) < 0.05 and abs(h - h_mm) < 0.05, f"PDF page {w:.2f} x {h:.2f} mm, expected {w_mm} x {h_mm}"
    print(f"PDF page {w:.2f} x {h:.2f} mm")


def main():
    OUT.mkdir(exist_ok=True)
    H = 222
    fig = S.figure(H)
    f = lambda x, y, w, h, **kw: fig.add_axes([x / 180, 1 - (y + h) / H, w / 180, h / H], **kw)  # noqa: E731
    ax_a = f(0, 4, 110, 110, projection="polar")
    sa = panel_a(ax_a)
    ax_c = f(117.5, 5, 48, 48)
    cax = f(167.5, 11, 2.0, 36)
    sc = panel_c(ax_c, cax)
    ax_d = f(123, 77, 54, 41)
    sd = panel_d(ax_d)
    ax = {"busco": f(24, 143, 44, 30), "qv": f(82, 147, 27, 24), "comp": f(124, 147, 19, 24),
          "telo": f(156, 147, 22, 24),
          "lai": f(12, 188, 24, 24), "n50": f(48, 188, 24, 24), "len": f(84, 188, 24, 24),
          "gaps": f(120, 188, 24, 24), "glt": f(156, 188, 22, 24)}
    panel_b(ax)
    fig.text(2 / 180, 1 - 4 / H, "a", fontsize=S.FS + 1, fontweight="bold", va="top")
    fig.text(2 / 180, 1 - 133 / H, "b", fontsize=S.FS + 1, fontweight="bold", va="top")
    fig.text(107.0 / 180, 1 - 4 / H, "c", fontsize=S.FS + 1, fontweight="bold", va="top")
    fig.text(112 / 180, 1 - 69 / H, "d", fontsize=S.FS + 1, fontweight="bold", va="top")
    fig.set_size_inches(180 * S.MM, H * S.MM)    # pyCirclize's plotfig resizes the figure; restore 180 mm
    S.save(fig, OUT, "fig1_genome_v5")
    check_pdf_size(OUT / "fig1_genome_v5.pdf", 180, H)
    SD["a_bins"].to_csv(OUT / "source_data_a_bins.tsv", sep="\t", index=False)
    SD["a_links"].to_csv(OUT / "source_data_a_links.tsv", sep="\t", index=False)
    SD["b"].to_csv(OUT / "source_data_b.tsv", sep="\t", index=False)
    SD["c"].to_csv(OUT / "source_data_c.tsv.gz", sep="\t", index=False)
    SD["d"].to_csv(OUT / "source_data_d.tsv", sep="\t", index=False)
    print(sa, sc, sd)


if __name__ == "__main__":
    main()
