#!/usr/bin/env python3
"""Draft Fig. 1 (genome resource) and Fig. 3 (design and T0 harvest artefact) from verified local files.

Fig. 1: a chromosome lengths hap1 vs Dabbi (analysis/genome_comparison/figures/chromosome_length_plot_data.tsv);
        b QC table (BUSCO genome-mode, QV, k-mer completeness; verified values from parent_verification/TableS files);
        c Hi-C pilot contact map image (analysis/genome_publication/hic_qc/collected/qc/contacts_500kb.png).
Fig. 3: a clock-gene drought-control log2FC per genotype x timepoint, genes ordered by circadian phase
        (analysis/clock_phase/clock_panel_lfc.csv), with Spearman rho(phase, LFC) per cell;
        b curvula clock genes at T0 (analysis/ecurv/report.txt values are quoted in the caption, not re-derived here).
"""
import csv
import json
import re
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.image as mpimg
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "analysis" / "figures_draft"
OUT.mkdir(exist_ok=True)


def fig1():
    rows = [r for r in csv.DictReader(open(ROOT / "analysis/genome_comparison/figures/chromosome_length_plot_data.tsv"), delimiter="\t") if r["haplotype"] == "hap1"]
    rows.sort(key=lambda r: (int(re.match(r"(\d+)", r["chromosome"]).group(1)), r["chromosome"][-1]))
    busco = json.loads((ROOT / "analysis/genome_publication/genome_busco/parent_verification.json").read_text())
    hic = json.loads((ROOT / "analysis/genome_publication/hic_qc/parent_verification.json").read_text())
    qv = {r["assembly"]: r for r in csv.DictReader(open(ROOT / "analysis/genome_comparison/TableS_own_read_QC.tsv"), delimiter="\t")}
    fig = plt.figure(figsize=(11, 7.5))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.1, 1], height_ratios=[1, 1.15], wspace=0.25, hspace=0.35)
    ax = fig.add_subplot(gs[0, 0])
    x = np.arange(len(rows))
    ax.bar(x - 0.2, [int(r["own_bp"]) / 1e6 for r in rows], 0.4, color="#1b4f72", label="PI-494237 hap1")
    ax.bar(x + 0.2, [int(r["dabbi_bp"]) / 1e6 for r in rows], 0.4, color="#aab7b8", label="Dabbi (Salk_teff_dabbi_3.0)")
    ax.set_xticks(x)
    ax.set_xticklabels([r["chromosome"] for r in rows], fontsize=7)
    ax.set_ylabel("chromosome length (Mb)", fontsize=8)
    ax.legend(fontsize=7, frameon=False)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(axis="y", labelsize=7)
    ax.set_title("a  Chromosome lengths, hap1 vs Dabbi (A+B sets)", fontsize=8, loc="left")
    # b QC table
    ax = fig.add_subplot(gs[0, 1])
    ax.axis("off")
    o = busco["assemblies"]["own_hap1_full"]["recounted_percent"]
    d = busco["assemblies"]["Dabbi_full"]["recounted_percent"]
    hc = hic["identities"]
    cells = [
        ["Metric", "hap1", "hap2", "Dabbi"],
        ["Span (Mb) / sequences", "581.75 / 533", "559.72 / 201", "—"],
        ["Precursor contig N50 (Mb)", "9.93", "9.89", "—"],
        ["BUSCO genome mode, C (S / D) %", f"{o['C']} ({o['S']} / {o['D']})", "not run", f"{d['C']} ({d['S']} / {d['D']})"],
        ["Merqury QV (same HiFi)", qv["HAP1"]["QV"][:5], qv["HAP2"]["QV"][:5], "—"],
        ["Trusted k-mer completeness %", qv["HAP1"]["trusted_kmer_completeness_percent"][:5], qv["HAP2"]["trusted_kmer_completeness_percent"][:5], "—"],
        ["Gene models (source annotation)", "65,658", "64,657", "66,287 (chr)"],
        ["Hi-C pilot pairs in matrix (cis / trans)", f"{hc['matrix = cis + trans']['lhs']:,}\n({hic['rates']['trans_fraction_of_matrix']:.0%} trans)", "—", "—"],
    ]
    t = ax.table(cellText=cells, loc="center", cellLoc="left", colLoc="left", colWidths=[0.46, 0.2, 0.17, 0.2])
    t.auto_set_font_size(False)
    t.set_fontsize(6)
    t.scale(1, 1.5)
    for (i, j), c in t.get_celld().items():
        c.set_edgecolor("#d5d8dc")
        if i == 0:
            c.set_text_props(weight="bold")
    ax.set_title("b  Assembly and annotation QC (verified values; hap1/hap2 are assembly outputs, not subgenomes)", fontsize=8, loc="left")
    # c Hi-C map
    ax = fig.add_subplot(gs[1, :])
    img = mpimg.imread(ROOT / "analysis/genome_publication/hic_qc/collected/qc/contacts_500kb.png")
    ax.imshow(img)
    ax.axis("off")
    ax.set_title("c  Hi-C pilot (1% of pairs, 500 kb bins, unbalanced log1p counts) on hap1: twenty contiguous chromosome blocks; "
                 "not a phasing or inversion assay", fontsize=8, loc="left")
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"fig1_genome.{ext}", dpi=200, bbox_inches="tight")


def fig3():
    rows = list(csv.DictReader(open(ROOT / "analysis/clock_phase/clock_panel_lfc.csv")))
    genos = ["D", "P37", "P55"]
    times = ["T0", "T1", "T2", "T3"]
    names = []
    for r in sorted(rows, key=lambda r: int(r["phase_rank"])):
        if r["name"] not in names:
            names.append(r["name"])
    # mean LFC over the two homoeologs per (genotype, time, name)
    acc = defaultdict(list)
    rho = {}
    for r in rows:
        try:
            acc[(r["genotype"], r["time"], r["name"])].append(float(r["lfc"]))
        except ValueError:
            pass  # NA: homoeolog not tested; the other copy still contributes
        try:
            rho[(r["genotype"], r["time"])] = (float(r["rho_phase"]), float(r["p_phase"]))
        except ValueError:
            rho.setdefault((r["genotype"], r["time"]), (float("nan"), float("nan")))
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.6), sharey=True)
    vmax = 7
    for ax, g in zip(axes, genos):
        m = np.array([[np.mean(acc[(g, t, n)]) if acc[(g, t, n)] else np.nan for n in names] for t in times])
        im = ax.imshow(m, cmap="RdBu_r", vmin=-vmax, vmax=vmax, aspect="auto")
        ax.set_xticks(range(len(names)))
        ax.set_xticklabels(names, rotation=90, fontsize=6)
        ax.set_yticks(range(4))
        ax.set_yticklabels([f"{t}  ρ={rho[(g,t)][0]:+.2f}" for t in times], fontsize=7)
        ax.set_title(g, fontsize=9)
        ax.set_xlabel("clock genes ordered by phase (dawn → dusk)", fontsize=7)
    cb = fig.colorbar(im, ax=axes, fraction=0.02, pad=0.02)
    cb.set_label("drought − control log2FC (mean of A and B homoeologs)", fontsize=7)
    cb.ax.tick_params(labelsize=6)
    fig.suptitle("Fig. 3 draft  T0 control samples carry a dawn-phase clock state (CCA1/LHY high, LUX/TOC1 low): "
                 "phase–LFC ρ ≈ +0.85 to +0.89 at T0 only; same pattern in E. curvula T0 (caption)", fontsize=8)
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"fig3_clock_artefact.{ext}", dpi=200, bbox_inches="tight")


def main():
    fig1()
    fig3()
    print("wrote fig1_genome and fig3_clock_artefact")


if __name__ == "__main__":
    main()
