# SUPERSEDED (2026-10-05): use scripts/figures/fig7_final.py. Text here (WRKY headline, baseline A excess) is retired — quarantine Q26.1/Q26.2.
#!/usr/bin/env python3
"""Draft Fig. 7: schematic summary. Every element maps to a verified claim ID in manuscript/claim_evidence_map.md
(F4 conserved programme, F2 cross-species correlation, E3 balanced ratio shifts, F5 no subgenome closer to curvula,
B10/B11 Ks order and symmetry). No new data; layout only."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

OUT = Path(__file__).resolve().parents[2] / "analysis" / "figures_draft"


def box(ax, xy, w, h, text, fc, fs=7):
    ax.add_patch(FancyBboxPatch(xy, w, h, boxstyle="round,pad=0.02,rounding_size=0.03", fc=fc, ec="#566573", lw=0.8))
    ax.text(xy[0] + w / 2, xy[1] + h / 2, text, ha="center", va="center", fontsize=fs, wrap=True)


def arrow(ax, a, b, text=None, fs=6):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>", mutation_scale=10, lw=0.9, color="#2c3e50"))
    if text:
        ax.text((a[0] + b[0]) / 2, (a[1] + b[1]) / 2 + 0.025, text, ha="center", fontsize=fs, color="#2c3e50")


def main():
    fig, ax = plt.subplots(figsize=(9, 5.2))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    # left: phylogenetic frame (B10/B11)
    box(ax, (0.03, 0.62), 0.27, 0.33,
        "Genome frame  [B10, B11]\n\nKs modes: A–B 0.075 < tef–curvula 0.109\n< Chloridoideae outgroups 0.29–0.31\n< Sorghum 0.42 < Oryza 0.57\n\nA and B sets equidistant from every\noutgroup; 22,486 A/B pairs,\n13,685 curvula:A:B triplets", "#eaf2f8", fs=6.5)
    # timeline of conserved response (F4, D6)
    box(ax, (0.36, 0.78), 0.28, 0.17, "T2  (stress first detectable)\nconserved UP: PP2C / PPM phosphatases\n(ABA signalling core)  ×10–20 enriched  [F4]", "#fdebd0", fs=6.5)
    box(ax, (0.36, 0.56), 0.28, 0.17, "T3  (severe)\nconserved UP: WRKY, HSF*, MYB, UspA, transporters\n(*HSF harvest-sensitive)\nconserved DOWN: photosynthesis / PSII  ×10  [F4]\ndehydrin +4.6 to +5.6 log2 in all four lines  [D6]", "#f5cba7", fs=6.3)
    arrow(ax, (0.50, 0.78), (0.50, 0.735))
    # cross-species (F2, F3)
    box(ax, (0.70, 0.62), 0.27, 0.33,
        "Conservation with E. curvula  [F2, F3]\n\nT3 triplet log2FC ρ = 0.52–0.67\n(identical for A and B copies)\n\nconserved responses: 284 (T2), 1,901 (T3)\n\nsame-timepoint label ≠ same physiology\n(no RWC / soil-water data)", "#e8f8f5", fs=6.5)
    arrow(ax, (0.64, 0.70), (0.70, 0.75))
    arrow(ax, (0.30, 0.78), (0.36, 0.85))
    # bottom: subgenome layer (E1, E3, F5)
    box(ax, (0.03, 0.08), 0.94, 0.40,
        "Subgenome layer  [E1, E3, E5, E7, F5]\n\n"
        "baseline HEB: 51.5–52.1 % of biased pairs toward A at |dev|≥0.10 (50.3 % with no threshold); atlas definition on our data 49.3–50.3 % B  [E7]\n"
        "drought shifts the A:B ratio of 5,221 (D) / 3,743 (P37) / 2,131 (P55) pairs at T3  →  direction balanced (49.9–50.5 % toward A)\n"
        "curvula-like copy among conserved responses: A in 50–54 %;  447 reproducibly divergent pairs: 235 toward A / 212 toward B; curvula-like A 228 / B 219 (p 0.71)\n\n"
        "⇒ gene-level divergence of homoeologs without subgenome dominance; neither subgenome is the 'ancestral' responder", "#f4f6f7", fs=6.5)
    ax.text(0.5, 0.015, "Draft Fig. 7  Summary model. Not shown or claimed: tolerance ranking of genotypes, phase accuracy of hap1/hap2, causal SV/PAV links.",
            ha="center", fontsize=6.5, style="italic", color="#7b7d7d")
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"fig7_model.{ext}", dpi=200, bbox_inches="tight")
    print("wrote fig7_model")


if __name__ == "__main__":
    main()
