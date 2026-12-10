#!/usr/bin/env python3
"""Figure S5 (v5 redraw, 2026-11-23): species tree with exploratory CAFE5 expansions and contractions.

Same data as figures/supp/figS4_species_tree_cafe: STRIDE-rooted OrthoFinder species tree (branch lengths =
substitutions per site, relative) and the CAFE5 counts replicated in both annotations under k = 1 and k = 3
(cafe_summary.json, key "replicated_in_both_models") on the tef stem, A and B branches.

Drawn with Bio.Phylo coordinates on matplotlib (rectangular phylogram, ladderized as before). Counts only on the
three branches: expansions (+, above the branch) and contractions (-, below). The panel title, scope label and
axis caption moved to outputs/CAPTION_v5.md; a scale bar replaces the x axis.

Run: /home/wyim/miniconda3/envs/jcvi/bin/python figures/v5/supp/figS5_species_tree_cafe/scripts/figS5_species_tree_cafe.py
"""
import json
import sys
from pathlib import Path

import pandas as pd
from matplotlib.collections import LineCollection
from Bio import Phylo

HERE = Path(__file__).resolve().parent
FOLDER = HERE.parent
sys.path.insert(0, str(FOLDER.parents[1]))          # figures/v5
import style_v5 as S  # noqa: E402

INP, OUT = FOLDER / "inputs", FOLDER / "outputs"
NAMES = {"EtefOwnA": ("E. tef", " A (PI-494237)"), "EtefDabbiA": ("E. tef", " A (Dabbi)"),
         "EtefOwnB": ("E. tef", " B (PI-494237)"), "EtefDabbiB": ("E. tef", " B (Dabbi)"),
         "ecu": ("E. curvula", ""), "oth": ("Oropetium thomaeum", ""), "zjn": ("Zoysia japonica", ""),
         "sbi": ("Sorghum bicolor", ""), "sit": ("Setaria italica", ""), "osa": ("Oryza sativa", "")}


def main():
    S.set_theme()
    tree = Phylo.read(INP / "SpeciesTree_rooted_STRIDE.nwk", "newick")
    tree.ladderize(reverse=True)
    rep = json.loads((INP / "cafe_summary.json").read_text())["replicated_in_both_models"]
    depths = tree.depths()
    ys = {t: i for i, t in enumerate(tree.get_terminals())}
    for cl in tree.get_nonterminals(order="postorder"):
        ys[cl] = sum(ys[c] for c in cl.clades) / len(cl.clades)
    parent = {ch: cl for cl in tree.find_clades() for ch in cl.clades}

    fig = S.figure(70)
    ax = fig.add_axes([0.02, 0.04, 0.96, 0.94])
    lw = 0.8
    segs = []                                          # one LineCollection: every branch the same width
    for cl in tree.find_clades():
        for ch in cl.clades:
            segs.append([(depths[cl], ys[ch]), (depths[ch], ys[ch])])
        if cl.clades:
            segs.append([(depths[cl], min(ys[c] for c in cl.clades)), (depths[cl], max(ys[c] for c in cl.clades))])
    ax.add_collection(LineCollection(segs, colors=S.INK, linewidths=lw, capstyle="projecting", snap=False))
    dmax = max(depths.values())
    for t in tree.get_terminals():
        sp, rest = NAMES[t.name]
        txt = ax.text(depths[t] + 0.004, ys[t], sp, va="center", ha="left", style="italic")
        if rest:
            ax.annotate(rest, xy=(1, 0.5), xycoords=txt, va="center", ha="left")

    branches = {"tef_stem": tree.common_ancestor("EtefOwnA", "EtefOwnB"),
                "A_tip": tree.common_ancestor("EtefOwnA", "EtefDabbiA"),
                "B_tip": tree.common_ancestor("EtefOwnB", "EtefDabbiB")}
    sd = []
    for b, node in branches.items():
        x0, x1, y = depths[parent[node]], depths[node], ys[node]
        xm = (x0 + x1) / 2
        gain, loss = rep[f"{b}|expansion"], rep[f"{b}|contraction"]
        ax.text(xm, y - 0.10, f"+{gain}", ha="center", va="bottom", color=S.UP)
        ax.text(xm, y + 0.14, f"−{loss}", ha="center", va="top", color=S.DOWN)
        sd += [{"branch": b, "direction": "expansion", "families": gain},
               {"branch": b, "direction": "contraction", "families": loss}]

    # scale bar: 0.02 substitutions per site
    n = len(tree.get_terminals())
    yb = n - 0.2
    ax.add_collection(LineCollection([[(0, yb), (0.02, yb)]], colors=S.INK, linewidths=lw, capstyle="butt",
                                    snap=False))
    ax.text(0.01, yb + 0.25, "0.02", ha="center", va="top")
    ax.set_xlim(-0.003, dmax * 1.30)
    ax.set_ylim(n + 0.6, -0.7)
    ax.axis("off")
    pd.DataFrame(sd).to_csv(OUT / "source_data_a.tsv", sep="\t", index=False)
    S.save(fig, OUT, "figS5_species_tree_cafe")
    print(sd)


if __name__ == "__main__":
    main()
