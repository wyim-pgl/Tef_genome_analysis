#!/usr/bin/env python3
"""Draft panel: OrthoFinder STRIDE-rooted species tree (branch lengths = substitutions
per site from the concatenated MSA, relative only) with CAFE5 calls replicated in own
and Dabbi under both k=1 and k=3 (two-step, error model, max-min<70 gate) on the
tef stem, A and B branches.
Usage: plot_tree_cafe.py <SpeciesTree_rooted.txt> <cafe_summary.json> <out_prefix>
"""
import json
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from Bio import Phylo

NAMES = {"EtefOwnA": "E. tef A (PI-494237)", "EtefDabbiA": "E. tef A (Dabbi)",
         "EtefOwnB": "E. tef B (PI-494237)", "EtefDabbiB": "E. tef B (Dabbi)",
         "ecu": "E. curvula", "oth": "Oropetium thomaeum", "zjn": "Zoysia japonica",
         "sbi": "Sorghum bicolor", "sit": "Setaria italica", "osa": "Oryza sativa"}
tree_p, summ_p, out = sys.argv[1:4]
tree = Phylo.read(tree_p, "newick")
tree.ladderize(reverse=True)
s = json.load(open(summ_p))["replicated_in_both_models"]
get = lambda b, d: s.get(f"{b}|{d}", 0)

fig, ax = plt.subplots(figsize=(7.2, 4.2))
depths = tree.depths()
ys, i = {}, 0
for t in tree.get_terminals():
    ys[t] = i
    i += 1
for cl in tree.get_nonterminals(order="postorder"):
    ys[cl] = sum(ys[c] for c in cl.clades) / len(cl.clades)
for cl in tree.find_clades():
    for ch in cl.clades:
        ax.plot([depths[cl], depths[ch]], [ys[ch], ys[ch]], color="#333", lw=1.4)
    if cl.clades:
        ax.plot([depths[cl]] * 2, [min(ys[c] for c in cl.clades), max(ys[c] for c in cl.clades)], color="#333", lw=1.4)
for t in tree.get_terminals():
    ax.text(depths[t] + 0.004, ys[t], NAMES.get(t.name, t.name), va="center", fontsize=8,
            style="italic" if not t.name.startswith("Etef") else "normal")


def mrca(*names):
    return tree.common_ancestor(*names)


lab = {"tef_stem": mrca("EtefOwnA", "EtefOwnB"), "A_tip": mrca("EtefOwnA", "EtefDabbiA"),
       "B_tip": mrca("EtefOwnB", "EtefDabbiB")}
offset = {"tef_stem": -0.32, "A_tip": -0.32, "B_tip": 0.42}
for b, node in lab.items():
    ax.text(depths[node] - 0.0015, ys[node] + offset[b],
            f"{b.replace('_tip', '').replace('tef_stem', 'tef stem')}: +{get(b, 'expansion')} / \u2212{get(b, 'contraction')}",
            ha="right", va="center", fontsize=7, color="#b2182b",
            bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="#b2182b", lw=0.5))
ax.set_yticks([])
for sp in ("left", "top", "right"):
    ax.spines[sp].set_visible(False)
ax.set_xlabel("substitutions per site (OrthoFinder concatenated MSA; relative)", fontsize=8)
ax.set_xlim(0, max(depths.values()) * 1.45)
ax.invert_yaxis()
ax.set_title("CAFE5 calls replicated in PI-494237 and Dabbi (k=1 and k=3): +expansions / −contractions",
             fontsize=8)
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(f"{out}.{ext}", dpi=300)
print("written", out)
