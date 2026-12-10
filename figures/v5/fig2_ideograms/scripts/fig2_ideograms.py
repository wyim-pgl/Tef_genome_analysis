#!/usr/bin/env python3
"""Fig. 2 (v5.2, 2026-11-23): ideograms of curated hap1 and curated hap2, drawn with jcvi.graphics.chromosome.

Replaces the hap1 ideogram of the old Fig. 1a (figures/fig1_genome, same inputs) and the old hap2-only Fig. S2
(figures/supp/figS2_hap2_ideogram). Per-chromosome length, telomere calls and largest putative 169-bp satellite
array from per_chromosome.tsv; gap (N/U) coordinates from each haplotype's AGP.

Ribbons: hap1-hap2 jcvi collinear blocks (anchors from agent qc), drawn with jcvi.graphics.synteny.Shade.\nLayout: for each chromosome number, the A homoeolog (hap1 | hap2) then the B homoeolog (hap1 | hap2). Glyph fill =
light tint of SUBHAP[(subgenome, hap)]; gaps black ticks; telomere-positive ends black dots; satellite array in
SUB_A / SUB_B by family. Length numbers and summary counts are in outputs/CAPTION_v5.md and source data.

Run: /home/wyim/miniconda3/envs/jcvi/bin/python figures/v5/fig2_ideograms/scripts/fig2_ideograms.py
"""
import csv
import gzip
import json
import re
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.colors import to_rgba
from matplotlib.patches import Polygon, Rectangle
from jcvi.graphics.chromosome import Chromosome
from jcvi.graphics.synteny import Shade

HERE = Path(__file__).resolve().parent
FOLDER = HERE.parent
sys.path.insert(0, str(FOLDER.parents[0]))          # figures/v5
import style_v5 as S  # noqa: E402

INP, OUT = FOLDER / "inputs", FOLDER / "outputs"
ASM = {"hap1": "PI494237_hap1", "hap2": "PI494237_hap2"}
AGP = {"hap1": "PI494237_hap1.v2.agp", "hap2": "PI494237_hap2.v2_2.agp"}
TINT = 0.35                                          # alpha of the SUBHAP fill (light tint)
INK = S.INK


def read_tsv(path):
    with (gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def agp_gaps(path):
    gaps, ends = {}, {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            ends[f[0]] = max(ends.get(f[0], 0), int(f[2]))
            if f[4] in ("N", "U"):
                gaps.setdefault(f[0], []).append((int(f[1]), int(f[2])))
    return gaps, ends


def chr_key(c):
    m = re.search(r"(\d+)([AB])$", c)
    return int(m.group(1)), m.group(2)


def ribbons():
    """hap1 -> hap2 collinear blocks from jcvi (inputs/HAP1.HAP2.anchors.simple, agent qc, pronghorn job 6329133:
    jcvi.compara.catalog ortholog HAP1 HAP2 --cscore=0.99, then synteny screen --simple --minspan=30).
    Block ends are gene IDs; coordinates come from HAP1.bed / HAP2.bed (gene IDs keep v1 chromosome names, so a
    hap1 gene named Teff1H10B_* can sit on 6B after curation). Only homolog pairs (same chromosome number and
    subgenome) are drawn between the paired glyphs; off-homolog blocks are returned separately."""
    pos = {}
    for f in ("HAP1.bed.gz", "HAP2.bed.gz"):                  # inputs > 1 MB are stored gzip -9
        with gzip.open(INP / f, "rt") as fh:
            for line in fh:
                c, a, b, g = line.split("\t")[:4]
                pos[g] = (c, int(a), int(b))
    drawn, off = [], []
    with open(INP / "HAP1.HAP2.anchors.simple") as fh:
        for line in fh:
            q1, q2, t1, t2, n, ori = line.split()
            qa, qb, ta, tb = pos[q1], pos[q2], pos[t1], pos[t2]
            assert qa[0] == qb[0] and ta[0] == tb[0], line
            rec = {"hap1_chrom": qa[0], "hap1_start": min(qa[1], qb[1]), "hap1_end": max(qa[2], qb[2]),
                   "hap2_chrom": ta[0], "hap2_start": min(ta[1], tb[1]), "hap2_end": max(ta[2], tb[2]),
                   "orientation": ori, "simple_score": int(n)}
            (drawn if qa[0][6:] == ta[0][6:] else off).append(rec)
    return drawn, off


def main():
    S.set_theme()
    table = read_tsv(INP / "per_chromosome.tsv")
    summ = json.loads((INP / "summary.json").read_text())["assemblies"]
    rows = {h: {chr_key(r["chrom"]): r for r in table if r["assembly"] == a} for h, a in ASM.items()}
    agp = {h: agp_gaps(INP / f) for h, f in AGP.items()}
    for h in ASM:
        assert len(rows[h]) == summ[ASM[h]]["n_chromosomes"] == 20
    maxlen = max(int(r["length_bp"]) for h in rows for r in rows[h].values())

    H = 104
    fig = S.figure(H)
    ax = fig.add_axes([0.065, 0.015, 0.93, 0.80])
    width = 0.011                                     # glyph width (axes-x units, 0-1)
    dx_hap, dx_sub = 0.0125, 0.024                    # hap1|hap2 half-spacing; A|B pair offset from group centre
    xpos = {}
    ytop = lambda bp: bp / maxlen                     # noqa: E731  normalised y, 5' end at top
    sd, sd_gaps = [], []
    telo = {"hap1": 0, "hap2": 0}
    for n in range(1, 11):
        for sub in ("A", "B"):
            xc = (n - 0.5) / 10 + (-dx_sub if sub == "A" else dx_sub)
            ax.text(xc, -0.055, f"{n}{sub}", ha="center", va="bottom", color=S.SUB_A if sub == "A" else S.SUB_B)
            for hap in ("hap1", "hap2"):
                r = rows[hap][(n, sub)]
                x = xc + (-dx_hap if hap == "hap1" else dx_hap)
                xpos[(hap, re.sub(r"^HAP[12]_", "", r["original_id"]))] = x
                L = int(r["length_bp"])
                seqid = re.sub(r"^HAP[12]_", "", r["original_id"])
                gaps, ends = agp[hap]
                assert ends.get(seqid) == L, (hap, seqid, ends.get(seqid), L)
                g = gaps.get(seqid, [])
                glyph = Chromosome(ax, x, 0, ytop(L), width=width, ec=INK, lw=0.5, zorder=2)
                outline = glyph[0]                    # jcvi outline polygon: clip ticks to the rounded ends
                ax.add_patch(Polygon(outline.get_xy(), closed=True, fc=to_rgba(S.SUBHAP[(sub, hap)], TINT),
                                     ec="none", zorder=1))
                fam = r["cen_block_family_bp"].split(":")[0] if r["cen_block_family_bp"] else ""
                if fam:
                    s, e = int(r["cen_block_start"]), int(r["cen_block_end"])
                    sat = ax.add_patch(Rectangle((x - width / 2, ytop(s)), width, max(ytop(e - s), 0.008),
                                                 fc=S.SUB_A if fam.endswith("_A") else S.SUB_B, ec="none",
                                                 zorder=3))
                    sat.set_clip_path(outline)
                for s, e in g:
                    y = ytop((s + e) / 2)
                    ln, = ax.plot([x - width / 2, x + width / 2], [y, y], color=INK, lw=0.35,
                                  solid_capstyle="butt", zorder=4)
                    ln.set_clip_path(outline)
                    sd_gaps.append({"hap": hap, "chrom": r["chrom"], "gap_start_bp": s, "gap_end_bp": e,
                                    "drawn_at_Mb": (s + e) / 2e6})
                if r["telo5_pos"] == "1":
                    ax.plot(x, -0.018, marker="o", ms=2.2, color=INK, mec="none", clip_on=False, zorder=5)
                    telo[hap] += 1
                if r["telo3_pos"] == "1":
                    ax.plot(x, ytop(L) + 0.018, marker="o", ms=2.2, color=INK, mec="none", clip_on=False, zorder=5)
                    telo[hap] += 1
                sd.append({"hap": hap, "chrom": r["chrom"], "label": f"{n}{sub}", "length_bp": L,
                           "length_Mb": round(L / 1e6, 1), "gaps_agp": len(g),
                           "gaps_n_runs_table": int(r["gaps_n_runs"]), "satellite_family": fam,
                           "satellite_start_bp": r["cen_block_start"] if fam else "",
                           "satellite_end_bp": r["cen_block_end"] if fam else "",
                           "telo5_positive": r["telo5_pos"], "telo3_positive": r["telo3_pos"]})
    rib, off = ribbons()
    for rb in rib:
        x1, x2 = xpos[("hap1", rb["hap1_chrom"])] + width / 2, xpos[("hap2", rb["hap2_chrom"])] - width / 2
        a = ((x1, ytop(rb["hap1_start"])), (x1, ytop(rb["hap1_end"])))
        b = ((x2, ytop(rb["hap2_start"])), (x2, ytop(rb["hap2_end"])))
        if rb["orientation"] == "-":
            b = b[::-1]
        Shade(ax, a, b, style="line", fc=S.GREY, ec="none", alpha=0.32, lw=0, zorder=1)
    # bracket: hap1 3B segment without an allelic hap2 copy (extent of in_3B_segment genes; Q24.6)
    seg = [r for r in read_tsv(INP / "hap_pav_h1_genes_final.tsv.gz") if r["in_3B_segment"] == "1"]
    s3, e3 = min(int(r["start"]) for r in seg), max(int(r["end"]) for r in seg)
    xb = xpos[("hap1", "Teff1H3B")] - width / 2 - 0.004
    ax.plot([xb + 0.002, xb, xb, xb + 0.002], [ytop(s3), ytop(s3), ytop(e3), ytop(e3)], color=INK, lw=0.8,
            solid_capstyle="butt", zorder=6)
    print("3B segment genes", len(seg), s3, e3)
    pd.DataFrame([dict(r, drawn=True) for r in rib] + [dict(r, drawn=False) for r in off]).to_csv(
        OUT / "source_data_a_ribbons.tsv", sep="\t", index=False)
    print("homolog blocks drawn", len(rib), "score", sum(r["simple_score"] for r in rib), "| off-homolog not drawn",
          len(off), "score", sum(r["simple_score"] for r in off))
    for h in ASM:
        assert telo[h] == summ[ASM[h]]["telomere_ends_positive_primary"], (h, telo[h])

    ax.set_xlim(0, 1)
    ax.set_ylim(1.045, -0.08)
    ax.set_xticks([])
    ax.spines["bottom"].set_visible(False)
    mb = list(range(0, int(maxlen / 1e6) + 1, 10))
    ax.set_yticks([m * 1e6 / maxlen for m in mb])
    ax.set_yticklabels([str(m) for m in mb])
    ax.spines["left"].set_bounds(0, mb[-1] * 1e6 / maxlen)
    ax.set_ylabel("Position (Mb)")

    rib_h = Rectangle((0, 0), 1, 1, fc=to_rgba(S.GREY, 0.32), ec="none")
    sw = lambda c: Rectangle((0, 0), 1, 1, fc=to_rgba(c, TINT), ec=INK, lw=0.5)   # noqa: E731
    h = [sw(S.SUB_A), sw(S.SUB_A2), sw(S.SUB_B), sw(S.SUB_B2),
         Rectangle((0, 0), 1, 1, fc=S.SUB_A), Rectangle((0, 0), 1, 1, fc=S.SUB_B),
         plt.Line2D([], [], color=INK, lw=0.8), plt.Line2D([], [], marker="o", ls="none", color=INK, mec="none",
                                                          ms=3), rib_h]
    lab = ["A, hap1", "A, hap2", "B, hap1", "B, hap2",
           "Satellite array, A-type", "Satellite array, B-type", "Assembly gap", "Telomere", "Collinear block, hap1–hap2"]
    ax.legend(h, lab, loc="lower center", bbox_to_anchor=(0.5, 1.035), ncol=5, handlelength=1.1,
              handletextpad=0.4, columnspacing=1.3, borderaxespad=0.1)

    pd.DataFrame(sd).to_csv(OUT / "source_data_a.tsv", sep="\t", index=False)
    pd.DataFrame(sd_gaps).to_csv(OUT / "source_data_a_gaps.tsv", sep="\t", index=False)
    S.save(fig, OUT, "fig2_ideograms")
    for h in ASM:
        rr = rows[h].values()
        print(h, "chromosomes", len(rr), "Mb", round(sum(int(r["length_bp"]) for r in rr) / 1e6, 1),
              "agp gaps", sum(len(v) for v in agp[h][0].values()), "telomere ends", telo[h],
              "both ends", sum(r["telo5_pos"] == "1" and r["telo3_pos"] == "1" for r in rr))


if __name__ == "__main__":
    main()
