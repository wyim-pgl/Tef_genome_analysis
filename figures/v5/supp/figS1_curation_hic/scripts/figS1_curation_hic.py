#!/usr/bin/env python3
"""Figure S1 (v5 redraw, 2026-11-23): local Hi-C contact maps before and after curation.

Same data as figures/supp/figS1_curation_hic (plot subcommand): one pair of maps per move group of at least one
25-kb bin (12 groups), archived assembly (left) and curated assembly (right), log colour scale scaled to the
group's maximum (as before). Window definitions and binned counts are read from ../inputs/ (copied, sha256 in
inputs/SOURCES.tsv); the heavy extract step is unchanged and lives in the old folder's script.

Changes from the old drawing: group IDs, coordinates and part counts moved to the caption; chromosome names only
under each window; panel letters a-l; one colour bar. Drawn with matplotlib imshow (jcvi.assembly.hic does not
import in the jcvi env: cmmodule missing).

Run: /home/wyim/miniconda3/envs/jcvi/bin/python figures/v5/supp/figS1_curation_hic/scripts/figS1_curation_hic.py
"""
import csv
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.colors import LogNorm
import matplotlib
import matplotlib.patches
import matplotlib.pyplot
import gzip
import statistics as st
from matplotlib.ticker import FixedLocator, NullLocator
from jcvi.formats.bed import Bed
from jcvi.graphics.landscape import ChrInfoLine, draw_depth

HERE = Path(__file__).resolve().parent
FOLDER = HERE.parent
sys.path.insert(0, str(FOLDER.parents[1]))          # figures/v5
import style_v5 as S  # noqa: E402

INP, OUT = FOLDER / "inputs", FOLDER / "outputs"
MIN_BP = 25_000                                      # smallest move group drawn (one bin), as before
LETTERS = "abcdefghijkl"
GZ_PANELS = set("cghik")                             # panels whose source data > 1 MB (written .tsv.gz)
GZIP = {"method": "gzip", "compresslevel": 9, "mtime": 0}  # reproducible bytes (no timestamp)


def short_chr(seq):
    m = re.match(r"^(?:HAP[12]_)?Teff[12]H(\d+[AB])$", seq)
    return m.group(1) if m else seq


def depth_panel(fig, H, y0):
    """Panel m: HiFi read depth on curated hap1, 1-Mb windows, drawn with jcvi.graphics.landscape.draw_depth."""
    rows = []
    with gzip.open(INP / "hifi_hap1.regions.bed.gz", "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            # same window set as depth_summary.py: hap1 chromosomes, windows >= 500 kb
            if f[0].startswith("Teff1H") and int(f[2]) - int(f[1]) >= 500_000:
                rows.append(f)
    med = st.median(float(f[3]) for f in rows)
    hi = [f for f in rows if float(f[3]) > 1.5 * med]
    lo = [f for f in rows if float(f[3]) < 0.5 * med]
    summ = [l.split("\t") for l in (INP / "hifi_hap1_window_summary.tsv").read_text().splitlines()
            if l.startswith("0\tA+B")][0]
    assert len(rows) == int(summ[2]) == 561 and round(med, 2) == float(summ[3]) == 18.11, (len(rows), med)
    assert len(hi) == int(summ[6]) == 7 and len(lo) == int(summ[5]) == 0, (len(hi), len(lo))
    jd = OUT / "jcvi_depth"
    jd.mkdir(exist_ok=True)
    bedf = jd / "hifi_hap1.chrom_windows.bed"
    bedf.write_text("".join("\t".join(f[:4]) + "\n" for f in rows))
    order = [f"Teff1H{n}{sg}" for sg in "AB" for n in range(1, 11)]
    chrinfo = {c: ChrInfoLine(f"{c},{S.SUB_A if c.endswith('A') else S.SUB_B},{c[6:]}") for c in order}

    l, w, b, h = 0.075, 0.905, (y0 + 11) / H, 27 / H
    ax = fig.add_axes([l, b, w, h])
    r0 = (y0 + 1) / H
    root = fig.add_axes([l - 0.125 * w, r0, w / 0.8, b + h - r0], zorder=-1)
    draw_depth(root, ax, Bed(str(bedf)), chrinfo=chrinfo, sepcolor="w", ylim=1024)
    root.set_axis_off()
    names = {ci.new_name for ci in chrinfo.values()}
    ylab_hi = (b - 3.4 / H - r0) / (b + h - r0)
    ylab_lo = (b - 7.4 / H - r0) / (b + h - r0)
    prev_x, prev_low = -1.0, True
    for t in list(root.texts):
        if t.get_text() in names:
            t.set_rotation(0)
            t.set_fontsize(S.FS)
            x = t.get_position()[0]
            low = (x - prev_x) < 0.03 and not prev_low     # stagger crowded neighbours (short B chromosomes)
            t.set_y(ylab_lo if low else ylab_hi)
            prev_x, prev_low = x, low
        else:
            t.remove()                                # per-chromosome median numbers: values in source data
    ax.set_yscale("log", base=2)
    ax.set_ylim(8, 1024)
    ax.yaxis.set_major_locator(FixedLocator([8, 16, 32, 64, 128, 256, 512, 1024]))
    ax.yaxis.set_minor_locator(NullLocator())
    ax.set_yticklabels(["8", "16", "32", "64", "128", "256", "512", "1024"])
    ax.tick_params(axis="y", colors=S.INK, labelsize=S.FS, length=2, right=False)
    ax.yaxis.set_ticks_position("left")
    for t in ax.yaxis.get_major_ticks():           # jcvi hides tick lines; show the left ones only
        t.tick1line.set_visible(True)
        t.tick2line.set_visible(False)
    ax.set_ylabel(r"Depth (×, $\mathregular{log_2}$ scale)")
    ax.axhline(med, ls=(0, (3, 2)), lw=0.7, color=S.INK, zorder=4)
    xs = {}
    start = 0
    sizes = Bed(str(bedf)).max_bp_in_chr
    for c in order:
        xs[c] = start
        start += sizes[c]
    ax.scatter([xs[f[0]] + (int(f[1]) + int(f[2])) / 2 for f in hi], [float(f[3]) for f in hi], s=22,
               facecolors="none", edgecolors=S.INK, linewidths=0.6, zorder=5)
    ax.text(-0.075, 1.04, "m", transform=ax.transAxes, fontsize=S.FS + 1, fontweight="bold", ha="left",
            va="bottom")
    ax.text(-0.04, 1.04, "HiFi read depth on curated hap1 (1-Mb windows)", transform=ax.transAxes,
            ha="left", va="bottom")
    pd.DataFrame([{"chrom": f[0], "start0": int(f[1]), "end": int(f[2]), "depth": float(f[3]),
                   "subgenome": f[0][-1], "gt_1.5x_median": float(f[3]) > 1.5 * med,
                   "lt_0.5x_median": float(f[3]) < 0.5 * med} for f in rows]).to_csv(
        OUT / "source_data_m.tsv", sep="\t", index=False)
    print("depth windows", len(rows), "median", round(med, 2), ">1.5x", len(hi), "<0.5x", len(lo))


def hap2_genome_panel(ax, cax):
    """Panel m: whole-genome Hi-C, curated hap2, 500-kb bins; full unclipped ln(pairs + 1) scale."""
    bins = list(csv.DictReader(open(INP / "bins_hap2_v2_2.tsv"), delimiter="\t"))
    qc = json.loads((INP / "hic_hap2_qc.json").read_text())
    n = len(bins)
    c = pd.read_csv(INP / "contacts_500kb_hap2_v2_2.tsv.gz", sep="\t")
    m = np.zeros((n, n))
    np.add.at(m, (c.bin1.values, c.bin2.values), c.pairs.values)
    off = c.bin1.values != c.bin2.values
    np.add.at(m, (c.bin2.values[off], c.bin1.values[off]), c.pairs.values[off])
    assert int(c.pairs.sum()) == qc["counts"]["v2_unique_matrix_pairs"]
    B = np.log1p(m)
    im = ax.imshow(B, cmap=S.CMAP_HIC, vmin=0, vmax=float(B.max()), interpolation="nearest")
    seqs = list(dict.fromkeys(r["seqid"] for r in bins))
    start = {q: min(int(r["bin"]) for r in bins if r["seqid"] == q) for q in seqs}
    end = {q: max(int(r["bin"]) for r in bins if r["seqid"] == q) + 1 for q in seqs}
    for q in seqs[1:]:
        ax.axhline(start[q] - 0.5, color="white", lw=0.22, alpha=0.55)
        ax.axvline(start[q] - 0.5, color="white", lw=0.22, alpha=0.55)
    for q in seqs:
        mid = (start[q] + end[q] - 1) / 2
        lab = short_chr(q)
        ax.text(mid, n + n * 0.012, lab, ha="center", va="top", rotation=90)
        ax.text(-n * 0.044, mid, lab, ha="right", va="center")
        col = S.SUB_A2 if q.endswith("A") else S.SUB_B2                 # hap2 shades of the subgenome hues
        ax.add_patch(matplotlib.patches.Rectangle((start[q] - 0.5, -n * 0.034), end[q] - start[q], n * 0.022,
                                                  fc=col, ec="none", clip_on=False))
        ax.add_patch(matplotlib.patches.Rectangle((-n * 0.034, start[q] - 0.5), n * 0.022, end[q] - start[q],
                                                  fc=col, ec="none", clip_on=False))
    ax.set_xlim(-0.5, n - 0.5)
    ax.set_ylim(n - 0.5, -0.5)
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(True)
        sp.set_linewidth(0.5)
    cb = matplotlib.pyplot.colorbar(im, cax=cax)
    cb.set_label("ln(read pairs + 1)")
    cb.outline.set_linewidth(0.4)
    iu = np.triu_indices(n)
    keep = m[iu] > 0
    pd.DataFrame({"bin1": iu[0][keep], "bin2": iu[1][keep], "pairs": m[iu][keep].astype(int)}).to_csv(
        OUT / "source_data_m.tsv.gz", sep="\t", index=False, compression=GZIP)
    print("hap2 matrix pairs", int(c.pairs.sum()), "cis", qc["counts"]["v2_cis"], "trans", qc["counts"]["v2_trans"],
          "ln_range", 0.0, round(float(B.max()), 3))


def page_b():
    """Fig. S1b: m, HiFi depth on curated hap1 (curated hap2 whole-genome Hi-C removed as redundant)."""
    H = 48
    fig = S.figure(H)
    depth_panel(fig, H, 0)
    S.save(fig, OUT, "figS1b_hic_depth")


def main():
    S.set_theme()
    reg = json.loads((INP / "hic_local_regions.json").read_text())
    binsz = reg["params"]["bin"]
    counts = {}
    for hap in reg["haps"]:
        d = {"v1": {}, "final": {}}
        with gzip.open(INP / f"{hap}_local_counts.tsv.gz", "rt") as fh:          # stored gzip -9
            for r in csv.DictReader(fh, delimiter="\t"):
                d[r["system"]][((r["chr1"], int(r["bin1_start0"])), (r["chr2"], int(r["bin2_start0"])))] = \
                    int(r["pairs"])
        counts[hap] = d
    panels = [(hap, p) for hap in reg["haps"] for p in reg["haps"][hap]["panels"] if p["group"]["bp"] >= MIN_BP]
    assert len(panels) == 12, len(panels)

    def matrix(hap, system, windows):
        idx = [(seq, b) for seq, s, e in windows for b in range(s, e, binsz)]
        pos = {k: i for i, k in enumerate(idx)}
        m = np.zeros((len(idx), len(idx)))
        for (b1, b2), v in counts[hap][system].items():
            if b1 in pos and b2 in pos:
                m[pos[b1], pos[b2]] += v
                if b1 != b2:
                    m[pos[b2], pos[b1]] += v
        return m, idx

    D = 0
    H = 170
    fig = S.figure(H)
    ncol, nrow = 3, 4
    left, right, top, bottom = 0.02, 0.985, 1 - 12 / H, (14 + D) / H
    outer = fig.add_gridspec(nrow, ncol, left=left, right=right, top=top, bottom=bottom,
                             wspace=0.12, hspace=0.42)
    cmap = matplotlib.colormaps[S.CMAP_HIC]
    key = []
    for k, (hap, p) in enumerate(panels):
        g = p["group"]
        row, col = divmod(k, ncol)
        sub = outer[row, col].subgridspec(1, 2, wspace=0.08)
        mats = {s: matrix(hap, s, w) for s, w in (("v1", p["v1_windows"]), ("final", p["final_windows"]))}
        vmax = max(m.max() for m, _ in mats.values())
        sd = []
        for j, (system, windows) in enumerate((("v1", p["v1_windows"]), ("final", p["final_windows"]))):
            ax = fig.add_subplot(sub[0, j])
            m, idx = mats[system]
            ax.imshow(m + 1, cmap=cmap, norm=LogNorm(vmin=1, vmax=vmax + 1), interpolation="nearest")
            edges, ticks, labels, pos = [], [], [], 0
            for seq, s, e in windows:
                nb = (e - s) // binsz
                ticks.append(pos + nb / 2 - 0.5)
                labels.append(short_chr(seq))
                pos += nb
                edges.append(pos - 0.5)
            for x in edges[:-1]:
                ax.axvline(x, color="k", lw=0.5)
                ax.axhline(x, color="k", lw=0.5)
            ax.set_xticks(ticks)
            ax.set_xticklabels(labels)
            ax.set_yticks([])
            ax.tick_params(axis="x", length=0, pad=2)
            for sp in ax.spines.values():
                sp.set_visible(True)
                sp.set_linewidth(0.5)
            sel = set()
            for part in g["parts"]:
                seq, s, e = (part[0], part[1], part[2]) if system == "v1" else (part[3], part[4], part[5])
                for i, (q, b) in enumerate(idx):
                    if q == seq and b < e and b + binsz > s - 1:
                        sel.add(i)
            n = len(idx)
            for i in sorted(sel):
                ax.plot([i], [-0.5 - 0.035 * n], marker="v", ms=3, color="k", mec="none", clip_on=False)
            ax.set_xlim(-0.5, n - 0.5)
            ax.set_ylim(n - 0.5, -0.5)
            if row == 0:
                ax.set_title("initial" if system == "v1" else "curated", loc="center", pad=6)
            if j == 0:
                ax.text(-0.06, 1.0 + (0.24 if row == 0 else 0.07), LETTERS[k], transform=ax.transAxes,
                        fontsize=S.FS + 1, fontweight="bold", ha="left", va="bottom")
                ax.text(0.06, 1.0 + (0.24 if row == 0 else 0.07),
                        f"{hap}  {short_chr(g['v1_seq'])} → {short_chr(g['final_seq'])}",
                        transform=ax.transAxes, ha="left", va="bottom")
            iu, ju = np.nonzero(np.triu(m))
            sd.append(pd.DataFrame({"system": "archived" if system == "v1" else "curated",
                                    "bin_i": iu, "bin_j": ju,
                                    "seq_i": [idx[i][0] for i in iu], "start0_i": [idx[i][1] for i in iu],
                                    "seq_j": [idx[i][0] for i in ju], "start0_j": [idx[i][1] for i in ju],
                                    "pairs": m[iu, ju].astype(int), "moved_piece_bin_i": [i in sel for i in iu]}))
        df = pd.concat(sd)
        df.insert(0, "group", p["id"])
        df.insert(0, "panel", LETTERS[k])
        if LETTERS[k] in GZ_PANELS:                              # source data > 1 MB is written gzip -9
            df.to_csv(OUT / f"source_data_{LETTERS[k]}.tsv.gz", sep="\t", index=False, compression=GZIP)
        else:
            df.to_csv(OUT / f"source_data_{LETTERS[k]}.tsv", sep="\t", index=False)
        key.append({"panel": LETTERS[k], "group": p["id"], "hap": hap, "bp": g["bp"], "parts": len(g["parts"]),
                    "archived_seq": g["v1_seq"], "archived_start": g["v1_start"], "archived_end": g["v1_end"],
                    "curated_seq": g["final_seq"], "curated_start": g["final_start"], "curated_end": g["final_end"],
                    "archived_windows": ";".join(f"{short_chr(a)}:{b / 1e6:.1f}-{c / 1e6:.1f}"
                                                 for a, b, c in p["v1_windows"]),
                    "curated_windows": ";".join(f"{short_chr(a)}:{b / 1e6:.1f}-{c / 1e6:.1f}"
                                                for a, b, c in p["final_windows"]),
                    "vmax_pairs_per_bin": int(vmax)})
    pd.DataFrame(key).to_csv(OUT / "source_data_panel_key.tsv", sep="\t", index=False)

    # colour bar (scale is per group: 1 pair to the group's maximum)
    cax = fig.add_axes([0.36, (3 + D) / H, 0.28, 2.2 / H])
    grad = np.linspace(0, 1, 256)[None, :]
    cax.imshow(grad, aspect="auto", cmap=cmap)
    cax.set_yticks([])
    cax.set_xticks([0, 255])
    cax.set_xticklabels(["1", "max"])
    cax.tick_params(length=0, pad=1.5)
    for sp in cax.spines.values():
        sp.set_visible(False)
    cax.text(-0.04, 0.5, "Hi-C pairs per bin (log)", transform=cax.transAxes, ha="right", va="center")
    cax.plot([1.08], [0.5], marker="v", ms=3, color="k", transform=cax.transAxes, clip_on=False)
    cax.text(1.12, 0.5, "moved piece", transform=cax.transAxes, ha="left", va="center")

    S.save(fig, OUT, "figS1a_curation_hic")
    page_b()
    small = [p["id"] for h in reg["haps"] for p in reg["haps"][h]["panels"] if p["group"]["bp"] < MIN_BP]
    print("panels", len(panels), "below one bin (not drawn):", small)


if __name__ == "__main__":
    main()
