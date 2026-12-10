#!/usr/bin/env python3
"""Fig. S6 (v5.2): dotplot atlas with syntenic depth, PI-494237 curated hap1 (A + B in one BED) vs each genome.

Per tile: (left) jcvi.graphics.dotplot.dotplot() of the lifted anchors of the syntenic-depth run
(analysis/synteny_depth_v2; one catalog of tef.bed = subgA.bed + subgB.bed against each genome), blocks coloured by
orientation (jcvi Palette.from_block_orientation; forward GREY, reverse INK), empty sequences skipped (as jcvi
--skipempty); (right) syntenic depth histogram from `python -m jcvi.compara.synteny depth --depthfile` on the same
anchors (seaborn bars). Depth fractions are asserted equal (4 decimals) to analysis/synteny_depth_v2/depth_summary.tsv
(anchor_set = lifted) before plotting.
The Dabbi comparison is not repeated here (Fig. S2a).
E. curvula tile: y axis restricted to the anchored chromosomes 1-7 (depth inset: 'chromosomes' subset).

Run: /home/wyim/miniconda3/envs/jcvi/bin/python scripts/figS6_atlas.py
"""
import gzip
import logging
import re
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parents[1]
INP, OUT = HERE / "inputs", HERE / "outputs"
sys.path.insert(0, str(HERE.parents[1]))
sys.path.insert(0, str(HERE / "scripts"))
import matplotlib.pyplot as plt  # noqa: E402
import seaborn as sns  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
import style_v5 as S  # noqa: E402
import jcvi_dotplot_helpers as D  # noqa: E402  (shared axis helpers, BED readers)

from jcvi.formats.bed import Bed  # noqa: E402
from jcvi.graphics.dotplot import Palette, dotplot  # noqa: E402

logging.getLogger().setLevel(logging.WARNING)
PY = sys.executable
FWD, REV = S.DOWN, S.UP     # blue forward / red reverse in native jcvi.graphics.dotplot
# tile id, title, colour, anchors, tef bed, other bed, depth-summary comparison, other-genome subset for depth
TILES = [
    ("ecurv", "E. curvula (chr. 1–7)", S.SPECIES["ecurv"], "depth_tef.ecurv.lifted.anchors.gz",
     "depth_tef_ecurv.tef.bed.gz", "depth_tef_ecurv.ecurv.bed.gz", "tef_ecurv", "chromosomes"),
    ("oth", "O. thomaeum", S.SPECIES["oth"], "depth_tef.oth.lifted.anchors.gz",
     "depth_tef_oth.tef.bed.gz", "depth_tef_oth.oth.bed.gz", "tef_oth", "all"),
    ("zjn", "Z. japonica", S.SPECIES["zjn"], "depth_tef.zjn.lifted.anchors.gz",
     "depth_tef_zjn.tef.bed.gz", "depth_tef_zjn.zjn.bed.gz", "tef_zjn", "all"),
    ("sbi", "S. bicolor", S.SPECIES["sbi"], "depth_tef.sbi.lifted.anchors.gz",
     "depth_tef_sbi.tef.bed.gz", "depth_tef_sbi.sbi.bed.gz", "tef_sbi", "all"),
    ("osa", "O. sativa", S.SPECIES["osa"], "depth_tef.osa.lifted.anchors.gz",
     "depth_tef_osa.tef.bed.gz", "depth_tef_osa.osa.bed.gz", "tef_osa", "all"),
]
ITALIC = {"ecurv", "oth", "zjn", "sbi", "osa"}
DEPTH_COLS = ["frac_d0", "frac_d1", "frac_d2", "frac_d3", "frac_d4plus"]


def write_plain(rows, path):
    path.write_text("".join("\t".join(r) + "\n" for r in rows))


def depth_check(tile, tmp, summary):
    """Run jcvi synteny depth on the full depth-run inputs; assert fractions = depth_summary (lifted)."""
    pid, _, _, anc, tbed, obed, comp, osub = tile
    tb, ob = tmp / f"{pid}.tef.bed", tmp / f"{pid}.{pid}.bed"
    write_plain(D.read_bed(INP / tbed), tb)
    write_plain(D.read_bed(INP / obed), ob)
    dfile = tmp / f"{pid}.depth.txt"
    plain = tmp / f"{pid}.lifted.anchors"            # anchors are stored gzip -9; jcvi AnchorFile reads plain text
    plain.write_bytes(gzip.decompress((INP / anc).read_bytes()))
    subprocess.run([PY, "-m", "jcvi.compara.synteny", "depth", str(plain), f"--qbed={tb}", f"--sbed={ob}",
                    f"--depthfile={dfile}"], check=True, cwd=tmp, capture_output=True)
    depth = dict(l.split() for l in open(dfile))
    rows = []
    for sp, bedf, sub in (("tef", tbed, "all"), (pid, obed, osub)):
        genes = [r[3] for r in D.read_bed(INP / bedf)
                 if sub == "all" or (sub == "chromosomes" and not r[0].startswith("Contig"))]
        h = Counter(min(int(depth[g]), 4) for g in genes)
        frac = [h.get(k, 0) / len(genes) for k in range(5)]
        ref = summary.query("comparison == @comp and anchor_set == 'lifted' and genome == @sp and subset == @sub")
        assert len(ref) == 1, (comp, sp, sub)
        ref = ref.iloc[0]
        assert int(ref.n_genes) == len(genes), (comp, sp, ref.n_genes, len(genes))
        for k, c in enumerate(DEPTH_COLS):
            assert f"{frac[k]:.4f}" == f"{ref[c]:.4f}", (comp, sp, sub, c, frac[k], ref[c])
        for k in range(5):
            rows.append(dict(tile=pid, comparison=comp, genome=sp, subset=sub, depth="4+" if k == 4 else str(k),
                             n_genes=h.get(k, 0), total_genes=len(genes), fraction=round(frac[k], 4),
                             depth_summary_value=ref[DEPTH_COLS[k]]))
    return rows


def beds_for(tile, tmp):
    pid, _, _, anc, tbed, obed, _, osub = tile
    teff, other, swap = D.read_bed(INP / tbed), D.read_bed(INP / obed), False
    # anchors with hap1 in column 1; skip empty other-genome sequences (jcvi --skipempty)
    blocks, cur = [], None
    opn = lambda f: gzip.open(INP / f, "rt") if f.endswith(".gz") else open(INP / f)   # anchors stored gzip -9
    lines = [l for f in (anc if isinstance(anc, tuple) else (anc,)) for l in opn(f)]
    for line in lines:
        if line.startswith("#"):
            cur = []
            blocks.append(cur)
            continue
        a = line.split()
        if len(a) >= 2:
            cur.append((a[1], a[0], a[2]) if swap else (a[0], a[1], a[2]))
    oseq = {r[3]: r[0] for r in other}
    if osub == "chromosomes":
        other = [r for r in other if not r[0].startswith("Contig")]
        oseq = {r[3]: r[0] for r in other}
    used = {oseq[o] for blk in blocks for _, o, _ in blk if o in oseq}
    other = [r for r in other if r[0] in used]
    a_path, q_path, s_path = tmp / f"{pid}.atlas.anchors", tmp / f"{pid}.q.bed", tmp / f"{pid}.s.bed"
    tg, og = {r[3] for r in teff}, {r[3] for r in other}
    with open(a_path, "w") as fh:   # only rows on the displayed axes; blocks left empty are not written
        for blk in blocks:
            keep = [x for x in blk if x[0] in tg and x[1] in og]
            if keep:
                fh.write("###\n" + "".join(f"{t}\t{o}\t{sc}\n" for t, o, sc in keep))
    write_plain(teff, q_path)
    write_plain(other, s_path)
    q = Bed(str(q_path), key=D.teff_key)
    s = Bed(str(s_path), key=D.other_key_fn(pid))
    tq, so = set(q.order), set(s.order)
    n_plot = sum(1 for blk in blocks for t, o, _ in blk if t in tq and o in so)
    n_rows = sum(len(b) for b in blocks)
    return a_path, q, s, dict(tile=pid, anchors_file="+".join(anc) if isinstance(anc, tuple) else anc, blocks=len(blocks), anchor_rows=n_rows, plotted=n_plot,
                              not_on_displayed_axes=n_rows - n_plot, other_seqids_displayed=len(used))


def draw_dot(fig, rrect, tile, tmp):
    pid, title, col = tile[:3]
    anc, q, s, info = beds_for(tile, tmp)
    pal = Palette.from_block_orientation(str(anc), q, s, forward_color=FWD, reverse_color=REV)
    rx, ry, rw, rh = rrect
    root = fig.add_axes([rx, ry, rw, rh], zorder=0)
    # Place ax inside a square-mm box so JCVI gene-order plots remain crisp and proportional
    ax = fig.add_axes([rx + 0.17 * rw, ry + 0.16 * rh, 0.67 * rw, 0.67 * rh], zorder=1)
    dotplot(str(anc), q, s, fig, root, ax, palette=pal, genomenames="hap1_other",
            sample_number=10 ** 8, minfont=6, chrlw=0.14 if pid == "zjn" else 0.28, sep=True,
            sepcolor=S.JCVI_SEP, title="", usetex=False)
    for coll in ax.collections:
        coll.set(rasterized=True, sizes=[1.2], zorder=2)
    if pid == "zjn":
        for ln in list(ax.lines):
            if len(ln.get_ydata()) == 2 and ln.get_ydata()[0] == ln.get_ydata()[1] and ln.get_color() == S.JCVI_SEP:
                ln.set_alpha(0.25)

    qb = list(q.get_breaks())
    sb = list(s.get_breaks())
    qs, ss = len(q), len(s)
    ssegs = D.segments_for(pid, sb, col, ss)

    # Style JCVI root chromosome texts cleanly at >= 8 pt Arial inside rrect without collisions
    q_seen, s_seen = set(), set()
    kept_y = []
    for t in list(root.texts):
        px, py = t.get_position()
        if abs(py - 0.91) < 1e-4:
            pos = ((px - 0.10) / 0.80) * qs
            sid, beg, end = min(qb, key=lambda r: abs((r[1] + r[2]) / 2 - pos))
            n, sg = D.teff_chr(sid)
            if (n, sg) in q_seen or n not in (1, 3, 5, 7, 9):
                t.set_text("")
                continue
            q_seen.add((n, sg))
            t.set_position((0.17 + ((beg + end) / 2 / qs) * 0.67, 0.872))
            t.set_rotation(0)
            t.set_ha("center")
            t.set_va("bottom")
            t.set_text(str(n))
            t.set_fontsize(S.FS)
            t.set_color(S.SUB_A if sg == "A" else S.SUB_B)
        elif abs(px - 0.91) < 1e-4:
            pos = ((0.90 - py) / 0.80) * ss
            hit_seg = next(((lab, b, e) for lab, b, e, _, _ in ssegs if lab and b <= pos <= e), None)
            if hit_seg is None or hit_seg[0] in s_seen or len(hit_seg[0]) > 3:
                t.set_text("")
                continue
            lab, b, e = hit_seg
            yc = 0.83 - ((b + e) / 2 / ss) * 0.67
            if any(abs(yc - ky) < 0.055 for ky in kept_y):
                t.set_text("")
                continue
            s_seen.add(lab)
            kept_y.append(yc)
            t.set_position((0.885, yc))
            t.set_ha("left")
            t.set_va("center")
            t.set_text(lab)
            t.set_fontsize(S.FS)
            t.set_color(S.INK)
        else:
            t.set_fontsize(S.FS)

    # Markup overlaid on JCVI dotplot: subgenome A/B divider, colored chromosome strips & badges
    xb = next(b for sid, b, _ in qb if D.teff_chr(sid) == (1, "B"))
    ax.axvline(xb, color=S.SUB_B, lw=0.75, ls=(0, (3, 2)), zorder=3)
    fxa = xb / qs
    root.add_patch(Rectangle((0.17, 0.838), 0.67 * fxa, 0.022, fc=S.SUB_A, ec="white", lw=0.4))
    root.add_patch(Rectangle((0.17 + 0.67 * fxa, 0.838), 0.67 * (1 - fxa), 0.022, fc=S.SUB_B, ec="white", lw=0.4))
    root.text(0.17 + 0.335 * fxa, 0.945, "A", ha="center", va="bottom", color=S.SUB_A, fontweight="bold", fontsize=S.FS)
    root.text(0.17 + 0.67 * fxa + 0.335 * (1 - fxa), 0.945, "B", ha="center", va="bottom", color=S.SUB_B, fontweight="bold", fontsize=S.FS)
    for lab, beg, end, scol, _ in ssegs:
        yb = 0.83 - ((end + 1) / ss) * 0.67
        yh = ((end - beg + 1) / ss) * 0.67
        root.add_patch(Rectangle((0.848, yb), 0.022, yh, fc=scol, ec="white", lw=0.3))
        if lab == "contigs":
            root.text(0.885, yb + yh / 2, "contigs", ha="left", va="center", color=S.GREY, fontsize=S.FS, rotation=90)

    ax.tick_params(labelsize=S.FS, labelcolor=S.GREY)
    ax.set_xlabel("PI-494237 hap1 (gene order)", fontsize=S.FS)
    ax.set_ylabel(D.OTHER_AXIS[pid] + " (gene order)", fontsize=S.FS,
                  style="italic" if pid in ITALIC else "normal")
    for sp in ax.spines.values():
        sp.set(visible=True, linewidth=0.5, color=S.INK)
    return ax, root, info


def draw_depth(ax, rows, col, other_name, info):
    df = pd.DataFrame(rows)
    df["who"] = df.genome.map(lambda g: "hap1" if g == "tef" else other_name)
    sns.barplot(data=df, y="depth", x="fraction", hue="who", order=["0", "1", "2", "3", "4+"],
                hue_order=["hap1", other_name], palette=[S.INK, col], saturation=1, ax=ax, orient="h",
                edgecolor=S.INK, linewidth=0.4, width=0.72)
    ax.set_xlim(0, 1.05)
    ax.set_xticks([0, 0.5, 1])
    ax.set_xticklabels(["0", "0.5", "1"])
    ax.set_xlabel("Fraction of genes")
    ax.set_ylabel("Syntenic depth")
    ax.legend_.remove()


def render_page(tiles, letters, out_stem, H_mm):
    W = S.DOUBLE_MM
    fig = S.figure(H_mm)
    top_mm = 11
    row_h = 70
    depth_rows, infos = [], []
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        summary = pd.read_csv(INP / "depth_summary.tsv", sep="\t")
        for idx, (tile, let) in enumerate(zip(tiles, letters)):
            pid, title, col = tile[:3]
            y_top = top_mm + idx * row_h
            # Square 68 x 68 mm root -> 45.6 x 45.6 mm native JCVI dotplot ax
            rrect = [4 / W, 1 - (y_top + 68) / H_mm, 68 / W, 68 / H_mm]
            ax, root, info = draw_dot(fig, rrect, tile, tmp)
            infos.append(info)
            fig.text(2 / W, 1 - y_top / H_mm, let, fontsize=S.FS + 1, fontweight="bold", ha="left", va="top")
            hax = fig.add_axes([100 / W, 1 - (y_top + 54) / H_mm, 76 / W, 40 / H_mm])
            rows = depth_check(tile, tmp, summary)
            depth_rows += rows
            draw_depth(hax, rows, col, tile[1].split(" (")[0], info)
            hax.set_title(title, loc="left", fontsize=S.FS, fontweight="normal",
                          style="italic" if pid in ITALIC else "normal", color=S.INK, pad=4)
    h = [Line2D([], [], ls="", marker="o", ms=4, mfc=FWD, mec="none", label="forward block"),
         Line2D([], [], ls="", marker="o", ms=4, mfc=REV, mec="none", label="reverse block"),
         Rectangle((0, 0), 1, 1, fc=S.INK, ec=S.INK, lw=0.4, label="hap1 depth"),
         Rectangle((0, 0), 1, 1, fc=S.LIGHT, ec=S.INK, lw=0.4, label="other species depth")]
    fig.legend(handles=h, loc="upper center", bbox_to_anchor=(0.5, 0.995), ncol=4,
               handletextpad=0.35, columnspacing=1.2)
    S.save(fig, OUT, out_stem)
    plt.close(fig)
    return depth_rows, infos


def main():
    S.set_theme()
    OUT.mkdir(exist_ok=True)
    dr1, in1 = render_page(TILES[:3], ["a", "b", "c"], "figS6a_dotplots", 224)
    dr2, in2 = render_page(TILES[3:], ["d", "e"], "figS6b_dotplots", 154)
    pd.DataFrame(dr1 + dr2).to_csv(OUT / "source_data_atlas_depth.tsv", sep="\t", index=False)
    pd.DataFrame(in1 + in2).to_csv(OUT / "source_data_atlas_anchor_counts.tsv", sep="\t", index=False)
    print("depth assertions passed:", len(dr1 + dr2) // 5, "genome sides")


if __name__ == "__main__":
    main()
