#!/usr/bin/env python3
"""Fig. S9 (v5.1): microsynteny of the chr6 dehydrin (Pfam PF00257) tandem array, and HiFi depth over it.

(a) jcvi.graphics.synteny (glyphstyle arrow). Blocks built with `python -m jcvi.compara.synteny mcscan --iter=1` on
    lifted anchors (reference = curated hap1 A+B BED) and merged with `python -m jcvi.formats.base join`:
      hap1 6A (reference rows: dehydrin array Teff1H6A_11870-11930 +- 20 genes)
      hap1 6B    <- subgA.subgB.lifted.anchors            (pronghorn v2_reruns_20261004/jcvi_AB_v2)
      hap2 6A/6B <- HAP1.HAP2.lifted.anchors (keyed on hap1 6A / hap1 6B genes; analysis/qc_subgenome_haplotype_v5)
      Dabbi 6A   <- subgA.dabbi.lifted.anchors, Dabbi 6B <- subgB.dabbi.lifted.anchors (keyed on hap1 6B; job 6329153)
      E. curvula <- ecurv.subgA.lifted.anchors, O. thomaeum <- oth.subgA.lifted.anchors (analysis/synteny_v2)
    Dehydrin glyphs: hap1 copies = PF00257 genes (pfam_hits.tsv.gz) filled SUB_A / SUB_B; overlapping gene models
    (start inside another array model) hatched; hap2 = anchor partners of hap1 copies (no Pfam scan of hap2), filled
    with the hap2 shades; Dabbi / E. curvula = PF00257 genes, GREY outline; O. thomaeum = anchor partners of hap1
    copies, GREY outline.
(b) HiFi read depth (curated hap1, MAPQ >= 20) over each array span and its 1-Mb flanks (seaborn), genome median of
    1-Mb windows as a dashed line. Values asserted against the brief (6A 16.80, 6B 17.81, flanks 17.2-20.9,
    genome median 18.11 [MAPQ 0 table]) before plotting.
miniprot locus counts (>= 90 % query coverage, hit intervals merged into non-overlapping loci) are recomputed from the
job 6214171 PAFs and asserted equal to q3_dehydrin_check.tsv (own 6A 5, 6B 2; Dabbi 6A 2, 6B 1); they go to the
caption, not the figure.

Run: /home/wyim/miniconda3/envs/jcvi/bin/python scripts/figS8_dehydrin_microsynteny.py
"""
import gzip
import logging
import subprocess
import sys
import tempfile
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parents[1]
INP, OUT = HERE / "inputs", HERE / "outputs"
sys.path.insert(0, str(HERE.parents[1]))
import matplotlib.pyplot as plt  # noqa: E402
import seaborn as sns  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch, Rectangle  # noqa: E402
import style_v5 as S  # noqa: E402

from jcvi.graphics.glyph import Glyph, OrientationPalette  # noqa: E402
from jcvi.graphics.synteny import Synteny  # noqa: E402

# neutral gene glyphs (jcvi default blue/green orientation colours are not in the v5.1 palette)
OrientationPalette.forward, OrientationPalette.backward = S.GREY, S.LIGHT
OrientationPalette.palette = {"+": S.GREY, "-": S.LIGHT}

logging.getLogger().setLevel(logging.WARNING)
PY = sys.executable
ARRAY_A = ["Teff1H6A_11870", "Teff1H6A_11900", "Teff1H6A_11910", "Teff1H6A_11920", "Teff1H6A_11930"]
ARRAY_B = ["Teff1H6B_09880", "Teff1H6B_09890", "Teff1H6B_09900", "Teff1H6B_09910", "Teff1H6B_09920",
           "Teff1H6B_09930"]
FLANK = 20
DROPPED = {}
# track order (top -> bottom) = blocks column order
TRACKS = [("oth", "O. thomaeum"), ("ecurv", "E. curvula"), ("dabbiA", "Dabbi 6A"), ("hap2A", "hap2 6A"),
          ("hap1A", "hap1 6A"), ("hap1B", "hap1 6B"), ("hap2B", "hap2 6B"), ("dabbiB", "Dabbi 6B")]


def read_bed(fn):
    op = gzip.open if str(fn).endswith(".gz") else open
    with op(fn, "rt") as fh:
        return [l.rstrip("\n").split("\t") for l in fh if l.strip() and not l.startswith("#")]


def write_bed(rows, path):
    path.write_text("".join("\t".join(r[:6]) + "\n" for r in rows))


def prep_anchors(src, dst, keep, swap=False, partner_ok=None):
    """hap1 gene in column 1; rows whose hap1 gene is not in the curated A+B BED are dropped (counted)."""
    n_drop, blocks, cur = 0, [], None
    with (gzip.open(src, "rt") if str(src).endswith(".gz") else open(src)) as fi:   # anchors stored gzip -9
        for l in fi:
            if l.startswith("#"):
                cur = []
                blocks.append(cur)
                continue
            a = l.rstrip("\n").split("\t")
            if len(a) < 2:
                continue
            if swap:
                a = [a[1], a[0]] + a[2:]
            if a[0] not in keep or (partner_ok and not partner_ok(a[1])):
                n_drop += 1
                continue
            cur.append("\t".join(a))
    with open(dst, "w") as fo:   # empty blocks are not written (jcvi read_block fails on them)
        for blk in blocks:
            if blk:
                fo.write("###\n" + "\n".join(blk) + "\n")
    return n_drop


def mcscan(bed, anchors, out, tmp):
    r = subprocess.run([PY, "-m", "jcvi.compara.synteny", "mcscan", str(bed), str(anchors), "--iter=1", "-o",
                        str(out)], cwd=tmp, capture_output=True, text=True)
    if r.returncode:
        raise SystemExit(f"mcscan failed ({anchors.name}):\n" + "\n".join(r.stderr.splitlines()[-6:]))
    return out


def join(files, cols, out, tmp):
    r = subprocess.run([PY, "-m", "jcvi.formats.base", "join", *map(str, files),
                        f"--column={','.join(map(str, cols))}", "--noheader", "--na=.", "-o", str(out)],
                       cwd=tmp, capture_output=True, text=True)
    if r.returncode:
        raise SystemExit("join failed:\n" + "\n".join(r.stderr.splitlines()[-8:]))
    # no --compact (jcvi pops the key from its cached row, which breaks when a key repeats in the pivot);
    # every blocks file here has 2 columns (key, partner), so keep the pivot columns + each file's partner column
    t = pd.read_csv(out, sep="\t", header=None, dtype=str, keep_default_na=False)
    npiv = t.shape[1] - 2 * (len(files) - 1)
    keepc = list(range(npiv)) + [npiv + 2 * i + 1 for i in range(len(files) - 1)]
    t = t[keepc]
    t.columns = range(t.shape[1])
    t.to_csv(out, sep="\t", header=False, index=False)
    return t


def merged_loci(paf, chrom_tag):
    """Distinct genomic loci: >= 90 % query-coverage hits on the chr6 homoeolog, intervals merged."""
    iv = []
    for l in open(paf):
        a = l.split("\t")
        if (int(a[3]) - int(a[2])) / int(a[1]) >= 0.9 and a[5].endswith(chrom_tag):
            iv.append((a[5], int(a[7]), int(a[8])))
    iv.sort()
    n, cur = 0, None
    for c, s, e in iv:
        if cur is None or c != cur[0] or s > cur[2]:
            n += 1
            cur = [c, s, e]
        else:
            cur[2] = max(cur[2], e)
    return n


def check_numbers():
    chk = pd.read_csv(INP / "q3_dehydrin_check.tsv", sep="\t").set_index("item").value
    got = {"miniprot_loci_own_6A": merged_loci(INP / "miniprot/own_A.paf", "6A"),
           "miniprot_loci_own_6B": merged_loci(INP / "miniprot/own_B.paf", "6B"),
           "miniprot_loci_dabbi_6A": merged_loci(INP / "miniprot/dabbi_A.paf", "6A"),
           "miniprot_loci_dabbi_6B": merged_loci(INP / "miniprot/dabbi_B.paf", "6B")}
    for k, v in got.items():
        assert int(chk[k]) == v, (k, chk[k], v)
    dep = pd.read_csv(INP / "dehydrin_array_depth.tsv", sep="\t")
    r = dep.set_index("region")
    assert f"{r.loc['chr6A_dehydrin_array_span', 'mean_depth_mapq20']:.2f}" == "16.80"
    assert f"{r.loc['chr6B_dehydrin_array_span', 'mean_depth_mapq20']:.2f}" == "17.81"
    fl = r[r.index.str.contains("flank")].mean_depth_mapq0
    assert f"{fl.min():.1f}" == "17.2" and f"{fl.max():.1f}" == "20.9", (fl.min(), fl.max())
    win = pd.read_csv(INP / "hifi_hap1_window_summary.tsv", sep="\t", comment="#")
    gmed = float(win.query("mapq == 0 and set == 'A+B'").median_depth.iloc[0])
    gmed20 = float(win.query("mapq == 20 and set == 'A+B'").median_depth.iloc[0])
    assert f"{gmed:.2f}" == "18.11", gmed
    return got, dep, gmed, gmed20


def build_blocks(tmp):
    hap1 = read_bed(INP / "hap1_curated.subgA.bed.gz") + read_bed(INP / "hap1_curated.subgB.bed.gz")
    write_bed(hap1, tmp / "hap1.bed")
    keep = {g[3] for g in hap1}
    b = {}
    partner = {"h12": "HAP2.bed.gz", "dA": "dabbi.bed.gz", "dB": "dabbi.bed.gz", "ec": "ecurv.bed.gz",
               "oth": "oth.bed.gz"}
    dsub = {r[3]: r[0][-1] for r in read_bed(INP / "dabbi.bed.gz")}    # Dabbi seqids 1A..10B
    # Dabbi anchors are restricted to the matching Dabbi subgenome (A genes -> Dabbi A, B genes -> Dabbi B);
    # otherwise --iter=1 picks the larger homoeologous Dabbi A block for hap1 B genes
    eseq = {r[3]: r[0] for r in read_bed(INP / "ecurv.bed.gz")}
    # E. curvula: anchored chromosomes only (the Contig565 dehydrin array is a likely redundant contig,
    # q3_dehydrin_check.tsv); otherwise the track spans an unplaced contig
    only = {"dA": lambda g: dsub.get(g) == "A", "dB": lambda g: dsub.get(g) == "B",
            "ec": lambda g: eseq.get(g, "Contig").isdigit()}
    for k, fn, sw in (("AB", "subgA.subgB.lifted.anchors.gz", False), ("h12", "HAP1.HAP2.lifted.anchors.gz", False),
                      ("dA", "subgA.dabbi.lifted.anchors.gz", False), ("dB", "subgB.dabbi.lifted.anchors.gz", False),
                      ("ec", "ecurv.subgA.lifted.anchors.gz", True), ("oth", "oth.subgA.lifted.anchors.gz", True)):
        DROPPED[fn] = prep_anchors(INP / fn, tmp / f"{k}.anchors", keep, swap=sw, partner_ok=only.get(k))
        bed = tmp / f"{k}.bed"     # mcscan needs both genomes' genes in the BED; rows are later reindexed on hap1
        write_bed(hap1 + (read_bed(INP / partner[k]) if k in partner else []), bed)
        b[k] = mcscan(bed, tmp / f"{k}.anchors", tmp / f"{k}.blocks", tmp)
    # stage 1: keyed on the hap1 6B gene (column 1 of AB.blocks)
    join([b["AB"], b["h12"], b["dB"]], [1, 0, 0], tmp / "s1.txt", tmp)
    # stage 2: keyed on the hap1 reference gene
    t = join([tmp / "s1.txt", b["h12"], b["dA"], b["ec"], b["oth"]], [0, 0, 0, 0, 0], tmp / "s2.txt", tmp)
    t.columns = ["hap1A", "hap1B", "hap2B", "dabbiB", "hap2A", "dabbiA", "ecurv", "oth"]
    order = [g[3] for g in hap1]
    i0, i1 = order.index(ARRAY_A[0]), order.index(ARRAY_A[-1])
    win = order[i0 - FLANK: i1 + FLANK + 1]
    t = t.set_index("hap1A").reindex(win).fillna(".").reset_index().rename(columns={"index": "hap1A"})
    t = t[[k for k, _ in TRACKS]]
    return t, hap1


def main():
    S.set_theme()
    OUT.mkdir(exist_ok=True)
    loci, dep, gmed, gmed20 = check_numbers()
    pf = pd.read_csv(INP / "pfam_hits.tsv.gz", sep="\t")
    dhn = pf[pf.family == "dehydrin"]
    pf_genes = set(dhn.gene)
    zrows = []
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        t, hap1 = build_blocks(tmp)
        # dehydrin partner genes (hap2, O. thomaeum) = anchor partners of hap1 copies in the same row
        is_dhn_row = t.hap1A.isin(ARRAY_A) | t.hap1B.isin(ARRAY_B)
        # blocks file: highlight rows whose hap1 gene is a dehydrin copy
        lines = []
        for hl, (_, r) in zip(is_dhn_row, t.iterrows()):
            row = "\t".join(r.values)
            lines.append((S.GREY + "*" + row) if hl else row)
        (tmp / "region.blocks").write_text("\n".join(lines) + "\n")
        t.to_csv(OUT / "source_data_microsynteny_blocks.tsv", sep="\t", index=False)
        # all genes BED (unique IDs across genomes)
        allbed = (hap1 + read_bed(INP / "HAP2.bed.gz") + read_bed(INP / "dabbi.bed.gz")
                  + read_bed(INP / "ecurv.bed.gz")
                  + read_bed(INP / "oth.bed.gz"))
        write_bed(allbed, tmp / "all.bed")
        ys = [0.93 - i * 0.122 for i in range(len(TRACKS))]
        lay = ["# x, y, rotation, ha, va, color, ratio, label, fontsize"]
        for (k, lab), y in zip(TRACKS, ys):
            lay.append(f"0.55, {y:.3f}, 0, leftalign, center, {S.INK}, 1, {lab}, 8")
        lay.append("# edges")
        for i in range(len(TRACKS) - 1):
            lay.append(f"e, {i}, {i + 1}, {S.LIGHT}")
        (tmp / "layout").write_text("\n".join(lay) + "\n")

        H = 216
        fig = S.figure(H)
        root = fig.add_axes([0, 102 / H, 1, (H - 103) / H])
        syn = Synteny(fig, root, str(tmp / "region.blocks"), str(tmp / "all.bed"), str(tmp / "layout"),
                      glyphstyle="arrow", glyphcolor="orientation", loc_label=True, chr_label=True,
                      shadestyle="curve", pad=0.05, vpad=0.022)
        root.set_xlim(0, 1)
        root.set_ylim(0, 1)
        root.set_axis_off()
        pos = {}
        for i, rr in enumerate(syn.rr):
            for g, ab in rr.gg.items():
                pos[(i, g)] = ab
        coords = dict(zip(t.columns, range(len(TRACKS))))
        # overlapping gene-model pairs (one model starts inside the other; dehydrin_array_depth.tsv coordinates)
        overl = {"Teff1H6A_11900", "Teff1H6A_11910", "Teff1H6A_11920", "Teff1H6A_11930", "Teff1H6B_09920",
                 "Teff1H6B_09930"}
        drawn = []

        def mark(i, g, fc, ec, hatch=None):
            (x1, y1), (x2, y2) = pos[(i, g)]
            lo, hi = min(x1, x2), max(x1, x2)
            root.add_patch(Rectangle((lo, y1 - 0.0085), max(hi - lo, 0.004), 0.017, fc=fc, ec=ec, lw=0.6,
                                     hatch=hatch, zorder=6))
            drawn.append(dict(track=TRACKS[i][1], gene=g))

        # hap1 copies (PF00257)
        for k, arr, col in (("hap1A", ARRAY_A, S.SUB_A), ("hap1B", ARRAY_B, S.SUB_B)):
            i = coords[k]
            for g in [x for (j, x) in pos if j == i]:
                if g in pf_genes and g in arr:
                    mark(i, g, col, S.INK, "//////" if g in overl else None)
        # hap2 partners of hap1 copies
        for k, src, col in (("hap2A", "hap1A", S.SUB_A2), ("hap2B", "hap1B", S.SUB_B2)):
            for g in t.loc[t[src].isin(ARRAY_A + ARRAY_B), k]:
                if g != "." and (coords[k], g) in pos:
                    mark(coords[k], g, col, S.INK)
        # Dabbi / E. curvula PF00257 genes in the drawn region
        for k in ("dabbiA", "dabbiB", "ecurv"):
            i = coords[k]
            for (j, g) in list(pos):
                if j == i and g.split(".")[0] in pf_genes:
                    mark(i, g, "white", S.GREY)
        # O. thomaeum partners of hap1 copies
        for g in t.loc[t.hap1A.isin(ARRAY_A), "oth"]:
            if g != "." and (coords["oth"], g) in pos:
                mark(coords["oth"], g, "white", S.GREY)
        # italic species labels
        for txt in root.texts:
            if txt.get_text() in ("E. curvula", "O. thomaeum"):
                txt.set_style("italic")
            txt.set_fontsize(S.FS)
            if txt.get_color() == "lightslategrey":
                txt.set_color(S.GREY)
        lh = [Patch(fc=S.SUB_A, ec=S.INK, lw=0.6, label="hap1 6A copy (PF00257)"),
              Patch(fc=S.SUB_B, ec=S.INK, lw=0.6, label="hap1 6B copy (PF00257)"),
              Patch(fc="white", ec=S.INK, lw=0.6, hatch="//////", label="overlapping gene model"),
              Patch(fc=S.SUB_A2, ec=S.INK, lw=0.6, label="hap2 anchor partner"),
              Patch(fc="white", ec=S.GREY, lw=0.6, label="other genomes: PF00257 or anchor partner")]
        fig.legend(handles=lh, loc="upper center", bbox_to_anchor=(0.5, 104 / H), ncol=3, handlelength=1.6,
                   columnspacing=1.6)
        fig.text(0.005, 1 - 1 / H, "a", fontsize=S.FS + 1, fontweight="bold", va="top")

        # (b) array zoom (common bp scale), jcvi Glyph arrows
        zoom = [("hap1 6A", hap1 , "Teff1H6A", ARRAY_A, S.SUB_A), ("hap1 6B", hap1, "Teff1H6B", ARRAY_B, S.SUB_B),
                ("Dabbi 6A", read_bed(INP / "dabbi.bed.gz"), "6A", None, None),
                ("Dabbi 6B", read_bed(INP / "dabbi.bed.gz"), "6B", None, None)]
        zx = fig.add_axes([0.0, 42 / H, 1, 49 / H])
        zx.set_xlim(0, 1)
        zx.set_ylim(0, 1)
        zx.set_axis_off()
        spans = []
        for lab, bed, chrom, arr, col in zoom:
            if arr:
                g = [r for r in bed if r[3] in arr]
            else:
                g = [r for r in bed if r[0] == chrom and r[3].split(".")[0] in pf_genes]
            spans.append((min(int(r[1]) for r in g) - 4000, max(int(r[2]) for r in g) + 4000))
        bp_per = max(e - s0 for s0, e in spans) / 0.74
        zrows.clear()
        for k, ((lab, bed, chrom, arr, col), (s0, e0)) in enumerate(zip(zoom, spans)):
            y = 0.86 - k * 0.255
            x0 = 0.17
            zx.plot([x0, x0 + (e0 - s0) / bp_per], [y, y], color=S.GREY, lw=1, zorder=1)
            zx.text(0.155, y, lab, ha="right", va="center")
            genes = [r for r in bed if r[0] == chrom and int(r[2]) > s0 and int(r[1]) < e0]
            lev = 0
            for r in sorted(genes, key=lambda r: int(r[1])):
                gs, ge = max(int(r[1]), s0), min(int(r[2]), e0)
                a, b = x0 + (gs - s0) / bp_per, x0 + (ge - s0) / bp_per
                if r[5] == "-":
                    a, b = b, a
                isd = (r[3] in arr) if arr else (r[3].split(".")[0] in pf_genes)
                fc = (col if arr else "white") if isd else S.LIGHT
                ec = S.INK if (isd and arr) else (S.GREY if isd else S.LIGHT)
                Glyph(zx, a, b, y, height=0.09, gradient=False, fc=fc, ec=ec, lw=0.6, style="arrow", zorder=3)
                if isd and arr and r[3] in overl:
                    zx.add_patch(Rectangle((min(a, b), y - 0.035), abs(b - a), 0.07, fc="none", ec=S.INK, lw=0,
                                           hatch="//////", zorder=4))
                if isd:
                    name = r[3].split("_")[-1].split(".")[0]
                    dy = 0.06 if lev % 2 == 0 else -0.06
                    zx.text((a + b) / 2, y + dy, name, ha="center", va="bottom" if dy > 0 else "top", zorder=5)
                    lev += 1
                    zrows.append(dict(track=lab, gene=r[3], start=r[1], end=r[2], strand=r[5]))
        sb = 10000 / bp_per     # 10-kb scale bar
        zx.plot([0.80, 0.80 + sb], [0.02, 0.02], color=S.INK, lw=1)
        zx.text(0.80 + sb / 2, 0.05, "10 kb", ha="center", va="bottom")
        fig.text(0.005, 92 / H, "b", fontsize=S.FS + 1, fontweight="bold", va="top")

        # (c) HiFi depth (MAPQ 0 table; MAPQ 20 identical over the arrays, see source data)
        d = dep[~dep.region.str.startswith("Teff")].copy()
        d["sub"] = d.chrom.str[-1]
        d["part"] = d.region.str.replace(r"chr6[AB]_", "", regex=True).map(
            {"flank_left_1Mb": "Left flank (1 Mb)", "dehydrin_array_span": "Array span",
             "flank_right_1Mb": "Right flank (1 Mb)"})
        bx = fig.add_axes([0.10, 8 / H, 0.55, 26 / H])
        sns.barplot(data=d, x="part", y="mean_depth_mapq0", hue="sub", hue_order=["A", "B"],
                    order=["Left flank (1 Mb)", "Array span", "Right flank (1 Mb)"],
                    palette=[S.SUB_A, S.SUB_B], ax=bx, edgecolor=S.INK, linewidth=0.4, width=0.7)
        bx.axhline(gmed, color=S.GREY, ls="--", lw=0.7)
        bx.set_ylim(0, 25)
        bx.set_ylabel("HiFi depth (×)")
        bx.set_xlabel("")
        h_, l_ = bx.get_legend_handles_labels()
        h_ += [Line2D([], [], color=S.GREY, ls="--", lw=0.7)]
        bx.legend(h_, ["chr6A", "chr6B", f"genome median ({gmed:.2f}×)"], title=None, loc="upper left",
                  bbox_to_anchor=(1.02, 1.0))
        fig.text(0.005, 37 / H, "c", fontsize=S.FS + 1, fontweight="bold", va="top")
        S.save(fig, OUT, "figS8_dehydrin_microsynteny")
        plt.close(fig)
    d.to_csv(OUT / "source_data_depth.tsv", sep="\t", index=False)
    pd.DataFrame(drawn).drop_duplicates().to_csv(OUT / "source_data_highlighted_genes.tsv", sep="\t", index=False)
    pd.DataFrame(zrows).to_csv(OUT / "source_data_array_zoom.tsv", sep="\t", index=False)
    pd.DataFrame([dict(anchors_file=k, rows_dropped=v) for k, v in DROPPED.items()]).to_csv(
        OUT / "source_data_anchor_filter.tsv", sep="\t", index=False)
    pd.DataFrame([dict(item=k, value=v) for k, v in loci.items()] +
                 [dict(item="genome_median_1Mb_window_depth_mapq0", value=gmed),
                  dict(item="genome_median_1Mb_window_depth_mapq20", value=gmed20)]).to_csv(
        OUT / "source_data_caption_numbers.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
