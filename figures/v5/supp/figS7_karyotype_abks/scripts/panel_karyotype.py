#!/usr/bin/env python3
"""Fig. S8a (v5.1): karyotype painting relative to rice (jcvi.graphics.karyotype).

Tracks (top to bottom): O. sativa, O. thomaeum, PI-494237 curated hap1 subgenome A, subgenome B.
Edges (adjacent tracks only):
  rice - O. thomaeum   inputs/pronghorn_osa_oth/osa.oth.anchors (jcvi catalog ortholog, run for this figure)
  O. thomaeum - hap1 A inputs/oth.subgA.anchors (analysis/synteny_v2 outgroup run)
  hap1 A - hap1 B      inputs/subgA.subgB.anchors (pronghorn v2_reruns_20261004/jcvi_AB_v2)
each screened with `python -m jcvi.compara.synteny screen --minspan=30 --simple`.
Block colour = rice chromosome of the block (majority of its genes): taken directly for rice-O. thomaeum blocks, via
osa.oth.anchors for O. thomaeum genes, and via osa.subgA.anchors for hap1 A genes. Blocks from rice chr02 or chr10
(-> tef chromosome 1) are drawn in SPECIES['osa'], blocks from chr06 or chr09 (-> tef chromosome 2) in INK, all
other blocks in jcvi's default grey. No ancestral-karyotype or dating claim is made.
Chromosome-pairing counts for the caption: inputs/{osa,oth}_triplet_chromosome_pairing.txt.

Drawn by scripts/figS7_karyotype_abks.py (draw()).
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
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
import style_v5 as S  # noqa: E402

from jcvi.graphics.karyotype import Karyotype  # noqa: E402

logging.getLogger().setLevel(logging.WARNING)
PY = sys.executable
FUSION = {"chr02": "tef1", "chr10": "tef1", "chr06": "tef2", "chr09": "tef2"}
HL = {"tef1": S.SPECIES["osa"], "tef2": S.INK}
RICE = [f"chr{i:02d}" for i in range(1, 13)]
OTH = [f"Chromosome_{i}" for i in range(1, 11)]
TA = [f"Teff1H{i}A" for i in range(1, 11)]
TB = [f"Teff1H{i}B" for i in range(1, 11)]
YS = [0.86, 0.62, 0.38, 0.14]
TRACKS = [("O. sativa", "osa", RICE, S.GREY), ("O. thomaeum", "oth", OTH, S.SPECIES["oth"]),
          ("hap1 subgenome A", "subgA", TA, S.SUB_A), ("hap1 subgenome B", "subgB", TB, S.SUB_B)]


def read_bed(fn):
    with (gzip.open(fn, "rt") if str(fn).endswith(".gz") else open(fn)) as fh:   # BEDs > 1 MB stored gzip -9
        return [l.rstrip("\n").split("\t") for l in fh if l.strip() and not l.startswith("#")]


def read_blocks(fn):
    blocks, cur = [], None
    for line in open(fn):
        if line.startswith("#"):
            cur = []
            blocks.append(cur)
            continue
        a = line.split()
        if len(a) >= 2:
            cur.append((a[0], a[1], a[2] if len(a) > 2 else "0"))
    return [b for b in blocks if b]


def gene_to_rice(fn, rice_col):
    """gene -> rice chromosome from an anchors file with rice genes in column `rice_col`."""
    rseq = {r[3]: r[0] for r in read_bed(INP / "osa.bed.gz")}
    out = {}
    for blk in read_blocks(INP / fn):
        for a, b, _ in blk:
            r, g = (a, b) if rice_col == 0 else (b, a)
            out.setdefault(g, Counter())[rseq[r]] += 1
    return {g: c.most_common(1)[0][0] for g, c in out.items()}


def draw(fig, rect, legend_xy):
    """Compute the screened, rice-painted blocks and draw the karyotype into `rect` (figure fraction)."""
    rows, src = [], []
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        beds = {}
        for name, key, seqids, _ in TRACKS:
            rr = (read_bed(INP / "osa.bed.gz") if key == "osa" else read_bed(INP / "oth.bed.gz") if key == "oth"
                  else read_bed(INP / f"hap1_curated.{key}.bed.gz"))
            rr = [r for r in rr if r[0] in seqids]
            beds[key] = tmp / f"{key}.bed"
            beds[key].write_text("".join("\t".join(r) + "\n" for r in rr))
        oth2rice = gene_to_rice("pronghorn_osa_oth/osa.oth.anchors", 0)
        a2rice = gene_to_rice("osa.subgA.anchors", 0)
        rseq = {r[3]: r[0] for r in read_bed(INP / "osa.bed.gz")}
        edges = [("osa", "oth", "pronghorn_osa_oth/osa.oth.anchors", lambda a, b: rseq.get(a)),
                 ("oth", "subgA", "oth.subgA.anchors", lambda a, b: oth2rice.get(a)),
                 ("subgA", "subgB", "subgA.subgB.anchors", lambda a, b: a2rice.get(a))]
        simples = []
        for qk, sk, fn, rice_of in edges:
            scr = tmp / f"{qk}.{sk}.screened.anchors"
            # keep anchor rows whose two genes are on the displayed chromosomes (screen needs both in the BEDs)
            qg = {l.split("\t")[3] for l in open(beds[qk])}
            sg = {l.split("\t")[3] for l in open(beds[sk])}
            filt = tmp / f"{qk}.{sk}.displayed.anchors"
            with open(filt, "w") as fh:
                for blk in read_blocks(INP / fn):
                    keep = [x for x in blk if x[0] in qg and x[1] in sg]
                    if keep:
                        fh.write("###\n" + "".join(f"{a}\t{b}\t{c}\n" for a, b, c in keep))
            _ = subprocess.run([PY, "-m", "jcvi.compara.synteny", "screen", str(filt), str(scr),
                            f"--qbed={beds[qk]}", f"--sbed={beds[sk]}", "--minspan=30", "--simple"],
                           check=False, cwd=tmp, capture_output=True, text=True)
            if not scr.exists() or not scr.with_suffix(".simple").exists():
                raise SystemExit(f"screen failed for {fn}:\n" + "\n".join(l for l in _.stderr.splitlines()[-12:]))
            simple = scr.with_suffix(".simple")
            blocks = read_blocks(scr)
            lines = [l for l in open(simple) if l.strip()]
            assert len(lines) == len(blocks), (fn, len(lines), len(blocks))
            out = []
            for blk, line in zip(blocks, lines):
                c = Counter(x for x in (rice_of(a, b) for a, b, _ in blk) if x)
                rc = c.most_common(1)[0][0] if c else "none"
                cls = FUSION.get(rc, "other")
                line = line.split("*", 1)[-1]
                out.append((HL[cls] + "*" + line) if cls in HL else line)
                rows.append(dict(edge=f"{qk}-{sk}", block_anchors=len(blk), rice_chr=rc, highlight=cls))
            simple.write_text("".join(out))
            simples.append(simple)
            src.append(dict(edge=f"{qk}-{sk}", anchors_file=fn, anchor_rows=sum(len(b) for b in read_blocks(INP / fn)),
                            screened_blocks=len(blocks), screened_anchor_rows=sum(len(b) for b in blocks)))
        seqf, layf = tmp / "seqids", tmp / "layout"
        seqf.write_text("".join(",".join(t[2]) + "\n" for t in TRACKS))
        lay = ["# y, xstart, xend, rotation, color, label, va, bed, label_va"]
        for (name, key, _, col), y in zip(TRACKS, YS):
            lay.append(f"{y}, 0.17, 0.99, 0, {col}, {key}, top, {beds[key]}, center")
        lay.append("# edges")
        for i, s in enumerate(simples):
            lay.append(f"e, {i}, {i + 1}, {s}")
        layf.write_text("\n".join(lay) + "\n")

        root = fig.add_axes(rect)
        k = Karyotype(fig, root, str(seqf), str(layf), plot_label=False, plot_circles=False, height=0.022, chrstyle="roundrect",
                      lw=0.4, generank=True)
        root.set_xlim(0, 1)
        root.set_ylim(0, 1)
        root.set_axis_off()
        # 8-pt chromosome numbers and track labels (jcvi's circles/labels are switched off)
        for tr, (name, key, seqids, col), y in zip(k.tracks, TRACKS, YS):
            for sid in tr.seqids:
                x = tr.offsets[sid] + tr.ratio * tr.sizes[sid] / 2
                lab = re.findall(r"\d+", sid)[-1].lstrip("0") if key != "osa" else str(int(sid[3:]))
                if key in ("subgA", "subgB"):
                    lab = str(int(sid[6:-1]))
                yy = y + 0.035 if key == "osa" else y - 0.035
                root.text(x, yy, lab, ha="center", va="bottom" if key == "osa" else "top", fontsize=S.FS, zorder=6,
                          bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85))
            root.text(0.155, y, name, ha="right", va="center", fontsize=S.FS,
                      style="italic" if key in ("osa", "oth") else "normal",
                      color=col if key in ("subgA", "subgB") else S.INK)
        lh = [Patch(fc=HL["tef1"], ec=HL["tef1"], label="rice chr. 2 + chr. 10 (hap1 chr. 1)"),
              Patch(fc=HL["tef2"], ec=HL["tef2"], label="rice chr. 6 + chr. 9 (hap1 chr. 2)"),
              Patch(fc="gainsboro", ec="gainsboro", label="other blocks")]
        fig.legend(handles=lh, loc="upper center", bbox_to_anchor=legend_xy, ncol=3, handlelength=1.5,
                   columnspacing=2)
        _write_source(rows, src)
        return root


def _write_source(rows, src):
    pd.DataFrame(rows).to_csv(OUT / "source_data_karyotype_blocks.tsv", sep="\t", index=False)
    pd.DataFrame(src).to_csv(OUT / "source_data_karyotype_edges.tsv", sep="\t", index=False)
    # chromosome pairing counts (caption numbers), straight from the run outputs
    pair = []
    for sp in ("osa", "oth"):
        for line in open(INP / f"{sp}_triplet_chromosome_pairing.txt"):
            n, a, b, c = line.split()
            pair.append(dict(outgroup=sp, triplets=int(n), outgroup_chr=a, hap1_A=b, hap1_B=c))
    pd.DataFrame(pair).to_csv(OUT / "source_data_karyotype_triplet_pairing.tsv", sep="\t", index=False)

