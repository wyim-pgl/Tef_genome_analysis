#!/usr/bin/env python3
"""Build the jcvi inputs for Fig. 3a / Fig. S2a (v5.1) and the Oropetium retention loci for Fig. 3d.

Tracks (top to bottom): Dabbi reference / PI-494237 hap1 / PI-494237 hap2 / E. curvula 1-7.
Tef seqids sort as A01..A10 then B01..B10 on each track (D, H and K prefixes).

Dabbi-hap1 links: the project's single Dabbi anchor set, jcvi 1.5.8 `catalog ortholog subgA|subgB dabbi
--no_strip_names --cpus=16` (same settings as the outgroup runs; pronghorn job 6329153, made by agent comp;
subgA.dabbi.anchors / subgB.dabbi.anchors, provenance in dabbi_ortholog_*). Non-lifted anchors; each jcvi block becomes
one simple block coloured by hap1 subgenome; only orthologous blocks (majority of anchors nA-nA / nB-nB) go into the
karyotype. (Replaces the earlier RBH -> jcvi scan anchors, 2026-11-23.)
Read-supported candidate inversions (claim B5): SyRI INV candidates (curated hap1 query vs Dabbi reference) that are
direction-reproducible at 80 % (direction_consistent80 = 1; 46 of 57) and have >= 1 PASS HiFi read call with
SUPPORT >= 3 at >= 50 % reciprocal overlap (pass_support3_overlap50_n > 0): 9 of 46 (asserted). They are added as
extra INK simple blocks spanning the genes inside the inversion in each genome (nearest gene to the midpoint if
none lies inside) and written to inv_read_supported.tsv; the figure scripts mark them (not drawn as links).

hap1-E. curvula links: the curvula:A:B triplets on curvula chromosomes 1-7 (same pairs as v5), chained into
blocks (same chromosome pair, rank gap <= MAXGAP genes), A and B chained separately.

Oropetium loci (Fig. 3d): inputs/classify_retention.py (copy of scripts/fractionation/classify_retention.py, the
classifier behind analysis/fractionation_v2/hap1/class_counts.tsv) on the v2 oth.bed + oth.subg{A,B}.lifted.anchors
(sha256 identical to analysis/fractionation_v2/input_sha256.txt) -> loci_oth_v2.tsv.

Inputs and generated files > 1 MB are stored gzip -9 (.gz, no name/timestamp in the header). classify_retention.py
and jcvi read plain text where needed, so those inputs are decompressed into a temporary directory first.
"""
import csv
import gzip
import re
import subprocess
import sys
import tempfile
from bisect import bisect_left
from pathlib import Path

INP = Path(__file__).resolve().parents[1] / "inputs"
sys.path.insert(0, str(INP.parents[1]))
import style_v5 as S  # noqa: E402

MAXGAP = 30


def read_bed(path, rename, strip=False):
    opener = gzip.open if str(path).endswith(".gz") else open
    rows = []
    with opener(path, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            new = rename(f[0])
            if new is None:
                continue
            g = re.sub(r"\.mRNA\d+$", "", f[3]) if strip else f[3]
            rows.append([new, int(f[1]), int(f[2]), g, "0", f[5] if len(f) > 5 else "+"])
    rows.sort(key=lambda r: (r[0], r[1], r[2]))
    assert len({r[3] for r in rows}) == len(rows), f"duplicate gene IDs in {path}"
    rank, cur, i = {}, None, 0
    for r in rows:
        i = 0 if r[0] != cur else i + 1
        cur = r[0]
        rank[r[3]] = (r[0], i)
    return rows, rank


def teff(prefix):
    def f(c):
        m = re.search(r"(\d+)([AB])$", c)
        return f"{prefix}{m.group(2)}{int(m.group(1)):02d}" if m else None
    return f


def gz_write(path, text):
    """Write text gzip -9 with no file name or timestamp in the header (reproducible bytes)."""
    path.write_bytes(gzip.compress(text.encode(), compresslevel=9, mtime=0))


def gunzip_to(src, dst):
    dst.write_bytes(gzip.decompress(src.read_bytes()))
    return str(dst)


def write_bed(rows, path):
    text = "".join("\t".join(map(str, r)) + "\n" for r in rows)
    if str(path).endswith(".gz"):
        gz_write(path, text)
    else:
        path.write_text(text)


def subg_colour(seqid):
    return S.SUB_A if seqid[1] == "A" else S.SUB_B


def simple_line(block, rank_t, colour):
    """block: list of (query gene, target gene) in query order -> jcvi simple line."""
    a, b = block[0][0], block[-1][0]
    by_t = sorted(block, key=lambda x: rank_t[x[1]][1])
    ori = "+" if rank_t[block[0][1]][1] <= rank_t[block[-1][1]][1] else "-"
    return f"{colour}*{a}\t{b}\t{by_t[0][1]}\t{by_t[-1][1]}\t{len(block)}\t{ori}\n"


def chain(pairs, rq, rs):
    items = sorted((rq[q][0], rq[q][1], rs[s][0], rs[s][1], q, s) for q, s in pairs)
    blocks, cur = [], []
    for it in items:
        if cur:
            p = cur[-1]
            if it[0] != p[0] or it[2] != p[2] or abs(it[1] - p[1]) > MAXGAP or abs(it[3] - p[3]) > MAXGAP:
                blocks.append(cur)
                cur = []
        cur.append(it)
    if cur:
        blocks.append(cur)
    return [[(x[4], x[5]) for x in b] for b in blocks]


def genes_in(rows, seqid, start, end):
    """Genes overlapping [start, end) on seqid; nearest gene to the midpoint if none."""
    on = [r for r in rows if r[0] == seqid]
    hit = [r[3] for r in on if r[1] < end and r[2] > start]
    if hit:
        return hit[0], hit[-1], len(hit)
    mid = (start + end) / 2
    near = min(on, key=lambda r: abs((r[1] + r[2]) / 2 - mid))
    return near[3], near[3], 0


def main():
    order_key = lambda c: c                                    # renamed seqids sort A01..A10, B01..B10
    rd, rank_d = read_bed(INP / "dabbi.bed.gz", teff("D"), strip=True)
    rh, rank_h = read_bed(INP / "subgA.bed.gz", teff("H"))
    rhb, rank_hb = read_bed(INP / "subgB.bed.gz", teff("H"))
    rh = sorted(rh + rhb, key=lambda r: (r[0], r[1], r[2]))
    rank_h.update(rank_hb)
    rk, rank_k = read_bed(INP / "hap2_subgA.bed.gz", teff("K"))
    rkb, rank_kb = read_bed(INP / "hap2_subgB.bed.gz", teff("K"))
    rk = sorted(rk + rkb, key=lambda r: (r[0], r[1], r[2]))
    rank_k.update(rank_kb)
    re_, rank_e = read_bed(INP / "ecurv.bed.gz", lambda c: f"E{c}" if c.isdigit() else None)
    write_bed(rd, INP / "jcvi_dabbi.bed.gz")
    write_bed(rh, INP / "jcvi_hap1.bed.gz")
    write_bed(rk, INP / "jcvi_hap2.bed.gz")
    write_bed(re_, INP / "jcvi_ecurv.bed.gz")

    # ---- Dabbi-hap1: jcvi catalog ortholog anchors (subgA|subgB vs dabbi; pronghorn job 6329153) ----
    # columns: hap1 gene, Dabbi transcript (.mRNA1), score; written out Dabbi-first for the karyotype/dotplot
    blocks = []
    for sg in ("A", "B"):
        cur = []
        for line in gzip.open(INP / f"subg{sg}.dabbi.anchors.gz", "rt"):
            if line.startswith("#"):
                if cur:
                    blocks.append(cur)
                cur = []
                continue
            h, d, sc_ = line.split()[:3]
            d = re.sub(r"\.mRNA\d+$", "", d)
            assert h in rank_h and d in rank_d, (h, d)
            cur.append((d, h, sc_))
        if cur:
            blocks.append(cur)
    gz_write(INP / "dabbi_hap1.anchors.gz",                     # combined, Dabbi first (for jcvi dotplot)
             "".join("###\n" + "".join(f"{d}\t{h}\t{sc_}\n" for d, h, sc_ in b) for b in blocks))

    # ---- read-supported candidate inversions ----
    with open(INP / "inv_candidate_support.tsv") as fh:
        allc = list(csv.DictReader(fh, delimiter="\t"))
    n_dir = sum(r["direction_consistent80"] == "1" for r in allc)
    assert len(allc) == 57 and n_dir == 46, (len(allc), n_dir)          # claim B5
    sup = [r for r in allc if r["direction_consistent80"] == "1" and int(r["pass_support3_overlap50_n"]) > 0]
    assert len(sup) == 9, len(sup)                                      # claim B5: 9 of 46 with >= 3 HiFi reads
    with open(INP / "syri_structural_candidates.tsv") as fh:
        sc = {r["event_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
    inv_rows, inv_lines = [], []
    for r in sup:
        e = sc[r["candidate_id"]]
        assert e["reference_chr"] == r["chr"] and int(e["reference_start0"]) == int(r["start0"])
        dchr, hchr = teff("D")(e["reference_chr"]), teff("H")(e["query_chr"])
        d0, d1, nd = genes_in(rd, dchr, int(e["reference_start0"]), int(e["reference_end0"]))
        h0, h1, nh = genes_in(rh, hchr, int(e["query_start0"]), int(e["query_end0"]))
        inv_lines.append(f"{S.INK}*{d0}\t{d1}\t{h0}\t{h1}\t1\t-\n")
        inv_rows.append({"candidate_id": r["candidate_id"], "dabbi_chr": e["reference_chr"],
                         "dabbi_start0": e["reference_start0"], "dabbi_end0": e["reference_end0"],
                         "hap1_chr": e["query_chr"], "hap1_start0": e["query_start0"], "hap1_end0": e["query_end0"],
                         "span_bp_dabbi": e["reference_span_bp"], "direction_consistent80": r["direction_consistent80"],
                         "pass_support3_overlap50_n": r["pass_support3_overlap50_n"],
                         "pass_support5_overlap80_n": r["pass_support5_overlap80_n"],
                         "dabbi_genes_inside": nd, "hap1_genes_inside": nh, "dabbi_gene_first": d0,
                         "dabbi_gene_last": d1, "hap1_gene_first": h0, "hap1_gene_last": h1})
    with open(INP / "inv_read_supported.tsv", "w") as fh:
        w = csv.DictWriter(fh, fieldnames=list(inv_rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(inv_rows)
    # karyotype draws orthologous blocks only (majority of anchors on the same chromosome, nA-nA / nB-nB);
    # homoeologous (Dabbi nA - hap1 nB) and other blocks stay in dabbi_hap1.anchors for the Fig. S3 dotplot
    def same_chr(blk):
        n = sum(rank_d[d][0][1:] == rank_h[h][0][1:] for d, h, _ in blk)
        return n * 2 > len(blk)
    ortho = [b_ for b_ in blocks if same_chr(b_)]
    with open(INP / "jcvi_dabbi_hap1.simple", "w") as fh:
        for b in ortho:
            b = sorted(b, key=lambda x: rank_d[x[0]])
            fh.write(simple_line(b, rank_h, subg_colour(rank_h[b[0][1]][0])))
    n_anch = sum(map(len, blocks))

    # ---- hap1-hap2 homologous collinear blocks (HAP1.HAP2.anchors.gz) ----
    h12_blocks, h1_to_h2 = [], {}
    cur = []
    for line in gzip.open(INP / "HAP1.HAP2.anchors.gz", "rt"):
        if line.startswith("#"):
            if cur:
                h12_blocks.append(cur)
            cur = []
            continue
        f = line.split()
        if len(f) >= 2 and f[0] in rank_h and f[1] in rank_k:
            cur.append((f[0], f[1]))
    if cur:
        h12_blocks.append(cur)
    h12_ortho = [b for b in h12_blocks
                 if len(b) >= 10 and sum(rank_h[a][0][1:] == rank_k[c][0][1:] for a, c in b) * 2 > len(b)]
    with open(INP / "jcvi_hap1_hap2.simple", "w") as fh:
        for b in h12_ortho:
            b = sorted(b, key=lambda x: rank_h[x[0]])
            col = S.SUB_A2 if rank_h[b[0][0]][0][1] == "A" else S.SUB_B2
            fh.write(simple_line(b, rank_k, col))
            for a, c in b:
                if rank_h[a][0][1:] == rank_k[c][0][1:] and a not in h1_to_h2:
                    h1_to_h2[a] = c

    # ---- hap1-curvula and hap2-curvula: triplet pairs on curvula chromosomes 1-7 ----
    with open(INP / "triplets.tsv") as fh:
        trip = list(csv.DictReader(fh, delimiter="\t"))
    drawn = [t for t in trip if t["ecurv"] in rank_e]
    eb = chain([(t["ecurv"], t["teffA"]) for t in drawn], rank_e, rank_h) + \
        chain([(t["ecurv"], t["teffB"]) for t in drawn], rank_e, rank_h)
    assert sum(map(len, eb)) == 2 * len(drawn)
    with open(INP / "jcvi_hap1_ecurv.simple", "w") as fh:
        for b in eb:
            fh.write(simple_line(b, rank_h, subg_colour(rank_h[b[0][1]][0])))

    eb2 = chain([(t["ecurv"], h1_to_h2[t["teffA"]]) for t in drawn if t["teffA"] in h1_to_h2], rank_e, rank_k) + \
        chain([(t["ecurv"], h1_to_h2[t["teffB"]]) for t in drawn if t["teffB"] in h1_to_h2], rank_e, rank_k)
    with open(INP / "jcvi_hap2_ecurv.simple", "w") as fh:
        for b in eb2:
            fh.write(simple_line(b, rank_k, subg_colour(rank_k[b[0][1]][0])))

    with open(INP / "jcvi_seqids", "w") as fh:
        fh.write(",".join(sorted({r[0] for r in rd}, key=order_key)) + "\n")
        fh.write(",".join(sorted({r[0] for r in rh}, key=order_key)) + "\n")
        fh.write(",".join(sorted({r[0] for r in rk}, key=order_key)) + "\n")
        fh.write(",".join(sorted({r[0] for r in re_}, key=lambda c: int(c[1:]))) + "\n")
    with open(INP / "jcvi_layout", "w") as fh:
        fh.write("# y, xstart, xend, rotation, color, label, va, bed, label_va\n")
        fh.write(f"0.86, 0.11, 0.985, 0, {S.DABBI}, D, top, jcvi_dabbi.bed.gz, center\n")
        fh.write(f"0.64, 0.11, 0.985, 0, {S.SUB_A}, H, top, jcvi_hap1.bed.gz, center\n")
        fh.write(f"0.44, 0.11, 0.985, 0, {S.SUB_A2}, K, top, jcvi_hap2.bed.gz, center\n")
        fh.write(f"0.12, 0.30, 0.79, 0, {S.CURVULA}, E, bottom, jcvi_ecurv.bed.gz, center\n")
        fh.write("# edges\n")
        fh.write("e, 0, 1, jcvi_dabbi_hap1.simple\n")
        fh.write("e, 1, 2, jcvi_hap1_hap2.simple\n")
        fh.write("e, 3, 2, jcvi_hap2_ecurv.simple\n")

    # ---- Oropetium retention loci (Fig. 3d) ----
    # classify_retention.py (unchanged copy of the analysis script) reads plain text: decompress to a temp dir
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        plain = {n: gunzip_to(INP / f"{n}.gz", tmp / n) for n in
                 ("oth.bed", "subgA.bed", "subgB.bed", "oth.subgA.lifted.anchors", "oth.subgB.lifted.anchors")}
        loci = tmp / "loci_oth_v2.tsv"
        subprocess.run([sys.executable, str(INP / "classify_retention.py"), "--outgroup", "oth", "--obed",
                        plain["oth.bed"], "--abed", plain["subgA.bed"], "--bbed", plain["subgB.bed"],
                        "--anchors-a", plain["oth.subgA.lifted.anchors"], "--anchors-b",
                        plain["oth.subgB.lifted.anchors"], "--pairs", str(INP / "AB_homoeolog_pairs.tsv"),
                        "--out", str(loci)], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        gz_write(INP / "loci_oth_v2.tsv.gz", loci.read_text())
    with gzip.open(INP / "loci_oth_v2.tsv.gz", "rt") as fh:
        cls = [r["class"] for r in csv.DictReader(fh, delimiter="\t")]
    counts = {c: cls.count(c) for c in sorted(set(cls))}
    with open(INP / "class_counts.tsv") as fh:                 # analysis/fractionation_v2/hap1/class_counts.tsv
        ref = next(r for r in csv.DictReader(fh, delimiter="\t") if r["outgroup"] == "oth")
    for c, n in counts.items():
        assert int(ref[c]) == n, (c, n, ref[c])

    with open(INP / "jcvi_build_summary.tsv", "w") as fh:
        fh.write("key\tvalue\n")
        for k, v in (("dabbi_hap1_anchors", n_anch), ("dabbi_hap1_anchors_A", sum(len(b) for b in blocks
                                                                                if rank_h[b[0][1]][0][1] == "A")),
                     ("dabbi_hap1_blocks_A", sum(rank_h[b[0][1]][0][1] == "A" for b in blocks)),
                     ("dabbi_hap1_blocks", len(blocks)), ("dabbi_hap1_ortho_blocks", len(ortho)),
                     ("dabbi_hap1_ortho_anchors", sum(map(len, ortho))), ("inv_candidates_total", len(sc and [1 for x in sc.values()
                                                                                              if x["type"] == "INV"])),
                     ("inv_direction_reproducible", n_dir), ("inv_read_supported", len(inv_rows)), ("triplets", len(trip)),
                     ("triplets_drawn", len(drawn)), ("hap1_ecurv_blocks", len(eb)),
                     *((f"oth_loci_{c}", n) for c, n in counts.items()), ("oth_loci", len(cls))):
            fh.write(f"{k}\t{v}\n")
    print(open(INP / "jcvi_build_summary.tsv").read())


if __name__ == "__main__":
    main()
