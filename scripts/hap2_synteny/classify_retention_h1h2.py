#!/usr/bin/env python3
"""Classify outgroup-anchored ancestral loci as retained in teff A, B, both or neither.

For one diploid outgroup O, MCScan (jcvi) blocks O-vs-subgenome A and O-vs-subgenome B
are read from the *.lifted.anchors files.  Every outgroup gene g that lies inside the
outgroup span of at least one A block AND at least one B block on a homoeologous
teff chromosome pair (Teff[12]HnA / Teff1HnB) is an ancestral locus.

Per subgenome a locus is
  present  - g is an anchor of a covering block, or the canonical 1:1 homoeolog of
             the other subgenome's anchored gene sits on the homoeologous chromosome
  gap      - g is not anchored, but the covering block has anchored outgroup genes on
             BOTH sides of g within `flank` outgroup-gene positions (syntenic gap)
  edge     - covered, but flanks missing / too far (block-edge; unresolved)

Classes: both | A_only | B_only | neither (gap in both) | unresolved (present + edge).
A_only / B_only loci carry the interval of the other subgenome between the two teff genes
anchored to the flanking outgroup genes; this interval is later searched with miniprot.
"""
from __future__ import annotations

import argparse
import re
import sys
from bisect import bisect_left, bisect_right
from collections import defaultdict

CHR_RE = re.compile(r"^(?:HAP[12]_)?(?:Teff[12]H)?(\d+)([AB])$")  # hap1 Teff1HnA or Dabbi nA


def read_bed(path):
    genes = {}
    rows = []
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 4:
                continue
            rows.append((f[0], int(f[1]), int(f[2]), f[3]))
    rows.sort(key=lambda r: (r[0], r[1], r[2], r[3]))
    idx = defaultdict(int)
    for c, s, e, g in rows:
        if g in genes:
            raise ValueError(f"duplicate gene {g} in {path}")
        genes[g] = (c, idx[c], s, e)
        idx[c] += 1
    return genes


def read_blocks(path):
    """Return list of blocks; each block = list of (outgroup_gene, teff_gene)."""
    blocks, cur = [], []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                if cur:
                    blocks.append(cur)
                cur = []
                continue
            f = line.split()
            if len(f) >= 2:
                cur.append((f[0], f[1]))
    if cur:
        blocks.append(cur)
    return blocks


def read_pairs(path):
    a2b, b2a = {}, {}
    with open(path) as fh:
        for line in fh:
            f = line.split()
            if len(f) >= 2:
                a2b[f[0]] = f[1]
                b2a[f[1]] = f[0]
    return a2b, b2a


def chr_key(chrom):
    m = CHR_RE.match(chrom)
    return (int(m.group(1)), m.group(2)) if m else None


def build_blocks(raw_blocks, obed, tbed):
    """Convert raw blocks to dicts keyed on outgroup chromosome."""
    out = defaultdict(list)
    dropped = 0
    for blk in raw_blocks:
        rows = [(obed[o], tbed[t], o, t) for o, t in blk if o in obed and t in tbed]
        if not rows:
            dropped += 1
            continue
        ochrs = {r[0][0] for r in rows}
        tchrs = {r[1][0] for r in rows}
        if len(ochrs) != 1 or len(tchrs) != 1:
            dropped += 1
            continue
        tk = chr_key(next(iter(tchrs)))
        if tk is None:
            dropped += 1
            continue
        anchors = sorted((r[0][1], r[2], r[3]) for r in rows)
        out[next(iter(ochrs))].append({
            "tnum": tk[0], "sub": tk[1], "tchr": next(iter(tchrs)),
            "lo": anchors[0][0], "hi": anchors[-1][0],
            "opos": [a[0] for a in anchors],
            "anchor_of": {a[1]: a[2] for a in anchors},
            "teff_at": [a[2] for a in anchors],
        })
    return out, dropped


def locus_status(gene, oi, blocks, flank):
    """Best status of outgroup gene in a list of covering blocks of one subgenome
    on one teff chromosome number.  Returns (status, teff_gene, interval)."""
    best = ("edge", None, None, 10**9)
    for b in blocks:
        if gene in b["anchor_of"]:
            return ("present", b["anchor_of"][gene], None)
        li = bisect_right(b["opos"], oi) - 1
        ri = bisect_left(b["opos"], oi)
        if li < 0 or ri >= len(b["opos"]):
            continue
        dl, dr = oi - b["opos"][li], b["opos"][ri] - oi
        if dl <= flank and dr <= flank and dl + dr < best[3]:
            best = ("gap", None, (b["tchr"], b["teff_at"][li], b["teff_at"][ri]), dl + dr)
    return best[:3]


def classify(obed, tbed, blocks_a, blocks_b, a2b, b2a, flank):
    by_chr = defaultdict(list)
    for g, (c, i, _s, _e) in obed.items():
        by_chr[c].append((i, g))
    results = []
    for c, glist in by_chr.items():
        ba, bb = blocks_a.get(c, []), blocks_b.get(c, [])
        for oi, g in sorted(glist):
            cov = defaultdict(lambda: {"A": [], "B": []})
            for sub, bl in (("A", ba), ("B", bb)):
                for b in bl:
                    if b["lo"] <= oi <= b["hi"]:
                        cov[b["tnum"]][sub].append(b)
            cands = []
            for n, d in cov.items():
                if not d["A"] or not d["B"]:
                    continue
                sa = locus_status(g, oi, d["A"], flank)
                sb = locus_status(g, oi, d["B"], flank)
                # homoeolog rescue through canonical strict 1:1 pairs
                if sa[0] == "present" and sb[0] != "present":
                    p = a2b.get(sa[1])
                    if p and p in tbed and chr_key(tbed[p][0]) == (n, "B"):
                        sb = ("present", p, None)
                if sb[0] == "present" and sa[0] != "present":
                    p = b2a.get(sb[1])
                    if p and p in tbed and chr_key(tbed[p][0]) == (n, "A"):
                        sa = ("present", p, None)
                npres = (sa[0] == "present") + (sb[0] == "present")
                cands.append((npres, n, sa, sb))
            if not cands:
                continue
            cands.sort(key=lambda x: -x[0])
            if len(cands) > 1 and cands[0][0] == cands[1][0] and cands[0][1] != cands[1][1]:
                cls, n, sa, sb = "ambiguous_pair", cands[0][1], cands[0][2], cands[0][3]
            else:
                _np, n, sa, sb = cands[0]
                cls = call(sa[0], sb[0])
            interval = sb[2] if cls == "A_only" else sa[2] if cls == "B_only" else None
            results.append({
                "og_gene": g, "og_chr": c, "og_idx": oi, "pair": n, "class": cls,
                "A_status": sa[0], "B_status": sb[0],
                "A_gene": sa[1] or "", "B_gene": sb[1] or "",
                "gap_chr": interval[0] if interval else "",
                "gap_left_gene": interval[1] if interval else "",
                "gap_right_gene": interval[2] if interval else "",
            })
    return results


def call(a, b):
    if a == "present" and b == "present":
        return "both"
    if a == "present" and b == "gap":
        return "A_only"
    if b == "present" and a == "gap":
        return "B_only"
    if a == "gap" and b == "gap":
        return "neither"
    return "unresolved"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--outgroup", required=True)
    ap.add_argument("--obed", required=True)
    ap.add_argument("--abed", required=True)
    ap.add_argument("--bbed", required=True)
    ap.add_argument("--anchors-a", required=True)
    ap.add_argument("--anchors-b", required=True)
    ap.add_argument("--pairs", required=True)
    ap.add_argument("--flank", type=int, default=10)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)

    obed = read_bed(a.obed)
    tbed = read_bed(a.abed)
    tbed.update(read_bed(a.bbed))
    a2b, b2a = read_pairs(a.pairs)
    blocks_a, da = build_blocks(read_blocks(a.anchors_a), obed, tbed)
    blocks_b, db = build_blocks(read_blocks(a.anchors_b), obed, tbed)
    res = classify(obed, tbed, blocks_a, blocks_b, a2b, b2a, a.flank)
    cols = ["og_gene", "og_chr", "og_idx", "pair", "class", "A_status", "B_status",
            "A_gene", "B_gene", "gap_chr", "gap_left_gene", "gap_right_gene"]
    with open(a.out, "w") as fh:
        fh.write("outgroup\t" + "\t".join(cols) + "\n")
        for r in res:
            fh.write(a.outgroup + "\t" + "\t".join(str(r[k]) for k in cols) + "\n")
    counts = defaultdict(int)
    for r in res:
        counts[r["class"]] += 1
    print(f"{a.outgroup}: blocks A={sum(map(len, blocks_a.values()))} (dropped {da}) "
          f"B={sum(map(len, blocks_b.values()))} (dropped {db}); loci={len(res)} "
          + " ".join(f"{k}={v}" for k, v in sorted(counts.items())), file=sys.stderr)


if __name__ == "__main__":
    main()
