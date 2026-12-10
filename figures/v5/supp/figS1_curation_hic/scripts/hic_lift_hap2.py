#!/usr/bin/env python3
"""Whole-genome 500-kb Hi-C contact matrix for curated hap2 (v2.2), for Fig. S1 (review fix, 2026-11-23).

Same procedure as the hap1 matrix of Fig. 1c (pronghorn v2_reruns_20261004/scripts/hic_lift_v2.py, which wrote
analysis/hic_qc_v2/full_lift/contacts_500kb_v2.tsv), applied to hap2: the full hap2 Hi-C pairs table
(end_placement_20261003/hic/hap2/pairs.tsv.gz; one line per read pair, both primary ends mapped to archived
hap2 v1, ``chr1 pos1 mapq1 chr2 pos2 mapq2``, 0-based, ids ``HAP2_Teff2H1A``) is lifted to hap2 v2.2 through the
base-exact crosswalk (PI494237_hap2.v2_2.crosswalk_from_v1.tsv; parts with v2_file == genome; ends on removed
sequence dropped). Filters as for hap1: both ends MAPQ >= 30; exact-coordinate dedup on the unordered
(chr, pos) pair (no strand in the table); unbalanced counts. Stdlib + numpy only.

Outputs (--out, must not exist): contacts_500kb_hap2_v2_2.tsv (upper triangle, bin1 bin2 pairs),
bins_hap2_v2_2.tsv, qc.json.
"""
import argparse
import bisect
import csv
import gzip
import json
import re
import sys
from array import array
from pathlib import Path

CHR_RX = re.compile(r"^(?:HAP2_)?Teff2H(\d+)([AB])$")
POS_BITS, CHR_BITS, BIN = 26, 5, 500_000


def chrom_order(names):
    keyed = sorted(((int(m.group(1)), m.group(2)), n) for n in names if (m := CHR_RX.match(n)))
    return [n for _, n in keyed]


def load_crosswalk(path):
    lift = {}
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["v2_file"] != "genome":
                continue
            lift.setdefault(r["v1_seq"], []).append(
                (int(r["v1_start"]) - 1, int(r["v1_end"]), r["v2_seq"], int(r["v2_start"]), int(r["v2_end"]),
                 r["rel"]))
    starts = {}
    for k, v in lift.items():
        v.sort()
        starts[k] = [x[0] for x in v]
    return lift, starts


def lift_pos(seq, p, lift, starts):
    rows = lift.get(seq)
    if rows is None:
        return None
    i = bisect.bisect_right(starts[seq], p) - 1
    if i < 0:
        return None
    s0, e0, v2s, a, b, rel = rows[i]
    if p >= e0:
        return None
    off = p - s0
    return (v2s, a - 1 + off) if rel == "+" else (v2s, b - 1 - off)


def encode(c1, p1, c2, p2):
    if (c1, p1) > (c2, p2):
        c1, p1, c2, p2 = c2, p2, c1, p1
    return (((c1 << POS_BITS | p1) << CHR_BITS | c2) << POS_BITS) | p2


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pairs", required=True)
    ap.add_argument("--crosswalk", required=True)
    ap.add_argument("--fai-v2", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--mapq", type=int, default=30)
    a = ap.parse_args()
    import numpy as np
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=False)
    with open(a.fai_v2) as fh:
        len2 = {l.split("\t")[0]: int(l.split("\t")[1]) for l in fh}
    ch2 = chrom_order(len2)
    assert len(ch2) == 20, ch2
    i2 = {c: k for k, c in enumerate(ch2)}
    lift, starts = load_crosswalk(a.crosswalk)
    print("id samples: v2 fai", ch2[:2], "| crosswalk", sorted(lift)[:2], file=sys.stderr)
    keys = array("q")
    c = dict(lines=0, both_mapq=0, end_removed=0, end_unplaced_v2=0, v2_both_chr=0)
    with gzip.open(a.pairs, "rt") as fh:
        for line in fh:
            c["lines"] += 1
            s1, q1, m1, s2, q2, m2 = line.rstrip("\n").split("\t")
            if c["lines"] == 1:
                print("id samples: pairs", s1, s2, file=sys.stderr)
            if int(m1) < a.mapq or int(m2) < a.mapq:
                continue
            c["both_mapq"] += 1
            n1, n2 = s1[5:] if s1.startswith("HAP2_") else s1, s2[5:] if s2.startswith("HAP2_") else s2
            l1, l2 = lift_pos(n1, int(q1), lift, starts), lift_pos(n2, int(q2), lift, starts)
            if l1 is None or l2 is None:
                c["end_removed"] += 1
                continue
            if l1[0] in i2 and l2[0] in i2:
                c["v2_both_chr"] += 1
                keys.append(encode(i2[l1[0]], l1[1], i2[l2[0]], l2[1]))
            else:
                c["end_unplaced_v2"] += 1
    u = np.unique(np.frombuffer(keys, dtype=np.int64))
    pm, cm = (1 << POS_BITS) - 1, (1 << CHR_BITS) - 1
    p2, c2 = u & pm, (u >> POS_BITS) & cm
    p1, c1 = (u >> (POS_BITS + CHR_BITS)) & pm, (u >> (2 * POS_BITS + CHR_BITS)) & cm
    c["v2_unique_matrix_pairs"], c["v2_cis"], c["v2_trans"] = int(u.size), int((c1 == c2).sum()), int((c1 != c2).sum())
    offs, n = [], 0
    for ch in ch2:
        offs.append(n)
        n += -(-len2[ch] // BIN)
    offs = np.array(offs, dtype=np.int64)
    i, j = offs[c1] + p1 // BIN, offs[c2] + p2 // BIN
    m = np.zeros((n, n), dtype=np.int64)
    np.add.at(m, (np.minimum(i, j), np.maximum(i, j)), 1)
    ii, jj = np.nonzero(m)
    with open(out / "contacts_500kb_hap2_v2_2.tsv", "w") as fh:
        fh.write("bin1\tbin2\tpairs\n")
        for x, y in zip(ii.tolist(), jj.tolist()):
            fh.write(f"{x}\t{y}\t{m[x, y]}\n")
    with open(out / "bins_hap2_v2_2.tsv", "w") as fh:
        fh.write("bin\tseqid\tstart0\tend0\n")
        b = 0
        for ch in ch2:
            for s in range(0, len2[ch], BIN):
                fh.write(f"{b}\t{ch}\t{s}\t{min(s + BIN, len2[ch])}\n")
                b += 1
    (out / "qc.json").write_text(json.dumps(dict(
        counts=c, mapq=a.mapq, bin=BIN, chromosomes_v2=ch2, pairs=a.pairs, crosswalk=a.crosswalk,
        dedup="exact unordered (chr,pos) pair, no strand in input table",
        lift="crosswalk W/N parts with v2_file==genome; removed sequence dropped"), indent=2) + "\n")
    print(json.dumps(c), file=sys.stderr)


if __name__ == "__main__":
    main()
