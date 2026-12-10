#!/usr/bin/env python3
"""Collect A_only / B_only loci from classify_retention.py outputs into a non-redundant
query-protein x syntenic-gap-interval table for the miniprot genomic check.

Interval = span from the first to the last of the two flanking teff genes (anchored to the
outgroup genes flanking the missing locus) on the subgenome lacking the copy, padded by
--pad bp.  Target chromosome names receive the HAP1_ prefix used in ref/HAP1.fa.
"""
import argparse
import csv
import sys

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from classify_retention import read_bed  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--abed", required=True)
    ap.add_argument("--bbed", required=True)
    ap.add_argument("--pad", type=int, default=5000)
    ap.add_argument("--max-span", type=int, default=2_000_000)
    ap.add_argument("--out", required=True)
    ap.add_argument("loci", nargs="+")
    a = ap.parse_args(argv)
    tbed = read_bed(a.abed)
    tbed.update(read_bed(a.bbed))
    seen = {}
    too_long = 0
    for path in a.loci:
        with open(path) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r["class"] not in ("A_only", "B_only"):
                    continue
                q = r["A_gene"] if r["class"] == "A_only" else r["B_gene"]
                lg, rg = tbed[r["gap_left_gene"]], tbed[r["gap_right_gene"]]
                s = min(lg[2], rg[2]) - a.pad
                e = max(lg[3], rg[3]) + a.pad
                if e - s > a.max_span:
                    too_long += 1
                    continue
                key = (q, r["gap_chr"], max(0, s), e)
                seen.setdefault(key, set()).add(r["outgroup"])
    with open(a.out, "w") as fh:
        fh.write("interval_id\tquery_gene\ttarget_chr\tstart\tend\toutgroups\n")
        for i, (k, ogs) in enumerate(sorted(seen.items())):
            q, c, s, e = k
            fh.write(f"iv{i:05d}\t{q}\tHAP1_{c}\t{s}\t{e}\t{','.join(sorted(ogs))}\n")
    print(f"intervals={len(seen)} skipped_span>{a.max_span}={too_long}", file=sys.stderr)


if __name__ == "__main__":
    main()
