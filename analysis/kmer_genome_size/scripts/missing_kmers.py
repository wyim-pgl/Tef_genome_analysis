#!/usr/bin/env python3
"""Estimate read-supported sequence absent from (or collapsed in) the assembly.

Inputs are `meryl print` outputs (k-mer<TAB>count), loaded into dicts:
  reads : high-count read k-mers (count >= threshold)
  asm   : assembly (hap1+hap2) counts for those k-mers   (intersect asm reads)
  hap1  : hap1 counts for those k-mers                   (intersect hap1 reads)
lam = 1-copy (per-haplotype) k-mer coverage from GenomeScope.

For each read k-mer with count m, the read-implied copy number in the diploid
genome is m/lam and per haplotype m/(2*lam). Deficit (bp-equivalent, since
one k-mer copy ~ one base position) is summed where reads exceed the assembly.
"""
import argparse
import json
import sys


def load(path):
    """Read a `meryl print` stream into {kmer: count}."""
    out = {}
    with open(path) as fh:
        for line in fh:
            k, c = line.split()
            out[k] = int(c)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reads", required=True)
    ap.add_argument("--asm", required=True)
    ap.add_argument("--hap1", required=True)
    ap.add_argument("--lam", type=float, required=True)
    ap.add_argument("--threshold", type=int, required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    asm, hap1 = load(a.asm), load(a.hap1)
    lam = a.lam
    tot = dict(n_kmers=0, read_copies_dip=0.0, asm_copies=0, hap1_copies=0,
               deficit_dip=0.0, deficit_hap1=0.0, absent_kmers=0,
               absent_read_copies_hap=0.0)
    # deficit by read-copy-number class (per haplotype)
    bins = [(5, 10), (10, 50), (50, 100), (100, 1000), (1000, 10**9)]
    by_bin = {f"{lo}-{hi}": dict(n_kmers=0, deficit_hap1=0.0, read_copies_hap=0.0, hap1_copies=0)
              for lo, hi in bins}
    for k, m in load(a.reads).items():
        c_asm = asm.get(k, 0)
        c_h1 = hap1.get(k, 0)
        dip = m / lam
        hap = m / (2 * lam)
        tot["n_kmers"] += 1
        tot["read_copies_dip"] += dip
        tot["asm_copies"] += c_asm
        tot["hap1_copies"] += c_h1
        tot["deficit_dip"] += max(0.0, dip - c_asm)
        d1 = max(0.0, hap - c_h1)
        tot["deficit_hap1"] += d1
        if c_asm == 0:
            tot["absent_kmers"] += 1
            tot["absent_read_copies_hap"] += hap
        for lo, hi in bins:
            if lo <= hap < hi:
                b = by_bin[f"{lo}-{hi}"]
                b["n_kmers"] += 1
                b["deficit_hap1"] += d1
                b["read_copies_hap"] += hap
                b["hap1_copies"] += c_h1
                break
    tot["deficit_dip_as_haploid"] = tot["deficit_dip"] / 2
    res = dict(lam=lam, read_count_threshold=a.threshold, totals=tot,
               by_hap_copy_class=by_bin)
    with open(a.out, "w") as fh:
        json.dump(res, fh, indent=1)
    json.dump(res, sys.stdout, indent=1)


if __name__ == "__main__":
    main()
