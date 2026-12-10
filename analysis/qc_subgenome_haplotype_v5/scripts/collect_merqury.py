#!/usr/bin/env python3
"""Collect per-subgenome Merqury QV / completeness into results/merqury_by_subgenome.tsv.

Run from the repository root after copying the pronghorn outputs:
    rsync pronghorn:<W>/merqury/hap{1,2}/hap*_AB.{qv,completeness.stats} + fasta.sha256 \
          analysis/qc_subgenome_haplotype_v5/results/merqury/hap{1,2}/
Merqury writes one QV row per assembly (asm name = FASTA basename) and a 'Both' row,
and one completeness row per assembly plus 'both'.
"""
import csv
import os

R = "analysis/qc_subgenome_haplotype_v5/results"


def main() -> None:
    rows = []
    for hap in ("hap1", "hap2"):
        d = f"{R}/merqury/{hap}"
        qv, comp = {}, {}
        with open(f"{d}/{hap}_AB.qv") as fh:
            for f in csv.reader(fh, delimiter="\t"):
                # asm, k-mers only in asm, k-mers in asm total, QV, error rate
                qv[f[0]] = (int(f[1]), int(f[2]), float(f[3]), float(f[4]))
        with open(f"{d}/{hap}_AB.completeness.stats") as fh:
            for f in csv.reader(fh, delimiter="\t"):
                # asm, 'all', solid read k-mers found in asm, solid read k-mers total, %
                comp[f[0]] = (int(f[2]), int(f[3]), float(f[4]))
        for key, sub in ((f"{hap}_A", "A"), (f"{hap}_B", "B"), ("Both", "A+B")):
            ckey = "both" if key == "Both" else key
            q, c = qv[key], comp[ckey]
            rows.append({"haplotype": hap, "subgenome": sub,
                         "asm_only_kmers": q[0], "asm_kmers": q[1], "QV": q[2], "error_rate": q[3],
                         "read_solid_kmers_found": c[0], "read_solid_kmers_total": c[1],
                         "kmer_completeness_pct": c[2]})
    out = f"{R}/merqury_by_subgenome.tsv"
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print(r)


if __name__ == "__main__":
    os.makedirs(R, exist_ok=True)
    main()
