#!/usr/bin/env python3
"""Convert OrthoFinder MCL Orthogroups.txt (written before the gene-tree stage) to the
Orthogroups.tsv layout, dropping single-gene clusters (OrthoFinder lists those as
unassigned). Used so analysis could start while gene trees were still running; the
final Orthogroups/Orthogroups.tsv is compared against this file afterwards.
Usage: orthogroups_txt_to_tsv.py <Orthogroups.txt> <gene_map.tsv> <out.tsv>
"""
import collections
import csv
import sys

SETS = ["EtefOwnA", "EtefOwnB", "EtefDabbiA", "EtefDabbiB", "ecu", "oth", "zjn", "sbi", "sit", "osa"]
txt, gmap_p, out_p = sys.argv[1:4]
gm = {r["gene"]: r["set"] for r in csv.DictReader(open(gmap_p), delimiter="\t")}
n = 0
with open(out_p, "w") as out:
    out.write("Orthogroup\t" + "\t".join(SETS) + "\n")
    for line in open(txt):
        og, genes = line.rstrip("\n").split(": ", 1)
        genes = genes.split()
        if len(genes) < 2:
            continue
        d = collections.defaultdict(list)
        for g in genes:
            d[gm[g]].append(g)  # KeyError = gene not in gene_map: fail loudly
        out.write(og + "\t" + "\t".join(", ".join(d[s]) for s in SETS) + "\n")
        n += 1
print(f"{n} orthogroups written")
