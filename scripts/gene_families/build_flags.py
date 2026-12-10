#!/usr/bin/env python3
"""Per-gene annotation-quality flags for PI-494237 hap1 catalogue genes.

struct_flag_gene : gene has >=1 transcript in the exon/CDS splice-path flag set
                   (transcript_structure_followup/affected_transcripts.tsv; 1,965 genes
                   over both haplotypes, 981 in hap1)
struct_flag_rep  : the catalogue representative transcript itself is flagged
frame_flag_gene  : gene has a supplied peptide matching only an undeclared frame
                   (gene_model_integrity_v2/review_flags.tsv; 77 peptides/69 genes, hap1 35)
Usage: build_flags.py gene_map.tsv affected_transcripts.tsv review_flags.tsv out.tsv
"""
import csv
import sys

gmap, affected, review, out = sys.argv[1:5]
rows = list(csv.DictReader(open(gmap), delimiter="\t"))
own = {r["gene"]: r for r in rows if r["set"].startswith("EtefOwn")}
s_gene, s_tx = set(), set()
for r in csv.DictReader(open(affected), delimiter="\t"):
    if r["assembly"] == "PI494237_hap1":
        s_gene.add(r["gene"])
        s_tx.add(r["transcript"])
f_gene = set()
for r in csv.DictReader(open(review), delimiter="\t"):
    if r["assembly"] == "PI494237_hap1" and r["protein_match"] == "undeclared_frame_only_match":
        f_gene.add(r["gene"])
with open(out, "w") as fh:
    fh.write("gene\tset\trep_transcript\tstruct_flag_gene\tstruct_flag_rep\tframe_flag_gene\n")
    for g, r in own.items():
        fh.write(f"{g}\t{r['set']}\t{r['transcript']}\t{int(g in s_gene)}\t"
                 f"{int(r['transcript'] in s_tx)}\t{int(g in f_gene)}\n")
print(f"hap1 struct genes {len(s_gene)}; frame genes {len(f_gene)}; "
      f"catalogue genes on A/B {len(own)}; struct in set {len(s_gene & own.keys())}; "
      f"rep flagged {sum(own[g]['transcript'] in s_tx for g in own)}; "
      f"frame in set {len(f_gene & own.keys())}")
