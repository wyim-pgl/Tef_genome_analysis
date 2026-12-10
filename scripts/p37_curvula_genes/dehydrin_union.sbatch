#!/bin/bash
#SBATCH --job-name=p37cur_dunion
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --partition=cpu-s2-core-0
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --output=logs/dunion_%j.out
# Coordinator check (2026-10-27): non-double-counted chr6 dehydrin array totals.
# One SAF meta-feature per array = union of all member exons (HAP1.gtf); featureCounts counts each fragment at most
# once per meta-feature. Same -p --countReadPairs -s 0 as canonical; run without -M (unique) and with -M --fraction.
# Libraries: all T3 tef libraries (18).
set -euo pipefail
T=$HOME/scratch/data/Teff
W=$T/p37_curvula_genes_20261027
export PATH=$HOME/scratch/bin/conda/conda_envs/subread206/bin:$PATH
cd "$W"; mkdir -p dehydrin_union
$HOME/scratch/bin/conda/conda_envs/teff-tests/bin/python - <<'PY'
import re
arr = {"chr6A_dhn": ["Teff1H6A_11870","Teff1H6A_11900","Teff1H6A_11910","Teff1H6A_11920","Teff1H6A_11930"],
       "chr6B_dhn": ["Teff1H6B_09880","Teff1H6B_09890","Teff1H6B_09900","Teff1H6B_09910","Teff1H6B_09920","Teff1H6B_09930"]}
g2a = {g: a for a, gs in arr.items() for g in gs}
out = open("dehydrin_union/arrays.saf", "w"); out.write("GeneID\tChr\tStart\tEnd\tStrand\n")
gene_out = open("dehydrin_union/genes.saf", "w"); gene_out.write("GeneID\tChr\tStart\tEnd\tStrand\n")
for l in open("../ref/HAP1.gtf"):
    f = l.rstrip("\n").split("\t")
    if len(f) < 9 or f[2] != "exon": continue
    g = re.search(r'gene_id "([^"]+)"', f[8]).group(1)
    if g in g2a:
        out.write(f"{g2a[g]}\t{f[0]}\t{f[3]}\t{f[4]}\t{f[6]}\n")
        gene_out.write(f"{g}\t{f[0]}\t{f[3]}\t{f[4]}\t{f[6]}\n")
PY
BAMS=$(for s in $(grep -E "_3_Rep" $T/hap1_quant/samples.txt); do echo $T/hap1_quant/bam/$s.bam; done)
featureCounts -T 16 -p --countReadPairs -s 0 -F SAF -a dehydrin_union/arrays.saf -o dehydrin_union/arrays_unique.txt $BAMS
featureCounts -T 16 -p --countReadPairs -s 0 -M --fraction -F SAF -a dehydrin_union/arrays.saf -o dehydrin_union/arrays_fraction.txt $BAMS
# per gene, overlaps allowed (-O): how many fragments are shared between overlapping models
featureCounts -T 16 -p --countReadPairs -s 0 -O -F SAF -a dehydrin_union/genes.saf -o dehydrin_union/genes_unique_O.txt $BAMS
featureCounts -T 16 -p --countReadPairs -s 0 -F SAF -a dehydrin_union/genes.saf -o dehydrin_union/genes_unique_noO.txt $BAMS
echo DONE
