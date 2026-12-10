#!/bin/bash
#SBATCH --job-name=p37cur_dhn
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --partition=cpu-s2-core-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=logs/dhn_%j.out
# Is the larger P37 chr6 dehydrin array (hap1: 6A 5 + 6B 6 annotated copies vs Dabbi 3 + 0) an annotation difference?
# Align the 11 P37 array proteins (dehydrin_check/q.fa) to Dabbi and own hap1 chromosomes (miniprot 0.18, pgre env)
# and count distinct genomic loci with >= 90 % query coverage on the chr6 homoeologs.
set -euo pipefail
W=$HOME/scratch/data/Teff/p37_curvula_genes_20261027
A=$HOME/scratch/data/Teff/gene_families_20261003/absence_full
MP=$HOME/scratch/bin/conda/conda_envs/pgre/bin/miniprot
cd "$W/dehydrin_check"
$MP --version
for g in dabbi_A dabbi_B own_A own_B; do
  $MP -t 8 -N 30 -p 0.3 --outs=0.3 "$A/${g}_chr.fa" q.fa > "$g.paf" 2> "$g.log"
done
echo DONE
