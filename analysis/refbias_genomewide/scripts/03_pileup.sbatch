#!/bin/bash
#SBATCH --job-name=rb_pile
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --array=1-63%30
#SBATCH --output=logs/pile_%A_%a.out
# Task = genotype (3) x region (21: 20 chromosomes + all unplaced contigs).
# Allele depths at every exonic position covered in the pooled genotype BAM; streamed into a
# per-gene aggregator (no VCF kept).
set -euo pipefail
W=$HOME/scratch/data/Teff/refbias_genomewide_20261118
CONDA=/data/gpfs/assoc/pgl/bin/conda/conda_envs
export PATH=$CONDA/wasp/bin:$PATH
PY=$CONDA/teff-tests/bin/python
cd "$W"
i=$((SLURM_ARRAY_TASK_ID - 1))
G=$(echo D P37 P55 | cut -d' ' -f$(( i / 21 + 1 )))
R=$(sed -n "$(( i % 21 + 1 ))p" regions/regions.txt)
mkdir -p agg
bcftools mpileup -f $HOME/scratch/data/Teff/ref/HAP1.fa -R regions/$R.merged.bed \
    -a AD -q 50 -Q 20 -d 5000 -I --threads 2 pooled/$G.bam 2> agg/$G.$R.mpileup.err \
  | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t[%AD]\n' \
  | $PY -I scripts/agg_sites.py regions/$R.genes.bed agg/$G.$R
echo "DONE $G $R"
