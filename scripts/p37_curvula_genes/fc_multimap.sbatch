#!/bin/bash
#SBATCH --job-name=p37cur_fcM
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --partition=cpu-s2-core-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --array=1-96%24
#SBATCH --output=logs/fcM_%A_%a.out
# Multi-mapping-inclusive recount of the canonical STAR BAMs (Q3c).
# Canonical counts (hap1_quant/quant_array.sh, ecurv_quant.sh): featureCounts -p --countReadPairs -s 0,
# default = fragments with NH>1 are NOT counted (Unassigned_MultiMapping).
# Here: the same call plus -M --fraction (each alignment of a multi-mapper gets 1/NH).
# Task 1-72 = tef (hap1_quant/samples.txt), 73-96 = curvula (ecurv_quant/samples.txt).
set -euo pipefail
T=$HOME/scratch/data/Teff
W=$T/p37_curvula_genes_20261027
export PATH=$HOME/scratch/bin/conda/conda_envs/subread206/bin:$PATH
cd "$W"; mkdir -p fcM logs
i=$SLURM_ARRAY_TASK_ID
if [ "$i" -le 72 ]; then
  S=$(sed -n "${i}p" $T/hap1_quant/samples.txt); BAM=$T/hap1_quant/bam/$S.bam; GTF=$T/ref/HAP1.gtf
else
  j=$((i - 72)); S=$(sed -n "${j}p" $T/ecurv_quant/samples.txt); BAM=$T/ecurv_quant/bam/$S.bam; GTF=$T/ref_ecurv/ecurv.gtf
fi
echo "sample $S  bam $BAM"
[ -s fcM/$S.M.txt.summary ] && { echo "exists"; exit 0; }
featureCounts -T 8 -p --countReadPairs -s 0 -M --fraction -a "$GTF" -o fcM/$S.M.txt "$BAM" > fcM/$S.M.log 2>&1
featureCounts -v 2>&1 | head -2
echo DONE
