#!/bin/bash
#SBATCH --job-name=rb_sub
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --array=1-71%24
#SBATCH --output=logs/sub_%A_%a.out
# Per library: keep primary, properly paired, STAR-unique (MAPQ 255) pairs, subsample 25 %
# (seed 42), coordinate-sort. Input: the canonical unsorted STAR hap1 BAMs used for the counts.
set -euo pipefail
W=$HOME/scratch/data/Teff/refbias_genomewide_20261118
export PATH=/data/gpfs/assoc/pgl/bin/conda/conda_envs/wasp/bin:$PATH
cd "$W"
S=$(sed -n "${SLURM_ARRAY_TASK_ID}p" samples71.txt)
IN=$HOME/scratch/data/Teff/hap1_quant/bam/$S.bam
mkdir -p lib
samtools view -u -@4 -s 42.25 -q 255 -f 2 -F 0x904 "$IN" \
  | samtools sort -@8 -m 2G -T "lib/$S.tmp" -o "lib/$S.bam" -
samtools index "lib/$S.bam"
echo "DONE $S $(samtools idxstats lib/$S.bam | awk '{s+=$3} END{print s}')"
