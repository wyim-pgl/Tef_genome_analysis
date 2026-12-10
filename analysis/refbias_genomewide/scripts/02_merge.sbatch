#!/bin/bash
#SBATCH --job-name=rb_merge
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --array=1-3
#SBATCH --output=logs/merge_%A_%a.out
# Pool the subsampled libraries of one genotype (D 24, P37 23, P55 24) into one sorted BAM.
set -euo pipefail
W=$HOME/scratch/data/Teff/refbias_genomewide_20261118
export PATH=/data/gpfs/assoc/pgl/bin/conda/conda_envs/wasp/bin:$PATH
cd "$W"
G=$(echo D P37 P55 | cut -d' ' -f"${SLURM_ARRAY_TASK_ID}")
grep -E "^${G}C?_[0-3]_Rep[123]$" samples71.txt | sed 's#^#lib/#; s#$#.bam#' > pooled_$G.list
echo "$G libraries: $(wc -l < pooled_$G.list)"
mkdir -p pooled
samtools merge -@16 -f -b pooled_$G.list -o pooled/$G.bam
samtools index -@16 pooled/$G.bam
echo "DONE $G"
