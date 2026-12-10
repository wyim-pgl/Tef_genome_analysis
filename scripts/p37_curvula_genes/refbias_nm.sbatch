#!/bin/bash
#SBATCH --job-name=p37cur_nm
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --partition=cpu-s2-core-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --array=1-6
#SBATCH --output=logs/nm_%A_%a.out
# Reference-bias check: T0 well-watered control libraries, two replicates per genotype.
set -euo pipefail
T=$HOME/scratch/data/Teff
W=$T/p37_curvula_genes_20261027
ENV=$HOME/scratch/bin/conda/conda_envs
LIBS=(DC_0_Rep1 DC_0_Rep2 P37C_0_Rep1 P37C_0_Rep2 P55C_0_Rep1 P55C_0_Rep2)
S=${LIBS[$((SLURM_ARRAY_TASK_ID - 1))]}
cd "$W"; mkdir -p sorted nm
if [ ! -s sorted/$S.bam.bai ]; then
  $ENV/timecourse/bin/samtools sort -@ 8 -m 2G -T sorted/$S.tmp -o sorted/$S.bam $T/hap1_quant/bam/$S.bam
  $ENV/timecourse/bin/samtools index sorted/$S.bam
fi
$ENV/teff-tests/bin/python scripts/refbias_nm.py sorted/$S.bam tandem/genes.tsv.gz nm/$S.tsv
echo DONE $S
