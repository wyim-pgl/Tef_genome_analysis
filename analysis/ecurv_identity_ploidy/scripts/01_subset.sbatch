#!/bin/bash
#SBATCH --job-name=ecid_subset
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --array=1-24
#SBATCH --output=logs/subset_%A_%a.out
# Per E. curvula library (canonical STAR BAM on CERZOS, unsorted): primary, uniquely mapped
# (MAPQ 255) reads over the target exons, sorted + indexed -> sub/<S>.bam.
# Same recipe as scripts/replicate_qc/subset_bam.sbatch (tef).
# Usage (from workdir W containing targets/targets_exons.bed): sbatch 01_subset.sbatch W
set -euo pipefail
W=$1; T=$HOME/scratch/data/Teff
export PATH=/data/gpfs/assoc/pgl/bin/conda/conda_envs/wasp/bin:$PATH
cd "$W"; mkdir -p sub
S=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $T/ecurv_quant/samples.txt)
B=$T/ecurv_quant/bam/$S.bam
echo "sample $S"
if [ ! -s sub/$S.bam.bai ]; then
  samtools view -@3 -u -F 0x904 -q 255 -L targets/targets_exons.bed "$B" \
    | samtools sort -@3 -m 2G -T "$W/sub/$S.tmp" -o sub/$S.bam -
  samtools index sub/$S.bam
fi
samtools flagstat sub/$S.bam | head -1
echo DONE
