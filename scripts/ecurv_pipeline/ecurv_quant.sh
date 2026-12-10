#!/bin/bash
#SBATCH --job-name=ecurv_quant
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=8:00:00
#SBATCH --array=1-24%12
#SBATCH --output=logs/quant_%A_%a.out
# E. curvula 24 samples -- identical steps to teff hap1_quant/quant_array.sh.
set -euo pipefail
R=$HOME/scratch/data/Teff/ref_ecurv
FQ=$HOME/scratch/data/Teff/RNASeq
W=$HOME/scratch/data/Teff/ecurv_quant
CONDA=/data/gpfs/assoc/pgl/bin/conda/conda_envs
export PATH=$CONDA/subread206/bin:$CONDA/wasp/bin:$PATH
cd "$W"
S=$(sed -n "${SLURM_ARRAY_TASK_ID}p" samples.txt)
echo "sample: $S"
mkdir -p bam counts qc
if [ ! -s bam/$S.bam ]; then
  STAR --runThreadN 16 --genomeDir "$R/index" \
       --readFilesIn "$FQ/${S}_R1.fastq.gz" "$FQ/${S}_R2.fastq.gz" \
       --readFilesCommand zcat --outSAMtype BAM Unsorted \
       --outFileNamePrefix "qc/$S." > qc/$S.star.log 2>&1
  mv "qc/$S.Aligned.out.bam" "bam/$S.bam"
fi
# strandedness is re-checked here rather than assumed from teff
for s in 0 1 2; do
  [ -s counts/$S.s$s.txt ] && continue
  featureCounts -T 16 -p --countReadPairs -s $s \
    -a "$R/ecurv.gtf" -o counts/$S.s$s.txt bam/$S.bam > counts/$S.s$s.log 2>&1
done
echo DONE
