#!/bin/bash
#SBATCH --job-name=rqc_subset
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --array=1-72%24
#SBATCH --output=logs/subset_%A_%a.out
# Per library (canonical STAR BAM, unsorted, hap1_quant/bam/<S>.bam), one streaming pass each:
#  (1) primary-alignment read counts per contig  -> contigs/<S>.tsv  (organellar / unplaced fraction)
#  (2) uniquely mapped (MAPQ 255) primary reads overlapping the target exons, sorted + indexed
#      -> sub/<S>.bam  (input to bcftools mpileup and gene-body coverage)
# Usage (from workdir W containing targets/targets_exons.bed): sbatch subset_bam.sbatch W
set -euo pipefail
W=$1; T=$HOME/scratch/data/Teff
export PATH=/data/gpfs/assoc/pgl/bin/conda/conda_envs/wasp/bin:$PATH
cd "$W"; mkdir -p contigs sub
S=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $T/hap1_quant/samples.txt)
B=$T/hap1_quant/bam/$S.bam
echo "sample $S"
if [ ! -s contigs/$S.tsv ]; then
  samtools view -@3 -F 0x904 "$B" | cut -f3 | awk '{c[$1]++} END{for(k in c) print k"\t"c[k]}' \
    | sort > contigs/$S.tsv.tmp && mv contigs/$S.tsv.tmp contigs/$S.tsv
fi
if [ ! -s sub/$S.bam.bai ]; then
  samtools view -@3 -u -F 0x904 -q 255 -L targets/targets_exons.bed "$B" \
    | samtools sort -@3 -m 2G -T "$W/sub/$S.tmp" -o sub/$S.bam -
  samtools index sub/$S.bam
fi
samtools flagstat sub/$S.bam | head -1
echo DONE
