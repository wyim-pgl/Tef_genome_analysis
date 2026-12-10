#!/bin/bash
#SBATCH --job-name=kmer_attr
#SBATCH --partition=cpu-s2-core-0
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --output=logs/%x_%j.log
# Usage: sbatch 04_deficit_attribution.sh <lambda_half> <read_count_threshold>
# Locates read>hap1 deficit k-mers on hap1 chromosomes and attributes them to TRF arrays / RepeatMasker classes.
set -euo pipefail
LAM=$1; THR=$2
W=$HOME/scratch/data/Teff/kmer_genome_size_20261118
MQ=$HOME/scratch/data/Teff/assembly_freeze_20261004/partB/merqury_v2_2
GS=$HOME/scratch/data/Teff/genome_structure_20261003
export PATH=$HOME/scratch/data/Teff/qv_hifi_k21_20260924/tools/meryl-1.4.1/bin:/data/gpfs/assoc/pgl/bin/conda/conda_envs/kmer_gs/bin:$PATH
cd $W/missing
meryl print hc.meryl > hc.txt
python3 ../scripts/deficit_attribution.py select --reads hc.txt --hap1 hap1_in_hc.txt --lam $LAM --min-hap 5 --out-prefix deficit
rm -rf deficit.meryl
meryl memory=56 threads=8 count k=21 deficit.fa output deficit.meryl
# hap1 chromosomes used by genome_structure (h1_ names; lengths equal release v2 chromosomes)
meryl-lookup -bed -sequence $GS/inputs/h1.fa -mers deficit.meryl -output deficit.h1chr.bed
wc -l deficit.h1chr.bed
python3 ../scripts/deficit_attribution.py attribute --tsv deficit.tsv --fasta $GS/inputs/h1.fa \
  --bed deficit.h1chr.bed --trf-dir $GS/struct/h1/trf --rm-out $GS/lai/h1/h1.fa.out --out deficit_attribution.json
rm -f hc.txt deficit.h1chr.bed
echo done
