#!/bin/bash
#SBATCH --job-name=ep_hifiq
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=%x_%j.out
# Usage: sbatch 04_hifi_query.sh <workdir> <h1|h2|db>
set -euo pipefail
W=$1; A=$2
P=/data/gpfs/assoc/pgl/bin/conda/conda_envs
export SAMTOOLS=$P/wasp/bin/samtools
PY=$P/wasp/bin/python3
case $A in
  h1) BAM=$W/hifi/hap1/hifi.bam; FA=$HOME/scratch/data/Teff/ref/HAP1.fa ;;
  h2) BAM=$W/hifi/hap2/hifi.bam; FA=$HOME/scratch/data/Teff/ref/HAP2.fa ;;
  db) BAM=$HOME/scratch/data/Teff/genome_comparison_remaining_20260924/read_sv/dabbi_hifi.bam; FA=$W/segaln/db.fa ;;
  *) exit 2 ;;
esac
mkdir -p "$W/results"; cd "$W/results"
"$PY" "$W/scripts/hifi_query.py" --bam "$BAM" --fasta "$FA" --fai "$FA.fai" \
  --regions "$W/inputs/regions.tsv" --asm "$A" --out-prefix "hifi_$A"
echo done > COMPLETE_hifi_$A
