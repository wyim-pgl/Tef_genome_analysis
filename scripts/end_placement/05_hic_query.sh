#!/bin/bash
#SBATCH --job-name=ep_hicq
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --output=%x_%j.out
# Usage: sbatch 05_hic_query.sh <workdir> <hap1|hap2|pilot>
# pilot = the existing 1% hap1 name-sorted BAM (hic_qc), converted with the same parser.
set -euo pipefail
W=$1; H=$2
P=/data/gpfs/assoc/pgl/bin/conda/conda_envs
PY=$P/wasp/bin/python3
SAM=$P/wasp/bin/samtools
mkdir -p "$W/results"; cd "$W/results"
if [ "$H" = pilot ]; then
  PAIRS=$W/hic/pilot/pairs.tsv.gz; mkdir -p "$W/hic/pilot"
  [ -e "$PAIRS" ] || "$SAM" view -h $HOME/scratch/data/Teff/Teff_genome_publication/hic_qc/sample.namesort.bam \
      | "$PY" "$W/scripts/hic_pairs.py" 2> "$W/hic/pilot/pairs.stats" | gzip -c > "$PAIRS"
else
  PAIRS=$W/hic/$H/pairs.tsv.gz
fi
"$PY" "$W/scripts/hic_query.py" --pairs "$PAIRS" --regions "$W/inputs/regions.tsv" --windows "$W/inputs/hic_windows.tsv" --out-prefix "hic_$H"
echo done > COMPLETE_hic_$H
