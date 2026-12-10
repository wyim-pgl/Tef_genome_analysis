#!/bin/bash
#SBATCH --job-name=ep_hicint
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --output=%x_%j.out
# Usage: sbatch 05b_hic_interim.sh <workdir> <hap1|hap2>
# Interim query of the pairs file while mapping is still running (snapshot copy, truncated tail ignored).
set -euo pipefail
W=$1; H=$2
PY=/data/gpfs/assoc/pgl/bin/conda/conda_envs/wasp/bin/python3
mkdir -p "$W/results"; cd "$W/results"
cp "$W/hic/$H/pairs.tsv.gz" "$W/hic/$H/interim_snapshot.tsv.gz"
"$PY" "$W/scripts/hic_query.py" --pairs "$W/hic/$H/interim_snapshot.tsv.gz" --allow-truncated \
  --regions "$W/inputs/regions.tsv" --out-prefix "hic_${H}_interim"
rm "$W/hic/$H/interim_snapshot.tsv.gz"
echo done > COMPLETE_hic_${H}_interim
