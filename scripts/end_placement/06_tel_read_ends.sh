#!/bin/bash
#SBATCH --job-name=ep_telends
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=%x_%j.out
# Usage: sbatch 06_tel_read_ends.sh <workdir>
set -euo pipefail
W=$1
P=/data/gpfs/assoc/pgl/bin/conda/conda_envs
export SAMTOOLS=$P/wasp/bin/samtools
PY=$P/wasp/bin/python3
cd "$W/results"
"$PY" "$W/scripts/tel_read_ends.py" --bam "$W/hifi/hap1/hifi.bam" --tel hifi_h1.tel.tsv --out telends_h1.tsv
"$PY" "$W/scripts/tel_read_ends.py" --bam "$W/hifi/hap2/hifi.bam" --tel hifi_h2.tel.tsv --out telends_h2.tsv
"$PY" "$W/scripts/tel_read_ends.py" --bam $HOME/scratch/data/Teff/genome_comparison_remaining_20260924/read_sv/dabbi_hifi.bam --tel hifi_db.tel.tsv --out telends_db.tsv
echo done > COMPLETE_telends
