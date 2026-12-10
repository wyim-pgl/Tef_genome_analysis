#!/bin/bash
#SBATCH --job-name=figS1_hic_hap2
#SBATCH --partition=cpu-s2-core-0
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --output=%x_%j.out
# Fig. S1 hap2 whole-genome 500-kb Hi-C matrix (review fix 2026-11-23). Time limit from SBATCH_TIMELIMIT (13 days).
# Usage: sbatch hic_lift_hap2.sbatch <dir holding hic_lift_hap2.py>
set -euo pipefail
T=$HOME/scratch/data/Teff
PY=/data/gpfs/assoc/pgl/bin/conda/conda_envs/wasp/bin/python
PAIRS=$T/end_placement_20261003/hic/hap2/pairs.tsv.gz
CW=$T/assembly_freeze_20261004/v2_2/hap2/PI494237_hap2.v2_2.crosswalk_from_v1.tsv
FAI=$T/assembly_freeze_20261004/v2_2/hap2/PI494237_hap2.v2_2.fa.fai
O=$T/figS1_hic_hap2_20261123/out
test ! -e "$O"
mkdir -p "$(dirname "$O")"
sha256sum "$PAIRS" "$CW" "$FAI" "$1/hic_lift_hap2.py" > "$(dirname "$O")/inputs.sha256"
"$PY" "$1/hic_lift_hap2.py" --pairs "$PAIRS" --crosswalk "$CW" --fai-v2 "$FAI" --out "$O"
echo done > "$O/COMPLETE"
