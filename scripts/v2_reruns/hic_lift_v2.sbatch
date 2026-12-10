#!/bin/bash
#SBATCH --job-name=v2_hic_lift
#SBATCH --partition=cpu-s2-core-0
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --output=%x_%j.out
# Usage: sbatch hic_lift_v2.sbatch <scripts_dir>
# Full Hi-C pairs (end_placement 6186827, 321.9 M both-mapped pairs on v1 hap1) lifted to v2 via the
# exact crosswalk; no remapping. See hic_lift_v2.py.
set -euo pipefail
source "$1/common.sh"
PY=$P/wasp/bin/python
PAIRS=$T/end_placement_20261003/hic/hap1/pairs.tsv.gz
O=$R/hic_full_lift_v2
test ! -e "$O"
sha256sum "$V2/hap1/PI494237_hap1.v2.crosswalk.tsv" "$1/hic_lift_v2.py" > $R/hic_full_lift_v2.inputs.sha256
"$PY" "$1/hic_lift_v2.py" --pairs "$PAIRS" --crosswalk "$V2/hap1/PI494237_hap1.v2.crosswalk.tsv" \
   --fai-v1 "$T/ref/HAP1.fa.fai" --fai-v2 "$H1V2.fai" --out "$O"
echo done > "$O/COMPLETE"
