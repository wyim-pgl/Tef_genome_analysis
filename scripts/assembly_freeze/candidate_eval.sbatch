#!/bin/bash
#SBATCH --job-name=af_cand
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --cpus-per-task=2
#SBATCH --mem=48G
#SBATCH --output=%x_%j.out
# Usage: sbatch candidate_eval.sbatch <scripts_dir> <hap 1|2>
set -euo pipefail
source "$1/common.sh"
H=$2; O=$W/v2_2_eval; mkdir -p "$O"
XW=(--crosswalk "$V2/hap$H/PI494237_hap$H.v2.crosswalk.tsv")
FAI=$V2/hap$H/PI494237_hap$H.v2.fa.fai
if [ "$H" = 2 ]; then XW+=(--crosswalk "$W/v2_1/hap2/PI494237_hap2.v2_1.crosswalk_from_v2.tsv"); FAI=$W/v2_1/hap2/PI494237_hap2.v2_1.fa.fai; fi
"$PY" "$1/candidate_eval.py" --candidates "$1/candidates_hap$H.json" --npz "$W/partB/hic_interior/pairs_v1_hap$H.npz" \
  "${XW[@]}" --fai "$FAI" --bam "$EP/hifi/hap$H/hifi.bam" --bam-prefix HAP${H}_ --samtools "$SAM" --out "$O/eval_hap$H.json"
