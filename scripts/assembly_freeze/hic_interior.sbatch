#!/bin/bash
#SBATCH --job-name=af_hic_int
#SBATCH --partition=cpu-s2-core-0
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --cpus-per-task=4
#SBATCH --mem=96G
#SBATCH --output=%x_%j.out
# Usage: sbatch hic_interior.sbatch <scripts_dir> <hap 1|2> <tag v1|v2|v2_1|v2_2> [crosswalk: v2->v2.1 | v1->v2.2] [agp] [fai]
# Full Hi-C (end_placement 6186827 / 6186832 pairs, v1 coordinates) -> unique MAPQ30 chromosome pairs
# (extract once per haplotype) -> lift to the scanned assembly -> interior scan. v1 = positive control.
set -euo pipefail
source "$1/common.sh"
H=$2; TAG=$3
O=$W/partB/hic_interior; mkdir -p "$O"
NPZ=$O/pairs_v1_hap$H.npz
if [ ! -s "$NPZ" ]; then
  "$PY" "$1/hic_interior.py" extract --pairs "$EP/hic/hap$H/pairs.tsv.gz" --out "$NPZ.tmp.npz" > "$O/extract_hap$H.json"
  mv "$NPZ.tmp.npz" "$NPZ"
fi
XW=$V2/hap$H/PI494237_hap$H.v2.crosswalk.tsv
OUT=$O/hap${H}_$TAG; test ! -e "$OUT"
case $TAG in
  v1) "$PY" "$1/hic_interior.py" scan --pairs "$NPZ" --fai "$T/ref/HAP$H.fa.fai" --v1-components "$XW" --out "$OUT" ;;
  v2) "$PY" "$1/hic_interior.py" scan --pairs "$NPZ" --crosswalk "$XW" --fai "$V2/hap$H/PI494237_hap$H.v2.fa.fai" \
        --agp "$V2/hap$H/PI494237_hap$H.v2.agp" --out "$OUT" ;;
  v2_1) "$PY" "$1/hic_interior.py" scan --pairs "$NPZ" --crosswalk "$XW" --crosswalk "$4" --fai "$6" --agp "$5" --out "$OUT" ;;
  v2_2) "$PY" "$1/hic_interior.py" scan --pairs "$NPZ" --crosswalk "$4" --fai "$6" --agp "$5" --out "$OUT" ;;   # $4 = composite v1->v2.2
  *) exit 2 ;;
esac
echo done > "$OUT/COMPLETE"
