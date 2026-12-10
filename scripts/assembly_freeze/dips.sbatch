#!/bin/bash
#SBATCH --job-name=af_dips
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --cpus-per-task=4
#SBATCH --mem=96G
#SBATCH --output=%x_%j.out
# Usage: sbatch dips.sbatch <scripts_dir> <hap 1|2> [steps, default all]
# Evidence collection for the three unexplained insulation dips on the final assembly (hap1 v2 + hap2 v2.2).
set -euo pipefail
source "$1/common.sh"
H=$2; STEPS=${3:-synteny,repeats,hifi,hic,lowmapq}
PYS=$P/syri/bin/python3            # pysam 0.23.3, numpy 1.26.4
O=$W/dips/hap$H; mkdir -p "$O"
H2V22=$W/v2_2/hap2/PI494237_hap2.v2_2.fa
if [ "$H" = 1 ]; then
  XW=$V2/hap1/PI494237_hap1.v2.crosswalk.tsv; FA=$H1V2; OTHER=$H2V22
  GS=$T/v2_reruns_20261004/genome_structure_v2; BED=$V2/hap1/lift/jcvi_pair.HAP1.v2.bed
else
  XW=$W/v2_2/hap2/PI494237_hap2.v2_2.crosswalk_from_v1.tsv; FA=$H2V22; OTHER=$H1V2
  GS=$W/genome_structure_v2_2; BED=$W/v2_2/hap2/jcvi_pair.HAP2.v2_2.bed
fi
"$PYS" "$1/dips.py" collect --hap "$H" --npz "$W/partB/hic_interior/pairs_v1_hap$H.npz" --crosswalk "$XW" \
  --fai "$FA.fai" --fasta "$FA" --other-fasta "$OTHER" --dabbi "$DB" --bam "$EP/hifi/hap$H/hifi.bam" \
  --pairs-gz "$EP/hic/hap$H/pairs.tsv.gz" --trf-dir "$GS/struct/h$H/trf" --rm-out "$GS/lai/h$H/h$H.fa.out" \
  --bed "$BED" --samtools "$SAM" --minimap2 "$MM" --threads 4 --steps "$STEPS" --out "$O"
sha256sum "$XW" "$FA" "$W/partB/hic_interior/pairs_v1_hap$H.npz" > "$O/inputs.sha256"
echo done
