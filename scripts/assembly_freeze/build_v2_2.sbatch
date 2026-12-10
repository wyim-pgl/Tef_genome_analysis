#!/bin/bash
#SBATCH --job-name=af_v2_2
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --cpus-per-task=2
#SBATCH --mem=64G
#SBATCH --output=%x_%j.out
# Usage: sbatch build_v2_2.sbatch <scripts_dir>
# hap2 v2.2 = v2.1 + interior relocations/detachments meeting the >=2-line standard (spec_hap2_v2_2.json).
# hap1 v2.2 = hap1 v2 (its interior scan has no candidate meeting the standard).
set -euo pipefail
source "$1/common.sh"
O=$W/v2_2; test ! -e "$O/hap2"; mkdir -p "$O"
N=$W/v2_1/hap2
"$PY" "$1/build_v2_2.py" --fasta "$N/PI494237_hap2.v2_1.fa" --agp "$N/PI494237_hap2.v2_1.agp" --spec "$1/spec_hap2_v2_2.json" \
  --gff3 "$N/PI494237_hap2.v2_1.source_annotation.gff3" --gtf "$N/HAP2.v2_1.gtf" --gtf-prefix HAP2_ \
  --bed "$N/HAP2.v2_1.bed" "$N/jcvi_pair.HAP2.v2_1.bed" \
  --chain "$V2/hap2/PI494237_hap2.v2.crosswalk.tsv" "$N/PI494237_hap2.v2_1.crosswalk_from_v2.tsv" \
  --name PI494237_hap2.v2_2 --out "$O/hap2"
mkdir -p "$O/hap1"; ln -sfn "$H1V2" "$O/hap1/PI494237_hap1.v2_2.fa"; ln -sfn "$H1V2.fai" "$O/hap1/PI494237_hap1.v2_2.fa.fai"
echo "hap1 v2.2 = hap1 v2 (no change); links only" > "$O/hap1/README"
sha256sum "$O/hap2/PI494237_hap2.v2_2.fa" "$H1V2" > "$O/sha256.txt"
echo done > "$O/hap2/COMPLETE"
