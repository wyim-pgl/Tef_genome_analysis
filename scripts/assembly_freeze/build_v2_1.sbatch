#!/bin/bash
#SBATCH --job-name=af_v2_1
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --cpus-per-task=2
#SBATCH --mem=64G
#SBATCH --output=%x_%j.out
# Usage: sbatch build_v2_1.sbatch <scripts_dir>
# hap2 v2.1 = v2 with h2tg000113l's unique middle (34,736 bp) spliced into the 29l collapse and its
# redundant flanks + 5' gap dropped (spec_hap2_v2_1.json). hap1 v2.1 = hap1 v2 (unchanged; linked).
set -euo pipefail
source "$1/common.sh"
O=$W/v2_1; test ! -e "$O/hap2"; mkdir -p "$O"
L=$V2/hap2/lift
"$PY" "$1/build_v2_1.py" --fasta "$H2V2" --agp "$V2/hap2/PI494237_hap2.v2.agp" --spec "$1/spec_hap2_v2_1.json" \
  --gff3 "$L/PI494237_hap2.v2.source_annotation.gff3" --gtf "$L/HAP2.v2.gtf" --gtf-prefix HAP2_ \
  --bed "$L/HAP2.v2.bed" "$L/jcvi_pair.HAP2.v2.bed" --name PI494237_hap2.v2_1 --out "$O/hap2"
cd "$O/hap2"
cat "$L/PI494237_hap2.v2.source_annotation.gff3.organelle_removed" PI494237_hap2.v2_1.source_annotation.gff3.redundant_removed \
  > removed_organellar_plus_redundant.gff3
mkdir -p "$O/hap1"; ln -sfn "$H1V2" "$O/hap1/PI494237_hap1.v2_1.fa"; ln -sfn "$H1V2.fai" "$O/hap1/PI494237_hap1.v2_1.fa.fai"
echo "hap1 v2.1 = hap1 v2 (no change); links only" > "$O/hap1/README"
sha256sum "$O/hap2/PI494237_hap2.v2_1.fa" "$H1V2" > "$O/sha256.txt"
echo done > "$O/hap2/COMPLETE"
