#!/bin/bash
#SBATCH --job-name=v2_jcvi_AB
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=%x_%j.out
# Usage: sbatch jcvi_AB_v2.sbatch <scripts_dir>
# v2 analogue of ~/scratch/data/Teff/jcvi_AB.sh: subgenome = genes on v2 A / B chromosomes
# (chromosome-based, as v1: $1 ~ ^Teff1H[0-9]+A$ on the v2 lifted BED), CDS = .t1 of the v2 CDS
# re-extracted by assembly_v2 (identical to v1 for every kept transcript), jcvi catalog ortholog
# --no_strip_names, strict 1:1 (each gene once on both sides) applied to the pre-lift anchors.
set -uo pipefail
source "$1/common.sh"
JP=$P/jcvi/bin; WP=$P/wasp/bin
export PATH=$JP:$WP:$PATH
W=$R/jcvi_AB_v2; mkdir -p "$W"; cd "$W"
CDS=$V2/hap1/check/v2.cds.fa
for SG in A B; do
  awk -v s=$SG 'BEGIN{FS=OFS="\t"} $1 ~ ("^Teff1H[0-9]+" s "$")' "$LIFT1/HAP1.v2.bed" | sort -k1,1 -k2,2n > subg$SG.bed
  cut -f4 subg$SG.bed > subg$SG.ids
  $WP/seqkit grep -nrp '\.t1$' "$CDS" | $WP/seqkit replace -p '\.t1$' -r '' | $WP/seqkit grep -f subg$SG.ids > subg$SG.cds
  echo "subgenome $SG: cds=$(grep -c '>' subg$SG.cds) bed=$(wc -l < subg$SG.bed)"
  [ "$(grep -c '>' subg$SG.cds)" -eq "$(wc -l < subg$SG.bed)" ] || { echo "FAIL bed/cds mismatch $SG"; exit 1; }
done
sha256sum "$LIFT1/HAP1.v2.bed" "$CDS" subgA.bed subgB.bed subgA.cds subgB.cds > inputs.sha256
python -m jcvi.compara.catalog ortholog subgA subgB --no_strip_names --cpus=16 || { echo FAIL catalog; exit 1; }
grep -v '^#' subgA.subgB.anchors | awk -F'\t' 'NF>=2 && $1!="" {print $1"\t"$2}' | sort -u > AB_homoeolog_pairs.NOT_1to1.tsv
awk -F'\t' 'NR==FNR{a[$1]++;b[$2]++;next} a[$1]==1 && b[$2]==1' AB_homoeolog_pairs.NOT_1to1.tsv AB_homoeolog_pairs.NOT_1to1.tsv > AB_homoeolog_pairs.tsv
echo "pairs: all=$(wc -l < AB_homoeolog_pairs.NOT_1to1.tsv) strict1to1=$(wc -l < AB_homoeolog_pairs.tsv)"
rm -f *.suf *.tis *.bck *.sds *.ssp *.des *.prj
echo DONE
