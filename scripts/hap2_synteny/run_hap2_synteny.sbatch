#!/bin/bash
#SBATCH --job-name=hap2_synteny_v2_2
#SBATCH --partition=cpu-s2-core-0
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=%x_%j.out
set -euo pipefail

JP=/data/gpfs/assoc/pgl/bin/conda/conda_envs/jcvi/bin
WP=/data/gpfs/assoc/pgl/bin/conda/conda_envs/wasp/bin
export PATH=$JP:$WP:$PATH

T=/data/gpfs/home/wyim/scratch/data/Teff
W=$T/hap2_synteny_20261204
mkdir -p "$W"
cd "$W"

BED2=$T/assembly_freeze_20261004/v2_2/hap2/jcvi_pair.HAP2.v2_2.bed
CDS2=$T/jcvi_pair/HAP2.cds
OTH=$T/v2_reruns_20261004/mcscan_outgroups_v2/oth

for SG in A B; do
  awk -v s=$SG 'BEGIN{FS=OFS="\t"} $1 ~ ("^Teff2H[0-9]+" s "$")' "$BED2" | sort -k1,1 -k2,2n > hap2_subg$SG.bed
  cut -f4 hap2_subg$SG.bed > hap2_subg$SG.ids
  seqkit grep -f hap2_subg$SG.ids "$CDS2" > hap2_subg$SG.cds
  echo "hap2 subgenome $SG: cds=$(grep -c '>' hap2_subg$SG.cds) bed=$(wc -l < hap2_subg$SG.bed)"
  [ "$(grep -c '>' hap2_subg$SG.cds)" -eq "$(wc -l < hap2_subg$SG.bed)" ] || { echo "FAIL bed/cds mismatch $SG"; exit 1; }
done

ln -sf "$OTH/oth.bed" oth.bed
ln -sf "$OTH/oth.cds" oth.cds
sha256sum "$BED2" "$CDS2" "$OTH/oth.bed" "$OTH/oth.cds" hap2_subgA.bed hap2_subgB.bed > inputs.sha256

python -m jcvi.compara.catalog ortholog hap2_subgA hap2_subgB --no_strip_names --cpus=16
grep -v '^#' hap2_subgA.hap2_subgB.anchors | awk -F'\t' 'NF>=2 && $1!="" {print $1"\t"$2}' | sort -u > hap2_AB_homoeolog_pairs.NOT_1to1.tsv
awk -F'\t' 'NR==FNR{a[$1]++;b[$2]++;next} a[$1]==1 && b[$2]==1' hap2_AB_homoeolog_pairs.NOT_1to1.tsv hap2_AB_homoeolog_pairs.NOT_1to1.tsv > hap2_AB_homoeolog_pairs.tsv
echo "hap2 A-B pairs: all=$(wc -l < hap2_AB_homoeolog_pairs.NOT_1to1.tsv) strict1to1=$(wc -l < hap2_AB_homoeolog_pairs.tsv)"

for SG in A B; do
  python -m jcvi.compara.catalog ortholog oth hap2_subg$SG --no_strip_names --cpus=16
  grep -v '^#' oth.hap2_subg$SG.anchors | awk -F'\t' 'NF>=2 && $1!="" {print $1"\t"$2}' | sort -u > oth_hap2_$SG.all.tsv
  awk -F'\t' 'NR==FNR{a[$1]++;b[$2]++;next} a[$1]==1 && b[$2]==1' oth_hap2_$SG.all.tsv oth_hap2_$SG.all.tsv > oth_hap2_$SG.1to1.tsv
  echo "oth-hap2_$SG: blocks=$(grep -c '^###' oth.hap2_subg$SG.anchors) lifted_blocks=$(grep -c '^###' oth.hap2_subg$SG.lifted.anchors) strict1to1=$(wc -l < oth_hap2_$SG.1to1.tsv)"
done

python classify_retention_h1h2.py --outgroup oth --obed oth.bed --abed hap2_subgA.bed --bbed hap2_subgB.bed \
  --anchors-a oth.hap2_subgA.lifted.anchors --anchors-b oth.hap2_subgB.lifted.anchors \
  --pairs hap2_AB_homoeolog_pairs.tsv --out loci_oth_hap2_v2_2.tsv

rm -f *.suf *.tis *.bck *.sds *.ssp *.des *.prj
sha256sum hap2_AB_homoeolog_pairs.tsv hap2_subgA.hap2_subgB.anchors hap2_subgA.hap2_subgB.lifted.anchors \
  oth.hap2_subgA.lifted.anchors oth.hap2_subgB.lifted.anchors loci_oth_hap2_v2_2.tsv > outputs.sha256
touch COMPLETE
echo "COMPLETE $(date -u)"
