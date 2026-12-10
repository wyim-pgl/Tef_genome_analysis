#!/bin/bash
#SBATCH --job-name=teff_jcvi_AB
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=%x_%j.out
set -uo pipefail
REF=$HOME/scratch/data/Teff/ref
W=$HOME/scratch/data/Teff/jcvi_AB
JP=/data/gpfs/assoc/pgl/bin/conda/conda_envs/jcvi/bin
WP=/data/gpfs/assoc/pgl/bin/conda/conda_envs/wasp/bin
export PATH=$JP:$WP:$PATH
mkdir -p "$W"; cd "$W"

# A vs B homoeologs WITHIN haplotype 1.  A/B are ~7% divergent (VanBuren 2020:
# 93.9% identity between homoeologous gene regions), so CDS-level synteny is
# the right instrument -- whole-chromosome DNA alignment already failed here.
for SG in A B; do
  [ -s subg$SG.cds ] || $WP/seqkit grep -nrp "^Teff1H[0-9]+$SG" "$REF/HAP1.cds" \
      | $WP/seqkit grep -nrp '\.t1$' | $WP/seqkit replace -p '\.t1$' -r '' > subg$SG.cds
  [ -s subg$SG.bed ] || awk -v s=$SG 'BEGIN{FS=OFS="\t"} $1 ~ ("^Teff1H[0-9]+" s "$")' \
      "$REF/HAP1.bed" > subg$SG.bed
  echo "subgenome $SG: cds=$(grep -c '>' subg$SG.cds) bed=$(wc -l < subg$SG.bed)"
done

python -m jcvi.compara.catalog ortholog subgA subgB --no_strip_names --cpus=16

for A in subgA.subgB.anchors subgA.subgB.lifted.anchors; do
  [ -s "$A" ] || continue
  n=$(grep -vc '^#' $A)
  ua=$(grep -v '^#' $A | cut -f1 | sort -u | wc -l)
  ub=$(grep -v '^#' $A | cut -f2 | sort -u | wc -l)
  o=$(grep -v '^#' $A | awk -F'\t' 'NF>=2{print $1"\t"$2}' | sort -u \
      | awk -F'\t' '{c1[$1]++;c2[$2]++;r[NR]=$0} END{n=0;for(i=1;i<=NR;i++){split(r[i],x,"\t"); if(c1[x[1]]==1&&c2[x[2]]==1)n++} print n}')
  printf "%-28s rows=%s uniqA=%s uniqB=%s strict1to1=%s\n" "$A" "$n" "$ua" "$ub" "$o"
done

# pre-lifted anchors gave the cleaner 1:1 set for hap1/hap2; same choice here
grep -v '^#' subgA.subgB.anchors | awk -F'\t' 'NF>=2 && $1!="" {print $1"\t"$2}' \
  | sort -u > AB_homoeolog_pairs.tsv
echo "pair table rows: $(wc -l < AB_homoeolog_pairs.tsv)"
echo "(VanBuren 2020 reported 23,303 syntenic A/B gene pairs in cv. Dabbi)"
head -3 AB_homoeolog_pairs.tsv
echo DONE
