#!/bin/bash
# Light prep on the login node: library list (71) and per-region exon BEDs from the
# archived hap1 GTF used for STAR/featureCounts (ref/HAP1.gtf, md5 2411e031...).
set -euo pipefail
W=$HOME/scratch/data/Teff/refbias_genomewide_20261118
T=$HOME/scratch/data/Teff
export PATH=/data/gpfs/assoc/pgl/bin/conda/conda_envs/wasp/bin:$PATH
mkdir -p "$W"/{logs,regions,scripts}
cd "$W"
grep -v '^P37C_1_Rep3$' $T/hap1_quant/samples.txt > samples71.txt
# exon union per gene (0-based BED), sorted
awk -F'\t' '$3=="exon"{match($9,/gene_id "[^"]+"/); g=substr($9,RSTART+9,RLENGTH-10); print $1"\t"$4-1"\t"$5"\t"g}' $T/ref/HAP1.gtf \
  | sort -k4,4 -k1,1 -k2,2n \
  | awk -F'\t' 'BEGIN{OFS="\t"} {if($4==g && $1==c && $2<=e){if($3>e)e=$3} else {if(g!="")print c,s,e,g; c=$1;s=$2;e=$3;g=$4}} END{print c,s,e,g}' \
  | sort -k1,1 -k2,2n > regions/all.genes.bed
cut -f1 regions/all.genes.bed | sort -u > regions/contigs.txt
grep -E '^HAP1_Teff1H[0-9]+[AB]$' regions/contigs.txt > regions/regions.txt
echo unplaced >> regions/regions.txt
while read r; do
  if [ "$r" = unplaced ]; then
    grep -v -E '^HAP1_Teff1H[0-9]+[AB]\b' regions/all.genes.bed > regions/$r.genes.bed
  else
    awk -v r="$r" '$1==r' regions/all.genes.bed > regions/$r.genes.bed
  fi
  bedtools merge -i regions/$r.genes.bed > regions/$r.merged.bed
done < regions/regions.txt
wc -l samples71.txt regions/regions.txt regions/all.genes.bed
cut -f4 regions/all.genes.bed | sort -u | wc -l
