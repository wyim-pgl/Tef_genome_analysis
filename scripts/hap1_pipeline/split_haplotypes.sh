#!/bin/bash
#SBATCH --job-name=teff_split
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=2:00:00
#SBATCH --output=%x_%j.out
set -euo pipefail

REF=$HOME/scratch/data/Teff/ref
export PATH=/data/gpfs/assoc/pgl/bin/conda/conda_envs/wasp/bin:$PATH

cd "$REF"

# hap1 = Teff1* + un1h* ; hap2 = Teff2* + un2h*   (verified: 20+513 / 20+181 = 734)
seqkit grep -nrp "^Teff1" -p "^un1h" teff.genome \
  | seqkit replace -p "^" -r "HAP1_" > HAP1.fa
seqkit grep -nrp "^Teff2" -p "^un2h" teff.genome \
  | seqkit replace -p "^" -r "HAP2_" > HAP2.fa

awk -F"\t" -v OFS="\t" '/^#/{next} $1 ~ /^(Teff1|un1h)/ {$1="HAP1_"$1; print}' teff.gtf > HAP1.gtf
awk -F"\t" -v OFS="\t" '/^#/{next} $1 ~ /^(Teff2|un2h)/ {$1="HAP2_"$1; print}' teff.gtf > HAP2.gtf

# CDS split for jcvi pairing (gene-level fasta headers)
if [ -s teff.cds ]; then
  seqkit grep -nrp "^Teff1" teff.cds > HAP1.cds
  seqkit grep -nrp "^Teff2" teff.cds > HAP2.cds
fi

# BED split for jcvi (col4 = gene id, col1 = seqid)
awk -F"\t" -v OFS="\t" '$1 ~ /^Teff1/' teff.bed > HAP1.bed
awk -F"\t" -v OFS="\t" '$1 ~ /^Teff2/' teff.bed > HAP2.bed

echo "=== sequence counts ==="
grep -c ">" HAP1.fa HAP2.fa
echo "=== gtf line counts ==="
wc -l HAP1.gtf HAP2.gtf
echo "=== gtf unique genes ==="
for f in HAP1.gtf HAP2.gtf; do
  printf "%s\t%s\n" "$f" "$(awk -F"gene_id \"" 'NF>1{split($2,a,"\"");print a[1]}' $f | sort -u | wc -l)"
done
echo "=== bed/cds ==="
wc -l HAP1.bed HAP2.bed 2>/dev/null
grep -c ">" HAP1.cds HAP2.cds 2>/dev/null || true
echo DONE
