#!/bin/bash
#SBATCH --job-name=teff_pav
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=4:00:00
#SBATCH --output=%x_%j.out
set -uo pipefail
J=$HOME/scratch/data/Teff/jcvi_pair
W=$HOME/scratch/data/Teff/pav
mkdir -p "$W"; cd "$W"

# How many hap1 genes have NO detectable counterpart in hap2?  Uses the LAST
# alignment jcvi already produced (CDS vs CDS), so no new alignment is needed.
# A gene with zero hits is a presence/absence candidate -- the variant class
# paftools.js structurally cannot see.
ls -la "$J"/HAP1.HAP2.last* 2>/dev/null

cut -f4 "$J/HAP1.bed" | sort -u > hap1_genes.txt
cut -f4 "$J/HAP2.bed" | sort -u > hap2_genes.txt
awk '$1 !~ /^#/ {print $1}' "$J/HAP1.HAP2.last" | sort -u > hap1_with_hit.txt

echo "hap1 genes        : $(wc -l < hap1_genes.txt)"
echo "hap2 genes        : $(wc -l < hap2_genes.txt)"
echo "hap1 with any hit : $(wc -l < hap1_with_hit.txt)"
comm -23 hap1_genes.txt hap1_with_hit.txt > hap1_no_hit.txt
echo "hap1 with NO hit  : $(wc -l < hap1_no_hit.txt)"
echo
echo "=== chromosome distribution of hap1 genes with no hap2 counterpart ==="
sed 's/_[0-9]*$//' hap1_no_hit.txt | sort | uniq -c | sort -rn | head -25
echo
echo "=== same, as % of that chromosome's genes ==="
join -1 2 -2 2 \
  <(sed 's/_[0-9]*$//' hap1_no_hit.txt | sort | uniq -c | awk '{print $1, $2}' | sort -k2,2) \
  <(sed 's/_[0-9]*$//' hap1_genes.txt   | sort | uniq -c | awk '{print $1, $2}' | sort -k2,2) \
  | awk '{printf "%-16s %6d / %6d = %5.2f%%\n", $1, $2, $3, 100*$2/$3}' | sort -k5,5gr | head -25
echo DONE
