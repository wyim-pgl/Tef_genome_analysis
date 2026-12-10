#!/bin/bash
# Login-node prep: region BEDs (20 chromosomes + all other contigs), exon-union BEDs per region
# (copied from refbias_genomewide, archived hap1 GTF), RNA-diagnostic sites, input sha256.
set -euo pipefail
W=$HOME/scratch/data/Teff/p37_identity_public_wgs_20261118
RB=$HOME/scratch/data/Teff/refbias_genomewide_20261118
CONDA=/data/gpfs/assoc/pgl/bin/conda/conda_envs
export PATH=$CONDA/wasp/bin:$PATH
REF=$HOME/scratch/data/Teff/ref/HAP1.fa
cd "$W"
mkdir -p logs regions diag
cp "$RB/regions/all.genes.bed" regions/all.genes.bed
awk '$1 ~ /^HAP1_Teff1H[0-9]+[AB]$/{print $1}' "$REF.fai" > regions/regions.txt
echo unplaced >> regions/regions.txt
while read r; do
  if [ "$r" = unplaced ]; then
    awk 'BEGIN{OFS="\t"} $1 !~ /^HAP1_Teff1H[0-9]+[AB]$/{print $1,0,$2}' "$REF.fai" > regions/$r.bed
  else
    awk -v r="$r" 'BEGIN{OFS="\t"} $1==r{print $1,0,$2}' "$REF.fai" > regions/$r.bed
  fi
  bedtools intersect -a regions/all.genes.bed -b regions/$r.bed -u | cut -f1-3 | sort -k1,1 -k2,2n \
    | bedtools merge -i - > regions/$r.exon.bed
done < regions/regions.txt
$CONDA/teff-tests/bin/python -I scripts/make_diag_sites.py "$RB/agg" diag/diag_sites.tsv diag/diag_pos.tsv
sha256sum "$REF" "$REF.fai" regions/all.genes.bed diag/diag_sites.tsv runs.tsv > inputs.sha256
wc -l regions/regions.txt diag/diag_sites.tsv
