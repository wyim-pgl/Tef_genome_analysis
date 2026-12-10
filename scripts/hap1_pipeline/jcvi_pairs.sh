#!/bin/bash
#SBATCH --job-name=teff_jcvi_pairs
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=%x_%j.out
set -euo pipefail

REF=$HOME/scratch/data/Teff/ref
WORK=$HOME/scratch/data/Teff/jcvi_pair
JP=/data/gpfs/assoc/pgl/bin/conda/conda_envs/jcvi/bin
WP=/data/gpfs/assoc/pgl/bin/conda/conda_envs/wasp/bin
export PATH=$JP:$WP:$PATH

mkdir -p "$WORK"; cd "$WORK"

# Primary transcript only, gene-level names so BED and CDS ids match.
for H in HAP1 HAP2; do
  seqkit grep -nrp '\.t1$' "$REF/$H.cds" \
    | seqkit replace -p '\.t1$' -r '' > "$H.cds"
  cp "$REF/$H.bed" "$H.bed"
  echo "$H cds=$(grep -c '>' $H.cds) bed=$(wc -l < $H.bed)"
done

# Synteny-anchored orthologs between the two haplotypes.
python -m jcvi.compara.catalog ortholog HAP1 HAP2 --no_strip_names --cscore=0.99 --cpus=16

# anchors -> two-column pair table (H1_id <TAB> H2_id)
ANCH=HAP1.HAP2.lifted.anchors
[ -s "$ANCH" ] || ANCH=HAP1.HAP2.anchors
grep -v '^#' "$ANCH" | awk -F'\t' 'NF>=2 && $1!="" {print $1"\t"$2}' | sort -u > h1_h2_pairs.tsv

echo "=== pair table ==="
wc -l < h1_h2_pairs.tsv
echo "unique H1: $(cut -f1 h1_h2_pairs.tsv | sort -u | wc -l)"
echo "unique H2: $(cut -f2 h1_h2_pairs.tsv | sort -u | wc -l)"
head -3 h1_h2_pairs.tsv
echo DONE
