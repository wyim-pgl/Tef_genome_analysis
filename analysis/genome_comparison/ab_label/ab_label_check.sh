#!/bin/bash
#SBATCH --job-name=teff_ab_label2
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=%x_%j.out
set -uo pipefail
W=$HOME/scratch/data/Teff/ab_label
AB=$HOME/scratch/data/Teff/jcvi_AB
JP=/data/gpfs/assoc/pgl/bin/conda/conda_envs/jcvi/bin
WP=/data/gpfs/assoc/pgl/bin/conda/conda_envs/wasp/bin
export PATH=$JP:$WP:$PATH
cd "$W"

# FIX vs attempt 1: the CDS FASTA is keyed on transcript_id (Et_10A_000405.mRNA1)
# but the BED was built with --key=gene_id, which mRNA features do not carry, so
# jcvi fell back to synthetic mrna_NNNNN ids and the join produced 0 records.
rm -f dabbi.bed dabbi.cds subgA.dabbi.* subgB.dabbi.*
python -m jcvi.formats.gff bed --type=mRNA --key=transcript_id --primary_only \
    dabbi.gff3 -o dabbi.bed 2> bed2.log
echo "dabbi bed rows: $(wc -l < dabbi.bed)"; head -2 dabbi.bed
cp dabbi.raw.cds dabbi.cds
echo "dabbi cds: $(grep -c '>' dabbi.cds)"
echo "id overlap: $(comm -12 <(cut -f4 dabbi.bed | sort -u) <(grep '>' dabbi.cds | tr -d '>' | sort -u) | wc -l)"

for SG in A B; do
  cp "$AB/subg$SG.cds" subg$SG.cds; cp "$AB/subg$SG.bed" subg$SG.bed
  python -m jcvi.compara.catalog ortholog subg$SG dabbi --no_strip_names --cpus=16 2> ortholog.$SG.log
done

# Dabbi gene IDs encode chromosome AND subgenome (Et_<chr><A|B>_<n>), so the
# hit id alone settles the label question -- no coordinate lookup needed.
for SG in A B; do
  A=subg$SG.dabbi.anchors
  [ -s "$A" ] || { echo "no anchors for subg$SG"; continue; }
  echo "=== OUR subgenome $SG  ->  Dabbi chromosomes (top 12) ==="
  grep -v '^#' $A | awk -F'\t' 'NF>=2{print $2}' | grep -oE '^Et_[0-9]+[AB]' \
    | sort | uniq -c | sort -rn | head -12
  echo "--- collapsed by Dabbi subgenome letter ---"
  grep -v '^#' $A | awk -F'\t' 'NF>=2{print $2}' | grep -oE '^Et_[0-9]+[AB]' \
    | grep -oE '[AB]$' | sort | uniq -c \
    | awk '{n[$2]=$1; t+=$1} END{for(k in n) printf "  Dabbi %s: %6d (%5.1f%%)\n", k, n[k], 100*n[k]/t}'
  echo
done

echo "=== per-chromosome agreement: our Teff1HnX vs Dabbi nY ==="
grep -v '^#' subgA.dabbi.anchors | awk -F'\t' 'NF>=2{
  match($1, /Teff1H[0-9]+[AB]/); ours=substr($1, RSTART+6, RLENGTH-6);
  match($2, /^Et_[0-9]+[AB]/);   dab=substr($2, RSTART+3, RLENGTH-3);
  print ours"\t"dab}' | sort | uniq -c | sort -rn | head -22
echo DONE
