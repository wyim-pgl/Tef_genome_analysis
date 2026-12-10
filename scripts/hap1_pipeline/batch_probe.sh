#!/bin/bash
#SBATCH --job-name=teff_batch
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=4:00:00
#SBATCH --output=%x_%j.out
set -uo pipefail
FQ=$HOME/scratch/data/Teff/RNASeq
W=$HOME/scratch/data/Teff/batch; mkdir -p "$W"; cd "$W"

# Codex Rank 1: the T0 confound is condition-aligned and is NOT the Rep number.
# Illumina read headers carry instrument:run:flowcell:lane -- the actual batch
# variable, if there is one, is recoverable straight from the FASTQ.
printf "sample\tinstrument\trun\tflowcell\tlane\n" > run_ids.tsv
for f in "$FQ"/*_R1.fastq.gz; do
  s=$(basename "$f" _R1.fastq.gz)
  h=$(zcat "$f" | head -1)
  IFS=':' read -r inst run fc lane _ <<< "${h#@}"
  printf "%s\t%s\t%s\t%s\t%s\n" "$s" "$inst" "$run" "$fc" "$lane" >> run_ids.tsv
done
echo "=== distinct sequencing units ==="
awk -F'\t' 'NR>1{print $2":"$3":"$4":"$5}' run_ids.tsv | sort | uniq -c | sort -rn

echo
echo "=== is the sequencing unit confounded with condition? ==="
awk -F'\t' 'NR>1{
  unit=$2":"$3":"$4":"$5
  s=$1
  cond = (s ~ /^(D|P37|P55)C_/) ? "control" : "drought"
  if (match(s, /^(D|P37|P55)C?_([0-3])_/, m)) tp=m[2]; else tp="?"
  print unit"\t"cond"\t"tp
}' run_ids.tsv | sort | uniq -c | awk '{print $2"\t"$3"\t"$4"\t"$1}' | sort

echo
echo "=== unit x condition table ==="
awk -F'\t' 'NR>1{
  unit=$2":"$3":"$4":"$5; s=$1
  cond = (s ~ /^(D|P37|P55)C_/) ? "control" : "drought"
  c[unit"\t"cond]++
} END {for (k in c) print k"\t"c[k]}' run_ids.tsv | sort
echo DONE
