#!/bin/bash
#SBATCH --job-name=teff_ab_best
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=4:00:00
#SBATCH --output=%x_%j.out
set -uo pipefail
W=$HOME/scratch/data/Teff/ab_label
cd "$W"

# The anchors-based table is diluted: A and B homoeologs are ~93.9% identical,
# so LAST hits BOTH Dabbi subgenomes for nearly every gene. Restricting each of
# our genes to its single BEST Dabbi hit removes that dilution and gives the
# label test its real margin.
for SG in A B; do
  L=subg$SG.dabbi.last
  [ -s "$L" ] || { echo "missing $L"; continue; }
  echo "=== our subgenome $SG : BEST Dabbi hit per gene ==="
  # BlastTab: q s id len mm go qs qe ss se ev bits  -> keep max bits per query
  awk -F'\t' '$1!~/^#/ {if ($12+0 > best[$1]) {best[$1]=$12+0; hit[$1]=$2}}
              END {for (q in hit) print q"\t"hit[q]}' "$L" > best_$SG.tsv
  echo "genes with a best hit: $(wc -l < best_$SG.tsv)"
  cut -f2 best_$SG.tsv | grep -oE '^Et_[0-9]+[AB]' | grep -oE '[AB]$' | sort | uniq -c \
    | awk '{n[$2]=$1; t+=$1} END {for (k in n) printf "  Dabbi %s: %6d (%5.1f%%)\n", k, n[k], 100*n[k]/t}'
  echo "--- per-chromosome, best hit only ---"
  awk -F'\t' '{match($1,/Teff1H[0-9]+[AB]/); o=substr($1,RSTART+6,RLENGTH-6);
               match($2,/^Et_[0-9]+[AB]/);   d=substr($2,RSTART+3,RLENGTH-3);
               print o"\t"d}' best_$SG.tsv | sort | uniq -c | sort -rn | head -14
  echo
done

echo "=== verdict table: same-chromosome, same-letter vs swapped ==="
for SG in A B; do
  awk -F'\t' -v sg=$SG '{match($1,/Teff1H([0-9]+)([AB])/,a); match($2,/^Et_([0-9]+)([AB])/,b);
      if (a[1]!="" && b[1]!="") { if (a[1]==b[1]) { if (a[2]==b[2]) same++; else swap++ } else other++ } }
      END {t=same+swap+other; printf "our %s: same-chr same-letter %6d (%5.1f%%) | same-chr other-letter %6d (%5.1f%%) | different chr %6d (%5.1f%%)\n", sg, same, 100*same/t, swap, 100*swap/t, other, 100*other/t}' best_$SG.tsv
done
echo DONE
