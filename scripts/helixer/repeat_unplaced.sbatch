#!/bin/bash
#SBATCH --job-name=teff_rm_unpl
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --partition=cpu-s2-core-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=%x_%j.out
# RepeatMasker on the non-chromosome (unplaced) records of the full assemblies, with exactly the settings and
# library of the frozen common-library run (genome_comparison_remaining_20260924/repeats/scripts/repeat_run.sbatch),
# which covered only the 20 chromosomes. Needed so the Helixer TE filter (CDS >=80% TE) covers whole assemblies.
# Usage: sbatch repeat_unplaced.sbatch <own_hap1_full|Dabbi_full>
set -euo pipefail
NAME=${1:?own_hap1_full or Dabbi_full}
ROOT=$HOME/scratch/data/Teff/genome_comparison_remaining_20260924
IN=$HOME/scratch/data/Teff/genome_publication_20260925/genome_busco/run_20260925T175731Z/inputs/$NAME.fa
RM=/data/gpfs/assoc/pgl/bin/REPET/RepeatMasker-4.1.0/RepeatMasker/RepeatMasker
LIB=$ROOT/inputs/PI494237.archival.EDTA.TElib.fa
echo "ce9e6d249c548ce1885ac08b8a2490804a7a9f2d6f04a27fc751d551405d5430  $LIB" | sha256sum -c -
OUT=$HOME/scratch/data/Teff/helixer_20261003/repeats_unplaced/$NAME; mkdir -p "$OUT"
FA=$OUT/$NAME.unplaced.fa
awk '/^>/{h=substr($1,2); keep=!(h ~ /^(HAP1_Teff1H)?[0-9]+[AB]$/)} keep' "$IN" > "$FA"
echo "unplaced records: $(grep -c '>' "$FA")"
"$RM" -e rmblast -pa 2 -lib "$LIB" -libdir "$ROOT/repeats/library_snapshot" -cutoff 225 -frag 60000 -gc 40 -no_is -a -gff -dir "$OUT" "$FA" > "$OUT/RepeatMasker.log" 2>&1
test -s "$OUT/$NAME.unplaced.fa.out"
touch "$OUT/COMPLETE"; echo done
