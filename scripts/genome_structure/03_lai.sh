#!/bin/bash
#SBATCH --job-name=teff_lai
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --cpus-per-task=32
#SBATCH --mem=96G
#SBATCH --output=%x_%j.out
# Usage: sbatch 03_lai.sh <workdir> <asm: h1|h2|db>
# LTRharvest + LTR_FINDER_parallel -> LTR_retriever -> LAI (identical settings for all assemblies).
set -euo pipefail
W=$1; A=$2
S=/data/gpfs/home/wyim/scratch/singularity/EDTA.sif
O=$W/lai/$A; mkdir -p "$O"; cd "$O"
cp -f "$W/inputs/$A.fa" "$A.fa"
X="singularity exec --cleanenv --bind /data $S"
$X gt suffixerator -db $A.fa -indexname $A -tis -suf -lcp -des -ssp -sds -dna
$X gt ltrharvest -index $A -minlenltr 100 -maxlenltr 7000 -mintsd 4 -maxtsd 6 \
   -motif TGCA -motifmis 1 -similar 85 -vic 10 -seed 20 -seqids yes > $A.harvest.scn
$X LTR_FINDER_parallel -seq $A.fa -threads 32 -harvest_out -size 1000000 -time 300
cat $A.harvest.scn $A.fa.finder.combine.scn > $A.rawLTR.scn
$X LTR_retriever -genome $A.fa -inharvest $A.rawLTR.scn -threads 32
cp $A.fa.out.LAI $A.default.LAI   # whole_genome row + 3 Mb/300 kb windows
# per-chromosome LAI: one non-overlapping window larger than any chromosome.
# NOTE: LAI scales windowed raw_LAI by (sequence length / window), so per-chromosome values are
# recomputed downstream as 100*Intact/Total + (genome LAI - genome raw_LAI); see summarize_structure.py
$X LAI -genome $A.fa -intact $A.fa.pass.list -all $A.fa.out -window 100000000 -step 100000000 -t 32
mv $A.fa.out.LAI $A.perchr.LAI
# subgenome-restricted LAI (-mono): A and B chromosome sets separately
grep '^>' $A.fa | sed 's/>//' | grep 'A$' > monoA.list
grep '^>' $A.fa | sed 's/>//' | grep 'B$' > monoB.list
for g in A B; do
  $X LAI -genome $A.fa -intact $A.fa.pass.list -all $A.fa.out -mono mono$g.list -window 100000000 -step 100000000 -t 32
  mv $A.fa.out.mono$g.list.out.LAI $A.mono$g.LAI   # LAI names -mono output after the list file
done
echo done
