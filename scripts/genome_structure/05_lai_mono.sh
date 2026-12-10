#!/bin/bash
#SBATCH --job-name=teff_lai_mono
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --output=%x_%j.out
# Usage: sbatch 05_lai_mono.sh <workdir> <asm: h1|h2|db>
# Completes the A/B -mono LAI step of 03_lai.sh (first run stopped at an output rename:
# LAI names -mono output <genome>.out.<monolist>.out.LAI). Reuses finished outputs.
set -euo pipefail
W=$1; A=$2
S=/data/gpfs/home/wyim/scratch/singularity/EDTA.sif
X="singularity exec --cleanenv --bind /data $S"
cd "$W/lai/$A"
for g in A B; do
  [ -s mono$g.list ] || grep '^>' $A.fa | sed 's/>//' | grep "${g}\$" > mono$g.list
  if [ ! -s $A.fa.out.mono$g.list.out.LAI ]; then
    $X LAI -genome $A.fa -intact $A.fa.pass.list -all $A.fa.out -mono mono$g.list -window 100000000 -step 100000000 -t 16
  fi
  cp $A.fa.out.mono$g.list.out.LAI $A.mono$g.LAI
done
echo done
