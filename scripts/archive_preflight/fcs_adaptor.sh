#!/bin/bash
#SBATCH --job-name=apf_fcsadapt
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=%x_%j.out
# Usage: sbatch fcs_adaptor.sh <workdir> <hap1|hap2>
# NCBI FCS-adaptor 0.5.5 (eukaryote mode) on the release-candidate genome FASTA.
# Same call that run_fcsadaptor.sh makes inside the container: av_screen_x -o <out> --euk <fasta>.
set -euo pipefail
W=$1; H=$2
SING=/apps/singularity/3.6.1/bin/singularity
SIF=$W/containers/fcs-adaptor_0.5.5.sif
test -s "$SIF"
O=$W/fcs_adaptor/$H; rm -rf "$O"; mkdir -p "$O/in" "$O/out"
zcat $W/inputs/PI494237_$H.genome.fa.gz > "$O/in/$H.fa"
"$SING" exec --cleanenv --bind "$O/in:/sample-volume" --bind "$O/out:/output-volume" "$SIF" \
  /app/fcs/bin/av_screen_x -o /output-volume/ --euk /sample-volume/$H.fa > "$O/fcs.log" 2>&1
rm -f "$O/in/$H.fa"
echo done > "$O/COMPLETE"
