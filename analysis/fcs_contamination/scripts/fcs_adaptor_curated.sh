#!/bin/bash
#SBATCH --job-name=fcs_adapt_cur
#SBATCH --partition=cpu-s2-core-0
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=%x_%j.out
# Usage: sbatch fcs_adaptor_curated.sh <workdir> <hap1|hap2> <curated_fasta> <expected_sha256>
# NCBI FCS-adaptor 0.5.5 (eukaryote mode) on a curated assembly FASTA (read-only input).
# Same call run_fcsadaptor.sh makes inside the container: av_screen_x -o <out> --euk <fasta>.
# Mirrors analysis/archive_preflight (jobs 6186854/55); only the input FASTA changes.
# No --time: the 13-day SBATCH_TIMELIMIT default from ~/.bashrc applies.
set -euo pipefail
W=$1; H=$2; FA=$3; SHA=$4
SING=/apps/singularity/3.6.1/bin/singularity
SIF=/data/gpfs/home/wyim/scratch/data/Teff/archive_preflight_20261004/containers/fcs-adaptor_0.5.5.sif
SIF_SHA=10fa979ea23d600d97cb306bf61311219c887fdb33d6bf03d53c0cc58425d074
test -s "$SIF"
echo "$SIF_SHA  $SIF" | sha256sum -c -
echo "$SHA  $FA" | sha256sum -c -
O=$W/fcs_adaptor/$H; rm -rf "$O"; mkdir -p "$O/in" "$O/out"
cp "$FA" "$O/in/$H.fa"
"$SING" exec --cleanenv --bind "$O/in:/sample-volume" --bind "$O/out:/output-volume" "$SIF" \
  /app/fcs/bin/av_screen_x -o /output-volume/ --euk /sample-volume/$H.fa > "$O/fcs.log" 2>&1
rm -f "$O/in/$H.fa"
echo done > "$O/COMPLETE"
