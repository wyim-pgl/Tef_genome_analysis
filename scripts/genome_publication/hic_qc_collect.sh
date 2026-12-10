#!/bin/bash
# Collect only small QC/provenance products, never staged FASTQs or BAM.
set -euo pipefail
DEST=${1:-analysis/genome_publication/hic_qc/collected}
REMOTE=scratch/data/Teff/Teff_genome_publication/hic_qc
mkdir -p "$DEST"
ssh -o BatchMode=yes pronghorn 'sacct -j 6172099,6172100 --format=JobID,JobName,State,ExitCode,MaxRSS,Elapsed,NodeList -P' > "$DEST/sacct.txt"
rsync -rv --inplace --no-times --no-perms --no-owner --no-group --include='/logs/***' --include='/qc/***' --include='/sample/' --include='/sample/sampling.json' --include='/*.sha256' --include='/*.stat' --include='/*.version' --include='/source.rsync_checksums.log' --include='/*_COMPLETE' --exclude='*' "pronghorn:$REMOTE/" "$DEST/"
printf 'Check .batch state/exit code and completion markers; extern accounting alone is not decisive.\n'
