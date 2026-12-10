#!/bin/bash
# Collect small MCScan/Ks products (never CDS FASTA, LAST databases or Ks work dirs) into analysis/outgroups/collected/.
set -euo pipefail
DEST=${1:-analysis/outgroups/collected}
mkdir -p "$DEST"
ssh -o BatchMode=yes pronghorn 'sacct -j 6183690,6183691,6183693,6183694,6183695,6183696 --format=JobID,JobName%24,State,ExitCode,MaxRSS,Elapsed -P' > "$DEST/sacct.txt"
rsync -rv --inplace --no-times --no-perms --no-owner --no-group \
  --include='/*/' --include='/*/*.ks' --include='/*/*.ks.report' --include='/*/*.1to1.tsv' --include='/*/*.all.tsv' \
  --include='/*/*.triplets.tsv' --include='/*/*_triplet_chromosome_pairing.txt' --include='/*/*.bed' --include='/*/*.keep_seqs' \
  --include='/*/*.anchors' --include='/*/*.pairs' --include='/*/run_summary.txt' --include='/*/*.sha256' --include='/*/*.log' \
  --include='/*/MCSCAN_COMPLETE' --include='/*.out' --exclude='*' \
  "pronghorn:scratch/data/Teff/mcscan_outgroups/" "$DEST/"
printf 'Check .batch state and MCSCAN_COMPLETE per mode before interpretation.\n'
