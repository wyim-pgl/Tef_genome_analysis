#!/bin/bash
set -euo pipefail
W=$HOME/scratch/data/Teff/hap1_quant
mkdir -p "$W/logs"
cut -f1 "$HOME/scratch/data/Teff/wasp_run/samples.tsv" | sort > "$W/samples.txt"
wc -l < "$W/samples.txt"
head -2 "$W/samples.txt"
