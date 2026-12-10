#!/bin/bash
#SBATCH --job-name=teff_struct_pg
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --cpus-per-task=20
#SBATCH --mem=48G
#SBATCH --output=%x_%j.out
# Usage: sbatch 04_pangenome_params.sh <workdir> <asm: h1|h2|db>
# Parallel run with the 2026 teff pangenome settings
# (github mdellh2o/TeffPangenome 02_Genome_annotation.sh, commit 055c1259, 2026-09-30):
#   trf <genome> 2 5 7 80 10 50 2000
#   tidk explore -w 100000 -c Poales <genome>
# tidk 0.2.65 'explore' has no -w/-c; those options belong to 'tidk find' (clade
# table: Poales = AAACCCT). We run 'tidk find -w 100000 -c Poales'.
# TRF: -h -ngs only change output format (no .html, NGS-style text), not detection.
set -euo pipefail
W=$1; A=$2
BENCH=/data/gpfs/assoc/pgl/bin/conda/conda_envs/benchmark/bin
TIDK=/data/gpfs/assoc/pgl/bin/conda/conda_envs/tidk/bin/tidk
O=$W/struct_pg/$A; mkdir -p "$O"/trf; cd "$O"
$TIDK find -w 100000 -c Poales -o tidk_find_Poales_w100000 -d . "$W/inputs/$A.fa"
cd trf
ls $W/struct/$A/chr/*.fa | xargs -P 20 -I{} sh -c '"'$BENCH'/trf" {} 2 5 7 80 10 50 2000 -h -ngs > $(basename {} .fa).ngs'
echo done
