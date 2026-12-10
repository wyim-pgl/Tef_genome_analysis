#!/bin/bash
#SBATCH --job-name=teff_struct
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --cpus-per-task=20
#SBATCH --mem=48G
#SBATCH --output=%x_%j.out
# Usage: sbatch 02_struct.sh <workdir> <asm: h1|h2|db>
# Gaps, tidk telomere search/explore, TRF per chromosome.
set -euo pipefail
W=$1; A=$2
BENCH=/data/gpfs/assoc/pgl/bin/conda/conda_envs/benchmark/bin
TIDK=/data/gpfs/assoc/pgl/bin/conda/conda_envs/tidk/bin/tidk
FA=$W/inputs/$A.fa
O=$W/struct/$A; mkdir -p "$O"/trf "$O"/chr; cd "$O"
$BENCH/python3 "$W/scripts/fasta_tools.py" gaps --fasta "$FA" --out gaps.tsv
for w in 10000 50000; do
  $TIDK search -s TTTAGGG -w $w -o tidk_TTTAGGG_w$w -d . "$FA"
done
$TIDK explore -m 5 -x 12 -t 100 --distance 0.01 "$FA" > tidk_explore.tsv
# split chromosomes and run TRF in parallel (max period 2000 bp)
awk -v d=chr '/^>/{f=d"/"substr($1,2)".fa"} {print > f}' "$FA"
cd trf
ls ../chr/*.fa | xargs -P 20 -I{} sh -c '"'$BENCH'/trf" {} 2 7 7 80 10 50 2000 -h -ngs > $(basename {} .fa).ngs'
echo done
