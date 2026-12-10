#!/bin/bash
#SBATCH --job-name=teff_struct_prep
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=%x_%j.out
# Usage: sbatch 01_prep.sh <workdir>
# Builds chromosome-only, short-ID FASTAs for h1 (own hap1), h2 (own hap2), db (Dabbi).
set -euo pipefail
W=$1
PY=/data/gpfs/assoc/pgl/bin/conda/conda_envs/benchmark/bin/python3
T=/data/gpfs/home/wyim/scratch/data/Teff
mkdir -p "$W/inputs"; cd "$W/inputs"
$PY "$W/scripts/fasta_tools.py" subset --assembly h1 --fasta $T/ref/HAP1.fa --out h1.fa --map h1.idmap.tsv
$PY "$W/scripts/fasta_tools.py" subset --assembly h2 --fasta $T/ref/HAP2.fa --out h2.fa --map h2.idmap.tsv
$PY "$W/scripts/fasta_tools.py" subset --assembly db --fasta $T/genome_comparison_remaining_20260924/inputs/Dabbi.chr.fa --out db.fa --map db.idmap.tsv
sha256sum $T/ref/HAP1.fa $T/ref/HAP2.fa $T/genome_comparison_remaining_20260924/inputs/Dabbi.chr.fa h1.fa h2.fa db.fa > sha256.txt
echo done
