#!/bin/bash
#SBATCH --job-name=af_merqury
#SBATCH --partition=cpu-s2-core-0
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --output=%x_%j.out
# Usage: sbatch merqury_final.sbatch <scripts_dir> <tag> <hap1.fa> <hap2.fa>
# Same read k-mer db (k=21, own HiFi SMRT cell, qv_hifi_k21_20260924/evaluation/hifi.k21.meryl), the same
# Meryl 1.4.1 / Merqury 88f37c0 tools and environment as the v1 run (job 6171865). Non-trio mode.
set -euo pipefail
source "$1/common.sh"
TAG=$2; A1=$3; A2=$4
Q=$T/qv_hifi_k21_20260924
source "$Q/scripts/qv_environment.sh"
O=$W/partB/merqury_$TAG; test ! -e "$O"; mkdir -p "$O"; cd "$O"
# merqury names the per-assembly outputs after the FASTA basename; link under fixed names
ln -s "$A1" hap1.fa; ln -s "$A2" hap2.fa
sha256sum "$A1" "$A2" > assembly.sha256
ln -s "$Q/evaluation/hifi.k21.meryl" hifi.k21.meryl
printf 'k=21\nreads db=%s\nmode=non-trio\n' "$Q/evaluation/hifi.k21.meryl" > parameters.txt
bash "$MERQURY/merqury.sh" hifi.k21.meryl hap1.fa hap2.fa own_hifi > merqury.log 2>&1
cat own_hifi.qv own_hifi.completeness.stats
test -s own_hifi.qv && test -s own_hifi.completeness.stats && echo done > COMPLETE
