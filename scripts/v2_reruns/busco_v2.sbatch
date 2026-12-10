#!/bin/bash
#SBATCH --job-name=v2_genome_busco
#SBATCH --partition=cpu-s2-core-0
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --output=%x_%j.out
# Usage: sbatch busco_v2.sbatch <scripts_dir>
# Genome-mode BUSCO on the full v2 hap1 FASTA (193 records incl. unplaced), with the exact command of
# genome_publication run_20260925T175731Z/full.sbatch (BUSCO 5.8.3, MetaEuk, offline poales_odb10
# 2024-01-08, --skip_bbtools) and its validator (genome_busco_run.py validate).
set -euo pipefail
source "$1/common.sh"
export PATH=$P/busco5/bin:$PATH
unset BUSCO_CONFIG_FILE
V1RUN=$T/genome_publication_20260925/genome_busco/run_20260925T175731Z
LIN=$T/busco_haps/busco_downloads/lineages/poales_odb10
O=$R/genome_busco_v2; mkdir -p "$O/inputs"; cd "$O"
test ! -e own_hap1_v2_full
cp "$H1V2" inputs/own_hap1_v2_full.fa
sha256sum "$H1V2" inputs/own_hap1_v2_full.fa "$V1RUN/genome_busco_run.py" > inputs.sha256
busco --version > busco.version
grep -q '5.8.3' busco.version
( cd "$LIN" && find . -type f | sort | xargs sha256sum ) | sha256sum > lineage_tree.sha256
busco -i "$O/inputs/own_hap1_v2_full.fa" -o own_hap1_v2_full --mode genome --metaeuk --offline \
  --datasets_version odb10 --lineage_dataset "$LIN" --cpu 8 --skip_bbtools --opt-out-run-stats --out_path "$O"
python "$V1RUN/genome_busco_run.py" validate "$O/own_hap1_v2_full"
rm -f inputs/own_hap1_v2_full.fa
echo done
