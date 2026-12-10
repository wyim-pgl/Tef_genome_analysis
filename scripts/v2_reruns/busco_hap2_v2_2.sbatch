#!/bin/bash
#SBATCH --job-name=v2_2_hap2_genome_busco
#SBATCH --partition=cpu-s2-core-0
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --output=%x_%j.out
# Usage: sbatch busco_hap2_v2_2.sbatch <scripts_dir>
# Genome-mode BUSCO on the full final hap2 v2.2 FASTA (incl. unplaced), with the exact command of
# busco_v2.sbatch / genome_publication run_20260925T175731Z (BUSCO 5.8.3, MetaEuk, offline poales_odb10
# 2024-01-08, --skip_bbtools) and its validator (genome_busco_run.py validate).
set -euo pipefail
source "$1/common.sh"
export PATH=$P/busco5/bin:$PATH
unset BUSCO_CONFIG_FILE
V1RUN=$T/genome_publication_20260925/genome_busco/run_20260925T175731Z
LIN=$T/busco_haps/busco_downloads/lineages/poales_odb10
H2V22=$T/assembly_freeze_20261004/v2_2/hap2/PI494237_hap2.v2_2.fa
O=$R/genome_busco_v2/hap2_v2_2; mkdir -p "$O/inputs"; cd "$O"
test ! -e own_hap2_v2_2_full
cp "$H2V22" inputs/own_hap2_v2_2_full.fa
sha256sum "$H2V22" inputs/own_hap2_v2_2_full.fa "$V1RUN/genome_busco_run.py" > inputs.sha256
busco --version > busco.version
grep -q '5.8.3' busco.version
( cd "$LIN" && find . -type f | sort | xargs sha256sum ) | sha256sum > lineage_tree.sha256
busco -i "$O/inputs/own_hap2_v2_2_full.fa" -o own_hap2_v2_2_full --mode genome --metaeuk --offline \
  --datasets_version odb10 --lineage_dataset "$LIN" --cpu 8 --skip_bbtools --opt-out-run-stats --out_path "$O"
python "$V1RUN/genome_busco_run.py" validate "$O/own_hap2_v2_2_full"
rm -f inputs/own_hap2_v2_2_full.fa
echo done
