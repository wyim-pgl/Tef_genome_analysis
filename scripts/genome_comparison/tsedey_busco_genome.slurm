#!/bin/bash
#SBATCH --job-name=tsedey_gbusco
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --partition=cpu-s2-core-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --output=%x_%j.out
# Genome-mode BUSCO on the full Tsedey FASTA (GCA_000970635.1, 13,883 scaffolds) with the exact command
# used for hap1 v2 (scripts/v2_reruns/busco_v2.sbatch) and Dabbi (genome_publication full.sbatch):
# BUSCO 5.8.3, --mode genome --metaeuk --offline, cached poales_odb10 (2024-01-08), --skip_bbtools,
# then the same validator (genome_busco_run.py validate).
# Usage: sbatch tsedey_busco_genome.slurm <workdir>
set -euo pipefail
W=$1
T=$HOME/scratch/data/Teff
export PATH=/data/gpfs/assoc/pgl/bin/conda/conda_envs/busco5/bin:$PATH
unset BUSCO_CONFIG_FILE
V1RUN=$T/genome_publication_20260925/genome_busco/run_20260925T175731Z
LIN=$T/busco_haps/busco_downloads/lineages/poales_odb10
O=$W/busco_genome; mkdir -p "$O/inputs"; cd "$O"
test ! -e tsedey_full
TS_GZ=$W/inputs/ncbi/GCA_000970635.1_ASM97063v1_genomic.fna.gz
test "$(md5sum "$TS_GZ" | cut -d' ' -f1)" = 8b3c6959b7989d13cdcfc413d8a7a03e
gzip -dc "$TS_GZ" > inputs/tsedey_full.fa
test "$(md5sum inputs/tsedey_full.fa | cut -d' ' -f1)" = 1faeb74850533505015a436f7d18f6a1
sha256sum "$TS_GZ" inputs/tsedey_full.fa "$V1RUN/genome_busco_run.py" > inputs.sha256
busco --version > busco.version
grep -q '5.8.3' busco.version
( cd "$LIN" && find . -type f | sort | xargs sha256sum ) | sha256sum > lineage_tree.sha256
busco -i "$O/inputs/tsedey_full.fa" -o tsedey_full --mode genome --metaeuk --offline \
  --datasets_version odb10 --lineage_dataset "$LIN" --cpu 8 --skip_bbtools --opt-out-run-stats --out_path "$O"
python "$V1RUN/genome_busco_run.py" validate "$O/tsedey_full"
rm -f inputs/tsedey_full.fa
echo done
