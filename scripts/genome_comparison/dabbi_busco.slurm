#!/bin/bash
#SBATCH --job-name=teff_dabbi_busco
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --partition=cpu-s2-core-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=busco_%j.out
set -euo pipefail
export PATH=/data/gpfs/assoc/pgl/bin/conda/conda_envs/busco5/bin:$PATH
W="$HOME/scratch/data/Teff/genome_comparison_20260924"
LINEAGE="$HOME/scratch/data/Teff/busco_haps/busco_downloads/lineages/poales_odb10"
cd "$W"
test -d "$LINEAGE"
test ! -e dabbi_busco
busco --version
sha256sum dabbi.pep "$LINEAGE/dataset.cfg" > busco_input_sha256.txt
busco --offline -i dabbi.pep -m proteins -l "$LINEAGE" -o dabbi_busco \
  --cpu "$SLURM_CPUS_PER_TASK" > dabbi_busco.log 2>&1
find dabbi_busco -maxdepth 1 -name 'short_summary*.txt' -print
