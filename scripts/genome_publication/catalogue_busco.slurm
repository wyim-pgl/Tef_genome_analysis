#!/bin/bash
#SBATCH --job-name=teff_catalogue_busco
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --partition=cpu-s2-core-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --output=catalogue_%j.out
#SBATCH --error=catalogue_%j.err
set -euo pipefail
export PATH=/data/gpfs/assoc/pgl/bin/conda/conda_envs/busco5/bin:$PATH
W="$HOME/scratch/data/Teff/genome_publication_20260925/protein_catalogue"
L="$HOME/scratch/data/Teff/busco_haps/busco_downloads/lineages/poales_odb10"
cd "$W"
mkdir catalogue_claim_v1
printf '8e59e8c2acce8acca7d9e6795ba12778ef5c0bf5d6005a6b6be54e1f8e76d48f  PI494237_hap1.sequence_consistent.faa\n' | sha256sum -c -
busco --version
sha256sum PI494237_hap1.sequence_consistent.faa "$L/dataset.cfg" > catalogue_input_hashes.txt
busco --offline --opt-out-run-stats -m proteins -i PI494237_hap1.sequence_consistent.faa -l "$L" \
  -o catalogue_busco_primary_v1 --cpu "$SLURM_CPUS_PER_TASK" > catalogue_busco.log 2>&1
test -s catalogue_busco_primary_v1/short_summary.specific.poales_odb10.catalogue_busco_primary_v1.txt
printf 'Optional screened whole-hap1 catalogue QC completed; not approval of canonical release\n' > COMPLETE
