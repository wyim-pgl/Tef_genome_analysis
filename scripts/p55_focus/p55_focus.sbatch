#!/bin/bash
#SBATCH --job-name=p55_focus
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --output=%x_%j.out
# Usage: sbatch p55_focus.sbatch <workdir> <joint|heb> [counts]
#   workdir holds scripts/, inputs/ (run_ids.tsv, harvest_sensitive_T0DE_union.txt); outputs go to <workdir>/out
# R stack = main DE: conda env timecourse (R 4.3.3, DESeq2 1.42.0), as scripts/v2_reruns/de_simple_v2.sbatch.
set -uo pipefail
export PATH=/data/gpfs/assoc/pgl/bin/conda/conda_envs/timecourse/bin:$PATH
W=$1; T=$HOME/scratch/data/Teff
EXCL=$T/v2_reruns_20261004/scripts/excluded_v2_genes.txt
CNT=${3:-$T/hap1_quant/teff_hap1_counts_s0.tsv}   # rev2: 3rd argument = 71-library matrix (Q28.1)
case "$2" in
  joint) Rscript "$W/scripts/joint_model.R" "$CNT" "$EXCL" "$W/inputs/run_ids.tsv" \
           "$W/inputs/harvest_sensitive_T0DE_union.txt" "$W/out/joint" "${SLURM_CPUS_PER_TASK:-4}" ;;
  heb)   Rscript "$W/scripts/heb_interaction.R" "$CNT" "$T/jcvi_AB/AB_homoeolog_pairs.tsv" \
           "$T/mapbias/mapping_bias_per_pair.csv" "$EXCL" "$W/out/heb" "${SLURM_CPUS_PER_TASK:-4}" ;;
  *) echo "unknown step $2"; exit 2 ;;
esac
rc=$?
echo "exit=$rc"
exit "$rc"
