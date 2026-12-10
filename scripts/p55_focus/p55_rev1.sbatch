#!/bin/bash
#SBATCH --job-name=p55_rev1
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --output=%x_%A_%a.out
# Usage: sbatch [--array=1-18] p55_rev1.sbatch <workdir> <loo|pergenotype|heb> [counts]
#   loo: one T3 tef library omitted per array task (SLURM_ARRAY_TASK_ID = 1..18, sorted library names)
#   workdir holds scripts/ and inputs/run_ids.tsv; outputs go to <workdir>/out
# R stack = main DE: conda env timecourse (R 4.3.3, DESeq2 1.42.0), as p55_focus.sbatch.
set -uo pipefail
export PATH=/data/gpfs/assoc/pgl/bin/conda/conda_envs/timecourse/bin:$PATH
W=$1; T=$HOME/scratch/data/Teff
EXCL=$T/v2_reruns_20261004/scripts/excluded_v2_genes.txt
CNT=${3:-$T/hap1_quant/teff_hap1_counts_s0.tsv}   # rev2: 3rd argument = 71-library matrix (Q28.1)
NC=${SLURM_CPUS_PER_TASK:-4}
case "$2" in
  loo)         Rscript "$W/scripts/rev1_models.R" "$CNT" "$EXCL" "$W/out" loo "${SLURM_ARRAY_TASK_ID:?array index}" "$NC" ;;
  pergenotype) Rscript "$W/scripts/rev1_models.R" "$CNT" "$EXCL" "$W/out" pergenotype "$NC" ;;
  heb)         Rscript "$W/scripts/heb_rev1.R" "$CNT" "$T/jcvi_AB/AB_homoeolog_pairs.tsv" \
                 "$T/mapbias/mapping_bias_per_pair.csv" "$EXCL" "$W/inputs/run_ids.tsv" "$W/out/heb" "$NC" ;;
  *) echo "unknown step $2"; exit 2 ;;
esac
rc=$?
echo "exit=$rc"
exit $rc
