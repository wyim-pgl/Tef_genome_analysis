#!/bin/bash
#SBATCH --job-name=p37cur_step
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --partition=cpu-s2-core-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --output=logs/step_%x_%j.out
# One pipeline step per submission (submit with --job-name=<step> and --dependency as needed).
#   tandem   build_tandem.py (needs hmm_out/)
#   shared   shared_response.py (needs tandem/, repo/)
#   matrix   fcM_matrix.py + array_matrix.py (needs fcM/, tandem/)
#   de       de_recount.R on unique, fraction and collapsed-fraction matrices
#   arrays   array_expression.py + recount_compare.py (needs shared/, recount/de_*)
set -euo pipefail
T=$HOME/scratch/data/Teff
W=$T/p37_curvula_genes_20261027
ENV=$HOME/scratch/bin/conda/conda_envs
PY=$ENV/teff-tests/bin/python
RS=$ENV/timecourse/bin/Rscript
cd "$W"
STEP=${1:-$SLURM_JOB_NAME}
echo "step $STEP on $(hostname) $(date)"
case "$STEP" in
  tandem) $PY scripts/build_tandem.py "$W/tandem"
          $PY scripts/copy_number.py "$W/tandem" "$W/copynum" ;;
  shared) $PY scripts/shared_response.py "$W/repo" "$W/tandem" "$W/shared" 2000 2000 ;;
  matrix) $PY scripts/fcM_matrix.py "$W"
          $PY scripts/array_matrix.py "$W" arr_og10 ;;
  de)     X=$T/v2_reruns_20261004/scripts/excluded_v2_genes.txt
          $RS scripts/de_recount.R recount/tef_unique.tsv recount/curvula_unique.tsv $X recount/de_unique
          $RS scripts/de_recount.R recount/tef_fraction.tsv recount/curvula_fraction.tsv $X recount/de_fraction
          $RS scripts/de_recount.R recount/tef_fraction_collapsed_arr_og10.tsv recount/curvula_fraction_collapsed_arr_og10.tsv $X recount/de_collapsed_fraction ;;
  nocook) X=$T/v2_reruns_20261004/scripts/excluded_v2_genes.txt
          $RS scripts/de_recount.R recount/tef_unique.tsv recount/curvula_unique.tsv $X recount/de_unique_nocook nocook
          $RS scripts/de_recount.R recount/tef_fraction.tsv recount/curvula_fraction.tsv $X recount/de_fraction_nocook nocook ;;
  arrays) $PY scripts/array_expression.py "$W" "$W/shared" "$W/arrays" 2000
          $PY scripts/recount_compare.py "$W/repo" "$W" "$W/arrays" ;;
  *) echo "unknown step $STEP"; exit 1 ;;
esac
echo "done $STEP $(date)"
