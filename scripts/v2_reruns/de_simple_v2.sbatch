#!/bin/bash
#SBATCH --job-name=v2_de_simple
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=%x_%j.out
# Usage: sbatch de_simple_v2.sbatch <scripts_dir>   (v1: de_simple_job.sh, same env)
set -uo pipefail
export PATH=/data/gpfs/assoc/pgl/bin/conda/conda_envs/timecourse/bin:$PATH
Rscript "$1/de_simple_v2.R"
rc=$?
echo "exit=$rc"
exit "$rc"
