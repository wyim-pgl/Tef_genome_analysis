#!/bin/bash
#SBATCH --job-name=teff_cafe5
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --cpus-per-task=16
#SBATCH --mem=32000M
#SBATCH --output=%x_%j.out
# CAFE5 on own-hap1 A/B + 6 PLAZA orthogroup counts. Mirrors the Teff pangenome repo
# 07_Gene_family_analyses.sh (cafe5 -i counts -t ultrametric tree -k 4, no -p, no family
# filter) and adds a base (single-lambda) run for comparison. Lab wiki: cafe5 env;
# -k with -e is a silent no-op, so -e is not used; success is judged by output files.
# Usage: sbatch run_cafe5.sh <workdir containing cafe_gene_counts.tsv and cafe_tree.nwk>
set -uo pipefail
WD=${1:?workdir}
E=/data/gpfs/assoc/pgl/bin/conda/conda_envs/cafe5
export PATH=$E/bin:$PATH
cd "$WD"
ls $E/conda-meta | grep -E '^cafe-' > cafe_version.txt
T=${SLURM_CPUS_PER_TASK:-16}
rm -rf cafe_k4 cafe_base
cafe5 -i cafe_gene_counts.tsv -t cafe_tree.nwk -k 4 -c $T -o cafe_k4 > cafe_k4.log 2>&1
echo "k4 exit $?"
cafe5 -i cafe_gene_counts.tsv -t cafe_tree.nwk -c $T -o cafe_base > cafe_base.log 2>&1
echo "base exit $?"
ls cafe_k4 cafe_base
test -s cafe_k4/Gamma_family_results.txt && echo K4_OK || echo K4_MISSING
test -s cafe_base/Base_family_results.txt && echo BASE_OK || echo BASE_MISSING
