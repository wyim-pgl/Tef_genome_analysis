#!/bin/bash
#SBATCH --job-name=teff_cafe5d
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=16000M
#SBATCH --output=%x_%j.out
# Two-step CAFE5 per design (lab wiki CAFE5 5.1.0 entry; opuntia lessons):
#  1) base model with error-model estimation (-e)  -> <d>_e/Base_error_model.txt
#  2) k=1 (base) and k=3 (gamma) runs with -e<errorfile>; success judged by output files,
#     never by exit code (-k with bare -e is a silent no-op).
# Usage: sbatch run_cafe5_design.sh <workdir> <design>   (positional; no --export)
set -uo pipefail
WD=${1:?workdir}; D=${2:?design}
E=/data/gpfs/assoc/pgl/bin/conda/conda_envs/cafe5
export PATH=$E/bin:$PATH
cd "$WD"
T=${SLURM_CPUS_PER_TASK:-8}
TREE=tree_${D}.nwk; IN=${D}.gated.tsv
rm -rf ${D}_e ${D}_k1e ${D}_k3e
cafe5 -i $IN -t $TREE -e -c $T -o ${D}_e > ${D}_e.log 2>&1
EF=${D}_e/Base_error_model.txt
if [ ! -s "$EF" ]; then echo "${D} ERRMODEL_MISSING"; exit 2; fi
cafe5 -i $IN -t $TREE -e$EF -c $T -o ${D}_k1e > ${D}_k1e.log 2>&1
test -s ${D}_k1e/Base_family_results.txt && echo "${D} K1E_OK" || echo "${D} K1E_MISSING"
cafe5 -i $IN -t $TREE -k 3 -e$EF -c $T -o ${D}_k3e > ${D}_k3e.log 2>&1
test -s ${D}_k3e/Gamma_family_results.txt && echo "${D} K3E_OK" || echo "${D} K3E_MISSING"
