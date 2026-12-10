#!/bin/bash
#SBATCH --job-name=teff_ofam
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --cpus-per-task=40
#SBATCH --mem=96000M
#SBATCH --output=%x_%j.out
# OrthoFinder gene-family run (Teff own hap1 A/B, Dabbi A/B, 6 PLAZA monocots).
# Usage: sbatch run_orthofinder.sh <workdir>   (positional; no --export, quarantine Q17.1)
# Env: lab wiki micromamba/README.md `orthofinder` env; PATH exported explicitly because
# a bare sbatch otherwise dies with `mcl: command not found` (wiki guide/installs.md).
# Mirrors the Teff pangenome repo 06_Ultrametric_Species_Tree.sh options
# (-S diamond -M msa -T fasttree); MSA set to mafft as in OrthoFinder 2.5.5.
set -euo pipefail
WD=${1:?workdir}
E=/data/gpfs/assoc/pgl/bin/conda/conda_envs/orthofinder
export PATH=$E/bin:$PATH
cd "$WD"
echo "start $(date -u +%FT%TZ) host $(hostname)"
orthofinder -h | head -3 || true
conda_ver() { ls $E/conda-meta | grep -E "^$1-[0-9]" | head -1; }
for p in orthofinder diamond mcl mafft fasttree python; do conda_ver $p; done > versions.txt
rm -rf of_out
T=${SLURM_CPUS_PER_TASK:-40}
orthofinder -f proteomes -t $T -a $((T/4)) -S diamond -M msa -A mafft -T fasttree -o of_out -n teff10
R=$(ls -d of_out/Results_* | head -1)
test -s "$R/Orthogroups/Orthogroups.tsv" || { echo "ERROR: no Orthogroups.tsv"; exit 2; }
test -s "$R/Species_Tree/SpeciesTree_rooted.txt" || { echo "ERROR: no species tree"; exit 3; }
echo "done $(date -u +%FT%TZ) $R"
