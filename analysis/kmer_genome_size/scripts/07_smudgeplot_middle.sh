#!/bin/bash
#SBATCH --job-name=smudge
#SBATCH --partition=cpu-s2-core-0
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --cpus-per-task=4
#SBATCH --mem=120G
#SBATCH --output=logs/%x_%j.log
# Usage: sbatch 07_smudgeplot_middle.sh <tag> <k>
# Smudgeplot 0.2.5 with the streaming `hetkmers --middle` mode (the default all-position mode
# exceeded 120 GB on these k-mer sets). Uses the sorted KMC dump written by 02_genomescope_smudge.sh.
set -euo pipefail
TAG=$1; K=$2
export PATH=/data/gpfs/assoc/pgl/bin/conda/conda_envs/kmer_gs/bin:$PATH
cd $HOME/scratch/data/Teff/kmer_genome_size_20261118/smudge/$TAG
cat cutoffs.txt
smudgeplot.py hetkmers --middle -o $TAG kmers.dump
smudgeplot.py plot ${TAG}_coverages.tsv -o $TAG -k $K
echo done
