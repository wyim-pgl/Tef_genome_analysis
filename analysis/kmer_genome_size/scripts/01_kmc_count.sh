#!/bin/bash
#SBATCH --job-name=kmc_count
#SBATCH --partition=cpu-s2-core-0
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=logs/%x_%j.log
# Usage: sbatch --job-name=kmc_<tag> 01_kmc_count.sh <tag> <k> <fofn>
# Counts canonical k-mers with KMC, writes a full histogram (to 1e6) for GenomeScope 2.0.
set -euo pipefail
TAG=$1; K=$2; FOFN=$3
ENV=/data/gpfs/assoc/pgl/bin/conda/conda_envs/kmer_gs
export PATH=$ENV/bin:$PATH
W=$HOME/scratch/data/Teff/kmer_genome_size_20261118
cd $W
mkdir -p kmc/$TAG tmp/$TAG
kmc 2>&1 | head -1 || true
kmc -k$K -t${SLURM_CPUS_PER_TASK} -m48 -ci1 -cs1000000 @$FOFN kmc/$TAG/db tmp/$TAG
kmc_tools transform kmc/$TAG/db histogram kmc/$TAG/$TAG.hist -cx1000000
# drop empty tail rows to keep the file small
awk '$2>0' kmc/$TAG/$TAG.hist > kmc/$TAG/$TAG.nz.hist
rm -rf tmp/$TAG
echo done
