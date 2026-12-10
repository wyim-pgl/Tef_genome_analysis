#!/bin/bash
#SBATCH --job-name=gs2
#SBATCH --partition=cpu-s2-core-0
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --cpus-per-task=4
#SBATCH --mem=120G
#SBATCH --output=logs/%x_%j.log
# Usage: sbatch 02_genomescope_smudge.sh <tag> <k> [smudge]
# GenomeScope 2.0 at p=2 and p=4; optional Smudgeplot 0.2.5 (KMC dump -> hetkmers -> plot).
set -euo pipefail
TAG=$1; K=$2; SM=${3:-}
export PATH=/data/gpfs/assoc/pgl/bin/conda/conda_envs/kmer_gs/bin:$PATH
W=$HOME/scratch/data/Teff/kmer_genome_size_20261118
cd $W; mkdir -p gs; H=kmc/$TAG/$TAG.nz.hist
for P in 2 4; do
  genomescope2 -i $H -o gs/${TAG}_p$P -k $K -p $P -n ${TAG}_p$P -m 1000000 > gs/${TAG}_p$P.log 2>&1 || echo "gs p$P failed"
done
if [ "$SM" = smudge ]; then
  mkdir -p smudge/$TAG; cd smudge/$TAG
  L=$(smudgeplot.py cutoff ../../$H L); U=$(smudgeplot.py cutoff ../../$H U)
  echo "L=$L U=$U" | tee cutoffs.txt
  kmc_tools transform ../../kmc/$TAG/db -ci$L -cx$U dump -s kmers.dump
  smudgeplot.py hetkmers -o $TAG < kmers.dump
  smudgeplot.py plot ${TAG}_coverages.tsv -o $TAG -k $K
  rm -f kmers.dump
fi
echo done
