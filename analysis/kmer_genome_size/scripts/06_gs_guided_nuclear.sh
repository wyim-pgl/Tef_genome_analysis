#!/bin/bash
#SBATCH --job-name=gs_guided
#SBATCH --partition=cpu-s2-core-0
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --output=logs/%x_%j.log
# Usage: sbatch 06_gs_guided_nuclear.sh <tag> <k> <lambda_init_half>
# 1) GenomeScope 2.0 p=2 and p=4 with the initial k-mer coverage set to half the main (1C) peak
#    (default fits lock onto the main peak as the 1-copy peak; see README).
# 2) Same after removing organellar k-mers (E. tef plastid + 392 v1 organellar contigs).
set -euo pipefail
TAG=$1; K=$2; L=$3
export PATH=/data/gpfs/assoc/pgl/bin/conda/conda_envs/kmer_gs/bin:$PATH
W=$HOME/scratch/data/Teff/kmer_genome_size_20261118
cd $W; mkdir -p gs kmc/org$K tmp/org_$TAG
[ -f kmc/org$K/db.kmc_pre ] || kmc -fm -k$K -t8 -m16 -ci1 nuclear/organelle.fa kmc/org$K/db tmp/org_$TAG
kmc_tools simple kmc/$TAG/db kmc/org$K/db kmers_subtract kmc/$TAG/nuc
kmc_tools transform kmc/$TAG/nuc histogram kmc/$TAG/${TAG}_nuc.hist -cx1000000
awk '$2>0' kmc/$TAG/${TAG}_nuc.hist > kmc/$TAG/${TAG}_nuc.nz.hist
for H in $TAG ${TAG}_nuc; do
  for P in 2 4; do
    genomescope2 -i kmc/$TAG/$H.nz.hist -o gs/${H}_p${P}_l -k $K -p $P -l $L -n ${H}_p${P}_l > gs/${H}_p${P}_l.log 2>&1 || echo "fail $H p$P"
  done
done
# sums for direct size estimates: total k-mer instances with count >= 6 (raw and nuclear)
for H in $TAG ${TAG}_nuc; do
  awk -v h=$H '$1>=6{s+=$1*$2} {t+=$1*$2} END{printf "%s\tsum_ge6=%.0f\tsum_all=%.0f\n", h, s, t}' kmc/$TAG/$H.nz.hist
done | tee gs/${TAG}_sums.tsv
rm -rf tmp/org_$TAG kmc/$TAG/nuc.kmc_*
echo done
