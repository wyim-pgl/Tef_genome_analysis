#!/bin/bash
#SBATCH --job-name=kmer_missing
#SBATCH --partition=cpu-s2-core-0
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --output=logs/%x_%j.log
# Usage: sbatch 03_missing_and_probes.sh <lambda_1copy> <read_count_threshold>
# Uses the existing Merqury meryl 1.4.1 k=21 dbs (HiFi reads, curated hap1 v2, hap2 v2_2).
set -euo pipefail
LAM=$1; THR=$2
W=$HOME/scratch/data/Teff/kmer_genome_size_20261118
MQ=$HOME/scratch/data/Teff/assembly_freeze_20261004/partB/merqury_v2_2
export PATH=$HOME/scratch/data/Teff/qv_hifi_k21_20260924/tools/meryl-1.4.1/bin:/data/gpfs/assoc/pgl/bin/conda/conda_envs/kmer_gs/bin:$PATH
cd $W; mkdir -p missing probes_out
meryl --version 2>&1 | head -1
M="memory=56 threads=8"
# 1. high-count read k-mers (> THR-1) and assembly union
[ -d missing/hc.meryl ] || meryl $M greater-than $((THR-1)) $MQ/hifi.k21.meryl output missing/hc.meryl
[ -d missing/asm.meryl ] || meryl $M union-sum $MQ/hap1.meryl $MQ/hap2.meryl output missing/asm.meryl
meryl print missing/hc.meryl > missing/hc.txt
meryl print [ intersect missing/asm.meryl missing/hc.meryl ] > missing/asm_in_hc.txt
meryl print [ intersect $MQ/hap1.meryl missing/hc.meryl ] > missing/hap1_in_hc.txt
wc -l missing/*.txt
python3 scripts/missing_kmers.py --reads missing/hc.txt --asm missing/asm_in_hc.txt \
  --hap1 missing/hap1_in_hc.txt --lam $LAM --threshold $THR --out missing/missing_summary.json
# 2. repeat probes: read vs hap1/hap2 k-mer counts
for P in Sat169_dimers X00755.1 telomere; do
  meryl $M count k=21 probes/$P.fa output probes_out/$P.meryl
  meryl print [ intersect $MQ/hifi.k21.meryl probes_out/$P.meryl ] > probes_out/$P.reads.txt
  meryl print [ intersect $MQ/hap1.meryl probes_out/$P.meryl ] > probes_out/$P.hap1.txt
  meryl print [ intersect $MQ/hap2.meryl probes_out/$P.meryl ] > probes_out/$P.hap2.txt
  meryl print probes_out/$P.meryl | wc -l > probes_out/$P.nprobe.txt
done
rm -f missing/hc.txt
echo done
