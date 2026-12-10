#!/bin/bash
#SBATCH --job-name=ep_hic
#SBATCH --partition=cpu-s2-core-0
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --output=%x_%j.out
# Usage: sbatch 02_hic_map.sh <workdir> <hap1|hap2>
# Full Hi-C library (325.9 M pairs, the same staged files as the 1% pilot) -> one haplotype with
# bwa mem -5SP (pilot settings), streamed to a compact pairs table; no BAM kept.
set -euo pipefail
W=$1; H=$2
P=/data/gpfs/assoc/pgl/bin/conda/conda_envs
BWA=$P/hic/bin/bwa                  # 0.7.19, as in the pilot
PY=$P/wasp/bin/python3
PIGZ=$P/wasp/bin/pigz
ST=$HOME/scratch/data/Teff/Teff_genome_publication/hic_qc/staged
R1=$ST/CKDL210007521-1a_L6_1_clean.rd_val_1.fq.gz
R2=$ST/CKDL210007521-1a_L6_2_clean.rd_val_2.fq.gz
O=$W/hic/$H; mkdir -p "$O"; cd "$O"
test ! -e pairs.tsv.gz
case $H in
  hap1) IDX=$HOME/scratch/data/Teff/Teff_genome_publication/hic_qc/reference/HAP1.fa ;;   # existing pilot index, read-only
  hap2) mkdir -p ref; cp $HOME/scratch/data/Teff/ref/HAP2.fa ref/HAP2.fa; "$BWA" index ref/HAP2.fa 2> index.log; IDX=$O/ref/HAP2.fa ;;
  *) exit 2 ;;
esac
sha256sum "$IDX" > ref.sha256
"$BWA" mem -t 29 -5SP "$IDX" "$R1" "$R2" 2> bwa.log \
  | "$PY" "$W/scripts/hic_pairs.py" 2> pairs.stats \
  | "$PIGZ" -p 3 > pairs.tsv.gz
"$PIGZ" -t pairs.tsv.gz
echo done > COMPLETE
