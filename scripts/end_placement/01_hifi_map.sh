#!/bin/bash
#SBATCH --job-name=ep_hifi
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --cpus-per-task=24
#SBATCH --mem=64G
#SBATCH --output=%x_%j.out
# Usage: sbatch 01_hifi_map.sh <workdir> <hap1|hap2>
# HiFi (the single assembly SMRT cell) -> own haplotype (chromosomes + unplaced), one haplotype
# per run so hap1/hap2 near-identity does not drive MAPQ to 0. Supplementary kept (-Y soft clip).
set -euo pipefail
W=$1; H=$2
P=/data/gpfs/assoc/pgl/bin/conda/conda_envs
MM=$P/ragtag/bin/minimap2           # 2.31, same binary as the read_sv (Dabbi) run
SAM=$P/wasp/bin/samtools            # 1.18
READS=$HOME/scratch/data/Teff/qv_hifi_k21_20260924/reads/m64047_210613_103336.ccs.fastq.gz
case $H in hap1) REF=$HOME/scratch/data/Teff/ref/HAP1.fa;; hap2) REF=$HOME/scratch/data/Teff/ref/HAP2.fa;; *) exit 2;; esac
O=$W/hifi/$H; mkdir -p "$O"; cd "$O"
test ! -e hifi.bam
sha256sum "$REF" > ref.sha256
"$MM" --version > minimap2.version
"$MM" -ax map-hifi --secondary=no -Y -t 20 "$REF" "$READS" 2> mapping.log \
  | "$SAM" sort -@ 3 -m 3G -T sort_tmp -o hifi.bam - 2> sort.log
"$SAM" quickcheck -v hifi.bam
"$SAM" index -@ 4 hifi.bam
"$SAM" flagstat -@ 4 hifi.bam > flagstat.txt
"$SAM" idxstats hifi.bam > idxstats.tsv
echo done > COMPLETE
