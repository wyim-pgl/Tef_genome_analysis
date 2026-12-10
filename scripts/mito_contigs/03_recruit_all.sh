#!/bin/bash
#SBATCH --job-name=mito_rec
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --cpus-per-task=24
#SBATCH --mem=64G
#SBATCH --output=%x_%j.out
# Usage: sbatch 03_recruit_all.sh <workdir>
# Round 2: ALL HiFi reads -> round-1 non-redundant draft (inputs/nr1.fa) only. Reads with a primary
# alignment >= 5 kb are recruited (this also catches mt reads that round 1 lost to chromosome NUMTs),
# then re-assembled with hifiasm. Depth on nr1.fa here is not diluted by nuclear copies.
set -euo pipefail
W=$1
P=/data/gpfs/assoc/pgl/bin/conda/conda_envs
SAM=$P/wasp/bin/samtools; MM=$P/ragtag/bin/minimap2; HA=$P/ccs/bin/hifiasm
READS=$HOME/scratch/data/Teff/qv_hifi_k21_20260924/reads/m64047_210613_103336.ccs.fastq.gz
cd "$W"; mkdir -p r2 && cd r2
"$MM" -ax map-hifi --secondary=no -t 22 ../inputs/nr1.fa "$READS" 2> map.log \
  | "$SAM" view -b -F 0x904 - | "$SAM" sort -@ 2 -m 2G -o all_vs_nr1.bam -
"$SAM" index all_vs_nr1.bam
"$SAM" depth -a all_vs_nr1.bam > depth_q0.tsv
"$SAM" depth -a -Q 20 all_vs_nr1.bam > depth_q20.tsv
"$SAM" view all_vs_nr1.bam | awk '{c=$6; l=0; while(match(c,/[0-9]+[MDN=X]/)){l+=substr(c,RSTART,RLENGTH-1); c=substr(c,RSTART+RLENGTH)} if(l>=5000) print $1}' | sort -u > recruited.txt
"$SAM" view -b -N recruited.txt all_vs_nr1.bam | "$SAM" fastq - 2>/dev/null > recruited.fq
awk 'END{print NR/4}' recruited.fq > n_reads.txt
mkdir -p asm && cd asm
"$HA" -o mt2 -t 22 -l0 --primary ../recruited.fq 2> hifiasm.log
echo done > ../COMPLETE
