#!/bin/bash
#SBATCH --job-name=mito_ctg
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --output=%x_%j.out
# Usage: sbatch 01_mito_reads.sh <workdir>
# <workdir>/inputs/cand_hap{1,2}.bed = mt-candidate unplaced contigs (HAP{h}_ seqids, BED).
# 1) per-base HiFi depth (MAPQ>=0 / >=20) on the candidates from the end_placement HiFi->own-hap BAMs
# 2) primary reads aligned to candidates -> fastq -> hifiasm (organelle draft, read-level evidence)
set -euo pipefail
W=$1
P=/data/gpfs/assoc/pgl/bin/conda/conda_envs
SAM=$P/wasp/bin/samtools     # 1.18
MM=$P/ragtag/bin/minimap2    # 2.31
HA=$P/ccs/bin/hifiasm        # 0.21.0
EP=$HOME/scratch/data/Teff/end_placement_20261003/hifi
cd "$W"
{ "$SAM" --version | head -1; "$MM" --version; "$HA" --version; } > versions.txt
for h in hap1 hap2; do
  B=$EP/$h/hifi.bam
  "$SAM" depth -a -Q 0  -b inputs/cand_$h.bed "$B" > depth_${h}_q0.tsv
  "$SAM" depth -a -Q 20 -b inputs/cand_$h.bed "$B" > depth_${h}_q20.tsv
  "$SAM" view -b -F 0x904 -L inputs/cand_$h.bed "$B" > cand_$h.bam
  "$SAM" view cand_$h.bam | awk '{print $3"\t"$5}' | sort | uniq -c > mapq_by_ctg_$h.txt
done
# union of read sets (one SMRT cell mapped to each haplotype separately)
"$SAM" fastq cand_hap1.bam 2>/dev/null > r1.fq
"$SAM" fastq cand_hap2.bam 2>/dev/null > r2.fq
cat r1.fq r2.fq | awk 'NR%4==1{keep=!($1 in s); s[$1]=1} keep' > mt_reads.fq
rm r1.fq r2.fq
awk 'END{print NR/4}' mt_reads.fq > n_reads.txt
mkdir -p asm && cd asm
"$HA" -o mt -t 16 -l0 --primary ../mt_reads.fq 2> hifiasm.log
for g in mt.p_ctg mt.a_ctg mt.p_utg mt.r_utg; do
  [ -s $g.gfa ] && awk '$1=="S"{print ">"$2"\n"$3}' $g.gfa > $g.fa
done
cd ..
echo done > COMPLETE
