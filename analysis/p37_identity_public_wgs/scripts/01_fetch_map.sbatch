#!/bin/bash
#SBATCH --job-name=p37wgs_map
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --array=1-5
#SBATCH --output=logs/map_%A_%a.out
# One public WGS run per task: ENA fastq.gz download (md5-checked), minimap2 -ax sr to the
# archived hap1 (same FASTA as refbias_genomewide), fixmate/sort/markdup. FASTQ deleted after mapping.
set -euo pipefail
W=$HOME/scratch/data/Teff/p37_identity_public_wgs_20261118
CONDA=/data/gpfs/assoc/pgl/bin/conda/conda_envs
export PATH=$CONDA/wasp/bin:$PATH          # minimap2, samtools 1.18
REF=$HOME/scratch/data/Teff/ref/HAP1.fa
cd "$W"
line=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" runs.tsv)   # header on line 1
RUN=$(cut -f1 <<<"$line"); U1=$(cut -f4 <<<"$line"); U2=$(cut -f5 <<<"$line")
M1=$(cut -f6 <<<"$line"); M2=$(cut -f7 <<<"$line")
mkdir -p fq bam stats
for k in 1 2; do
  u=$U1; m=$M1; [ $k = 2 ] && { u=$U2; m=$M2; }
  f=fq/${RUN}_$k.fastq.gz
  for try in 1 2 3; do
    if [ -s "$f" ] && [ "$(md5sum "$f" | cut -d' ' -f1)" = "$m" ]; then break; fi
    wget -q -O "$f" "https://$u" || true
  done
  [ "$(md5sum "$f" | cut -d' ' -f1)" = "$m" ] || { echo "md5 FAIL $f"; exit 1; }
  echo "md5 OK $f $m"
done
minimap2 -ax sr -t 14 -R "@RG\tID:$RUN\tSM:$RUN\tPL:ILLUMINA" "$REF" fq/${RUN}_1.fastq.gz fq/${RUN}_2.fastq.gz 2> logs/mm2_$RUN.err \
  | samtools fixmate -u -m - - \
  | samtools sort -@ 4 -m 2G -T bam/$RUN.tmp -u - \
  | samtools markdup -@ 4 -s - bam/$RUN.bam 2> stats/$RUN.markdup.txt
samtools index bam/$RUN.bam
samtools flagstat -@ 4 bam/$RUN.bam > stats/$RUN.flagstat.txt
samtools stats -@ 4 bam/$RUN.bam | grep '^SN' > stats/$RUN.stats.txt
rm -f fq/${RUN}_1.fastq.gz fq/${RUN}_2.fastq.gz
echo "DONE $RUN"
