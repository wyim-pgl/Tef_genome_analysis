#!/bin/bash
#SBATCH --job-name=dabbi_id_sym
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --array=1-72%24
#SBATCH --output=logs/sym_%A_%a.out
# Step 2 (symmetric reference-bias check): the first NPAIRS read pairs of each library are mapped with the
# same aligner (minimap2 2.31 -x splice:sr) to hap1 chromosomes and to Dabbi chromosomes; primary reads with
# MAPQ >= 20 overlapping the diagnostic sites are kept, and allele depths are counted at the sites in each
# reference's own coordinates.
# Usage, from workdir W: sbatch scripts/02_symmetric_map.sbatch [NPAIRS]
set -euo pipefail
NPAIRS=${1:-4000000}
W=$PWD; T=$HOME/scratch/data/Teff; G=$T/genome_comparison_remaining_20260924/inputs
WASP=/data/gpfs/assoc/pgl/bin/conda/conda_envs/wasp/bin
RAG=/data/gpfs/assoc/pgl/bin/conda/conda_envs/ragtag/bin
S=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $T/hap1_quant/samples.txt)
mkdir -p sym/$S; cd sym/$S
L=$((NPAIRS * 4))
for R in hap1 dabbi; do
  if [ $R = hap1 ]; then FA=$G/PI494237_hap1.chr.fa; REG=$W/sites/sym_hap1_regions.tsv
  else FA=$G/Dabbi.chr.fa; REG=$W/sites/sym_dabbi_regions.tsv; fi
  awk 'BEGIN{OFS="\t"}{print $1,$2-1,$2}' $REG > $R.sites.bed
  if [ ! -s $R.bam.bai ]; then
    $RAG/minimap2 -ax splice:sr -t 7 --secondary=no $W/idx/$R.mmi \
        <(zcat $T/RNASeq/${S}_R1.fastq.gz | head -n $L) <(zcat $T/RNASeq/${S}_R2.fastq.gz | head -n $L) 2> $R.minimap2.log \
      | $WASP/samtools view -u -F 0x904 -q 20 -L $R.sites.bed - \
      | $WASP/samtools sort -@2 -m 1G -T $R.tmp -o $R.bam -
    $WASP/samtools index $R.bam
  fi
  $WASP/bcftools mpileup -f $FA -R $REG -a FORMAT/AD,FORMAT/DP -q 20 -Q 20 -d 10000 --skip-indels -Ou $R.bam 2> $R.mpileup.log \
    | $WASP/bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%AD]\n' > $R.ad.tsv
done
wc -l hap1.ad.tsv dabbi.ad.tsv
echo DONE
