#!/bin/bash
#SBATCH --job-name=rqc_call
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --cpus-per-task=20
#SBATCH --mem=40G
#SBATCH --output=logs/call_%j.out
# Joint SNV calling over the 72 target-exon BAMs (bcftools 1.17, wasp env), one process per
# chromosome-anchored contig (max depth 250 reads per library and position), then concatenation. Also gene-body read counts.
# Usage: sbatch call_genotypes.sbatch W
set -euo pipefail
W=$1; T=$HOME/scratch/data/Teff; REF=$T/ref/HAP1.fa
export PATH=/data/gpfs/assoc/pgl/bin/conda/conda_envs/wasp/bin:$PATH
cd "$W"; mkdir -p vcf
sed 's#^#sub/#; s#$#.bam#' $T/hap1_quant/samples.txt > bams.txt
cut -f1 targets/targets_exons.bed | sort -u > vcf/contigs.txt
while read c; do
  [ -s vcf/$c.bcf ] && continue
  ( bcftools mpileup -f $REF -r $c -T targets/targets_exons.bed -b bams.txt \
      -a FORMAT/AD,FORMAT/DP -q 50 -Q 20 -d 250 --skip-indels -Ou 2> vcf/$c.mpileup.log \
    | bcftools call -mv -Ob -o vcf/$c.bcf.tmp && mv vcf/$c.bcf.tmp vcf/$c.bcf ) &
  while [ "$(jobs -rp | wc -l)" -ge 20 ]; do sleep 5; done
done < vcf/contigs.txt
wait
[ -s calls.vcf.gz.csi ] || bcftools concat -Oz -o calls.vcf.gz $(sed 's#^#vcf/#; s#$#.bcf#' vcf/contigs.txt)
[ -s calls.vcf.gz.csi ] || bcftools index -f calls.vcf.gz
bcftools view -H -v snps -m2 -M2 calls.vcf.gz | wc -l
# gene-body coverage: reads (each mate counted; -p without --countReadPairs) per transcript bin (featureCounts, subread 2.0.6; bins = meta-features of
# their genomic pieces, read assigned to the bin with the largest overlap), normalised by bin length later.
# (samtools bedcov per-base depth over 35k bins x 72 deep BAMs took ~20 min per library.)
awk 'BEGIN{OFS="\t"; print "GeneID","Chr","Start","End","Strand"} {print $4,$1,$2+1,$3,"+"}' \
  targets/genebody_bins.bed > targets/genebody_bins.saf
/data/gpfs/assoc/pgl/bin/conda/conda_envs/subread206/bin/featureCounts -T 20 -F SAF -s 0 -p --largestOverlap \
  -a targets/genebody_bins.saf -o genebody_counts.tsv $(cat bams.txt) > genebody_counts.log 2>&1
echo DONE
