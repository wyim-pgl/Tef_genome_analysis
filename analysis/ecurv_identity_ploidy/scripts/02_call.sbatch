#!/bin/bash
#SBATCH --job-name=ecid_call
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=logs/call_%j.out
# (1) Joint SNV calling over the 24 E. curvula target-exon BAMs on CERZOS (bcftools 1.17, wasp env),
#     one process per pseudochromosome, same options as the tef replicate-QC call except -d 1000.
# (2) Allele-depth tables for E. curvula and for the existing tef hap1 call
#     (teff_replicate_qc/calls.vcf.gz, job 6192032; positive control).
# (3) Callable bases (samtools depth, MAPQ >= 50, BQ >= 20, depth >= 20) per library and in all
#     libraries of a group, for E. curvula and for each tef genotype.
# Usage: sbatch 02_call.sbatch W
set -euo pipefail
W=$1; T=$HOME/scratch/data/Teff; REF=$T/ref_ecurv/ecurv.fa
TQ=$T/teff_replicate_qc
export PATH=/data/gpfs/assoc/pgl/bin/conda/conda_envs/wasp/bin:$PATH
cd "$W"; mkdir -p vcf tables
sed 's#^#sub/#; s#$#.bam#' $T/ecurv_quant/samples.txt > bams.txt
# local symlink + .fai so the shared reference folder is not written to
ln -sf $REF ref.fa; [ -s ref.fa.fai ] || samtools faidx ref.fa; REF=$W/ref.fa
for c in 1 2 3 4 5 6 7; do
  [ -s vcf/$c.bcf ] && continue
  ( bcftools mpileup -f $REF -r $c -T targets/targets_exons.bed -b bams.txt \
      -a FORMAT/AD,FORMAT/DP -q 50 -Q 20 -d 1000 --skip-indels -Ou 2> vcf/$c.mpileup.log \
    | bcftools call -mv -Ob -o vcf/$c.bcf.tmp && mv vcf/$c.bcf.tmp vcf/$c.bcf ) &
done
wait
[ -s calls.vcf.gz.csi ] || { bcftools concat -Oz -o calls.vcf.gz vcf/{1..7}.bcf && bcftools index -f calls.vcf.gz; }
Q='%CHROM\t%POS\t%REF\t%ALT\t%QUAL[\t%AD]\n'
bcftools query -l calls.vcf.gz | xargs -n1 basename | sed 's/\.bam$//' > tables/ecurv_samples.txt
bcftools view -v snps -m2 -M2 calls.vcf.gz | bcftools query -f "$Q" | gzip > tables/ecurv_ad.tsv.gz
bcftools query -l $TQ/calls.vcf.gz | xargs -n1 basename | sed 's/\.bam$//' > tables/teff_samples.txt
bcftools view -v snps -m2 -M2 $TQ/calls.vcf.gz | bcftools query -f "$Q" | gzip > tables/teff_ad.tsv.gz
# callable bases: column k+2 = depth of library k; counts per library and "all libraries >= 20"
callable() {  # $1 = label, $2 = bed, rest = bams
  local lab=$1 bed=$2; shift 2
  samtools depth -a -Q 50 -q 20 -b "$bed" "$@" \
    | awk -v lab="$lab" '{a=1; for(i=3;i<=NF;i++){ if($i>=20) c[i]++; else a=0 } n++; all+=a}
        END{printf "%s\tall\t%d\t%d\n", lab, all, n; for(i=3;i<=NF;i++) printf "%s\tlib%d\t%d\t%d\n", lab, i-2, c[i], n}'
}
sort -k1,1 -k2,2n $TQ/targets/targets_exons.bed | awk 'BEGIN{OFS="\t"} {
  if($1==c && $2<=e){ if($3>e) e=$3 } else { if(c!="") print c,s,e; c=$1; s=$2; e=$3 } } END{print c,s,e}' > tables/teff_targets_merged.bed
{
  callable ecurv targets/targets_exons.bed $(cat bams.txt)
  for g in D P37 P55; do
    callable teff_$g tables/teff_targets_merged.bed $(grep -E "^${g}C?_" $T/hap1_quant/samples.txt | sed "s#^#$TQ/sub/#; s#\$#.bam#")
  done
} > tables/callable.tsv
for g in D P37 P55; do grep -E "^${g}C?_" $T/hap1_quant/samples.txt > tables/teff_${g}_order.txt; done
bcftools --version | head -2 > tables/versions.txt; samtools --version | head -1 >> tables/versions.txt
echo DONE
