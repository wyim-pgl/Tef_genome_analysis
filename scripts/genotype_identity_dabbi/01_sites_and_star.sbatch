#!/bin/bash
#SBATCH --job-name=dabbi_id_sites
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --output=logs/sites_%j.out
# Step 1 of the D = Dabbi identity test (analysis/genotype_identity_dabbi/PREREGISTRATION.md).
#  (a) paftools.js call on the existing Dabbi (target) vs PI-494237 hap1 (query) minimap2 asm5 PAF
#  (b) diagnostic SNV filter (make_sites.py)
#  (c) allele depth of the 72 replicate-QC STAR hap1 target-exon BAMs at those sites (bcftools 1.17)
#  (d) minimap2 splice:sr indexes of hap1 and Dabbi chromosomes for the symmetric check (step 2)
# Usage, from workdir W (= ~/scratch/data/Teff/teff_genotype_identity_dabbi) holding scripts/: sbatch scripts/01_sites_and_star.sbatch
set -euo pipefail
W=$PWD; T=$HOME/scratch/data/Teff
G=$T/genome_comparison_remaining_20260924
PAF=$G/dna_alignment/hap1_vs_dabbi.paf
DAB=$G/inputs/Dabbi.chr.fa; HAPA=$G/inputs/PI494237_hap1.chr.fa
RQC=$HOME/scratch/data/Teff/teff_replicate_qc
WASP=/data/gpfs/assoc/pgl/bin/conda/conda_envs/wasp/bin
RAG=/data/gpfs/assoc/pgl/bin/conda/conda_envs/ragtag/bin
PY=$HOME/scratch/bin/conda/conda_envs/teff-tests/bin/python
mkdir -p sites geno idx
{ $RAG/minimap2 --version; $WASP/bcftools --version | head -2; $WASP/samtools --version | head -1; $PY --version; sha256sum $PAF; } > versions_step1.txt 2>&1

if [ ! -s sites/paftools_call.txt ]; then
  sort -k6,6 -k8,8n $PAF > sites/paf.sorted.paf
  $RAG/k8 $RAG/paftools.js call sites/paf.sorted.paf > sites/paftools_call.txt.tmp 2> sites/paftools_call.log
  mv sites/paftools_call.txt.tmp sites/paftools_call.txt
fi
grep -c '^V' sites/paftools_call.txt || true

$PY scripts/make_sites.py --var sites/paftools_call.txt --paf $PAF --dabbi-fa $DAB --hap1-fa $HAPA \
  --quant-fa $T/ref/HAP1.fa --rename $W/scripts/chromosome_rename.tsv --exons $RQC/targets/targets_exons.bed --out sites

# (c) STAR hap1 BAMs (MAPQ 255 already applied when subsetting); same mpileup settings as replicate QC except -d
tail -n +2 sites/sites.tsv | cut -f2,3 > sites/sites_hap1_regions.tsv
sed "s#^#$RQC/sub/#; s#\$#.bam#" $T/hap1_quant/samples.txt > geno/bams_star.txt
$WASP/bcftools mpileup -f $T/ref/HAP1.fa -R sites/sites_hap1_regions.tsv -b geno/bams_star.txt \
    -a FORMAT/AD,FORMAT/DP -q 50 -Q 20 -d 10000 --skip-indels -Ou 2> geno/star_mpileup.log \
  | $WASP/bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%AD]\n' > geno/star_ad.tsv

# (d) indexes for the symmetric check
[ -s idx/hap1.mmi ] || $RAG/minimap2 -x splice:sr -t 8 -d idx/hap1.mmi $HAPA
[ -s idx/dabbi.mmi ] || $RAG/minimap2 -x splice:sr -t 8 -d idx/dabbi.mmi $DAB
tail -n +2 sites/sites.tsv | awk 'BEGIN{OFS="\t"}{print $1,$3}' > sites/sym_hap1_regions.tsv
tail -n +2 sites/sites.tsv | awk 'BEGIN{OFS="\t"}{print $5,$6}' > sites/sym_dabbi_regions.tsv
echo DONE
