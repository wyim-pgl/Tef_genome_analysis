#!/bin/bash
#SBATCH --job-name=dabbi_id_eiar
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --array=1-4
#SBATCH --output=logs/eiar_%A_%a.out
# Independent check (PREREGISTRATION.md, optional): pooled RNA reads of each group mapped to Dabbi
# (minimap2 2.31 splice:sr, MAPQ >= 20 primary) and genotyped at the EIAR panel SNPs (Jones et al. 2025,
# Zenodo 10.5281/zenodo.13837318, Dabbi coordinates). Dabbi-T-1 = panel sample teff_201 (Supplementary Data 6).
# Groups: 1 D (12 libraries), 2 P37 (11, without P37C_1_Rep3), 3 P55 (12), 4 P37C_1_Rep3.
# Usage, from workdir W after step 1: sbatch scripts/03_eiar_check.sbatch [NPAIRS_PER_LIB]
set -euo pipefail
NP=${1:-2000000}
W=$PWD; T=$HOME/scratch/data/Teff; G=$T/genome_comparison_remaining_20260924/inputs
E=$T/diversity_p37_eiar
WASP=/data/gpfs/assoc/pgl/bin/conda/conda_envs/wasp/bin
RAG=/data/gpfs/assoc/pgl/bin/conda/conda_envs/ragtag/bin
case $SLURM_ARRAY_TASK_ID in
  1) GR=D;   LIBS=$(grep -E '^DC?_' $T/hap1_quant/samples.txt) ;;
  2) GR=P37; LIBS=$(grep -E '^P37C?_' $T/hap1_quant/samples.txt | grep -v '^P37C_1_Rep3$') ;;
  3) GR=P55; LIBS=$(grep -E '^P55C?_' $T/hap1_quant/samples.txt) ;;
  4) GR=P37C_1_Rep3; LIBS=P37C_1_Rep3; NP=$((NP * 4)) ;;
esac
mkdir -p eiar/$GR; cd eiar/$GR
echo "$LIBS" > libraries.txt
L=$((NP * 4))
if [ ! -s dabbi.bam.bai ]; then
  r1() { set +e +o pipefail; for S in $LIBS; do zcat $T/RNASeq/${S}_R1.fastq.gz | head -n $L; done; }
  r2() { set +e +o pipefail; for S in $LIBS; do zcat $T/RNASeq/${S}_R2.fastq.gz | head -n $L; done; }
  $RAG/minimap2 -ax splice:sr -t 14 --secondary=no $W/idx/dabbi.mmi <(r1) <(r2) 2> minimap2.log \
    | $WASP/samtools view -u -F 0x904 -q 20 - \
    | $WASP/samtools sort -@4 -m 2G -T dabbi.tmp -o dabbi.bam -
  $WASP/samtools index dabbi.bam
fi
$WASP/samtools flagstat dabbi.bam > dabbi.flagstat
$WASP/bcftools mpileup -f $G/Dabbi.chr.fa -T $E/panel.sites.tsv.gz -a FORMAT/AD,FORMAT/DP -q 20 -Q 20 -d 10000 \
    --skip-indels -Ou dabbi.bam 2> mpileup.log \
  | $WASP/bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%AD]\n' > panel_ad.tsv
wc -l panel_ad.tsv
echo DONE
