#!/bin/bash
#SBATCH --job-name=p37wgs_dab
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --array=1-5
#SBATCH --output=logs/dabmap_%A_%a.out
# Option A (Dabbi check): remap every read of each run (taken back out of its hap1 BAM, which keeps
# unmapped reads) to the Dabbi chromosome assembly (Salk_teff_dabbi_3.0 chromosomes; existing
# assembly from genome_comparison inputs, as in analysis/genotype_identity_dabbi). Task 1 also piles up the 5 hap1 BAMs at the
# 409,813 genome-wide hap1-vs-Dabbi diagnostic SNVs (Option B/3).
set -euo pipefail
W=$HOME/scratch/data/Teff/p37_identity_public_wgs_20261118
CONDA=/data/gpfs/assoc/pgl/bin/conda/conda_envs
export PATH=$CONDA/wasp/bin:$PATH
GI=$HOME/scratch/data/Teff/teff_genotype_identity_dabbi
MMI=$HOME/scratch/data/Teff/genome_comparison_remaining_20260924/inputs/Dabbi.chr.fa   # FASTA, indexed on the fly with -x sr (same as hap1 mapping)
cd "$W"
RUN=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" runs.tsv | cut -f1)
mkdir -p dbam dstats diag
samtools collate -@ 4 -u -O bam/$RUN.bam dbam/$RUN.col \
  | samtools fastq -@ 2 -F 0x900 - 2> /dev/null \
  | minimap2 -ax sr -t 14 -R "@RG\tID:$RUN\tSM:$RUN\tPL:ILLUMINA" "$MMI" - 2> logs/mm2dab_$RUN.err \
  | samtools fixmate -u -m - - \
  | samtools sort -@ 4 -m 2G -T dbam/$RUN.tmp -u - \
  | samtools markdup -@ 4 -s - dbam/$RUN.bam 2> dstats/$RUN.markdup.txt
samtools index dbam/$RUN.bam
samtools flagstat -@ 4 dbam/$RUN.bam > dstats/$RUN.flagstat.txt
samtools stats -@ 4 dbam/$RUN.bam | grep '^SN' > dstats/$RUN.stats.txt
if [ "$SLURM_ARRAY_TASK_ID" = 1 ]; then
  RUNS=$(tail -n +2 runs.tsv | cut -f1)
  awk -F'\t' 'NR>1{print $2"\t"$3}' $GI/sites/sites_genome.tsv | sort -k1,1 -k2,2n > diag/dabbi_diag_pos.tsv
  bcftools mpileup -f $HOME/scratch/data/Teff/ref/HAP1.fa -T diag/dabbi_diag_pos.tsv -a AD -q 30 -Q 20 -I -d 500 \
      $(for r in $RUNS; do echo bam/$r.bam; done) 2> diag/dabbi_mpileup.err \
    | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%AD]\n' | gzip > diag/dabbi_diag_wgs_ad.tsv.gz
fi
echo "DONE $RUN"
