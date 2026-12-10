#!/bin/bash
#SBATCH --job-name=teff_het2
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=12:00:00
#SBATCH --output=%x_%j.out
set -uo pipefail
REF=$HOME/scratch/data/Teff/ref
Q=$HOME/scratch/data/Teff/hap1_quant
W=$HOME/scratch/data/Teff/het_test
export PATH=/data/gpfs/assoc/pgl/bin/conda/conda_envs/wasp/bin:$PATH
mkdir -p "$W"; cd "$W"

# FIX vs first attempt: bcftools mpileup only emits FORMAT/DP when it is asked
# for explicitly; the previous run requested only FORMAT/AD, so every
# 'FORMAT/DP>=20' filter errored out and returned 0.
REGION="HAP1_Teff1H1A,HAP1_Teff1H5A,HAP1_Teff1H3B"
for S in D_0_Rep1 P37_2_Rep2 P55C_3_Rep3; do
  [ -s "$Q/bam/$S.bam" ] || { echo "skip $S"; continue; }
  [ -s $S.srt.bam ] || samtools sort -@ 8 -m 3G -o $S.srt.bam "$Q/bam/$S.bam"
  [ -s $S.srt.bam.bai ] || samtools index -@ 8 $S.srt.bam
  rm -f $S.vcf.gz $S.vcf.gz.tbi
  bcftools mpileup -f "$REF/HAP1.fa" -r "$REGION" -q 30 -Q 20 -d 500 \
      -a FORMAT/AD,FORMAT/DP --threads 4 $S.srt.bam 2> $S.mpileup.err \
    | bcftools call -mv -Ov 2> $S.call.err | bgzip -c > $S.vcf.gz
  tabix -f -p vcf $S.vcf.gz
done

mb=$(awk '$1=="HAP1_Teff1H1A"||$1=="HAP1_Teff1H5A"||$1=="HAP1_Teff1H3B"{s+=$2} END{print s/1e6}' "$REF/HAP1.fa.fai")
echo "=== heterozygous-site audit; callable span ${mb} Mb (H1A+H5A+H3B) ==="
printf "%-14s %10s %10s %10s %10s %12s\n" sample snps_all DP20 het_DP20 homalt_DP20 het_per_Mb
for S in D_0_Rep1 P37_2_Rep2 P55C_3_Rep3; do
  [ -s $S.vcf.gz ] || continue
  all=$(bcftools view -H -v snps $S.vcf.gz | wc -l)
  d20=$(bcftools view -H -v snps -i 'FMT/DP>=20' $S.vcf.gz | wc -l)
  het=$(bcftools view -H -v snps -i 'FMT/DP>=20 && GT="het"' $S.vcf.gz | wc -l)
  hom=$(bcftools view -H -v snps -i 'FMT/DP>=20 && GT="AA"' $S.vcf.gz | wc -l)
  printf "%-14s %10s %10s %10s %10s %12s\n" "$S" "$all" "$d20" "$het" "$hom" \
    "$(awk -v h=$het -v m=$mb 'BEGIN{printf "%.3f", h/m}')"
done
echo
echo "=== allele balance of het calls (real heterozygosity clusters at ~0.5) ==="
for S in D_0_Rep1 P37_2_Rep2 P55C_3_Rep3; do
  [ -s $S.vcf.gz ] || continue
  printf "%-14s " "$S"
  bcftools query -f '[%AD]\n' -i 'FMT/DP>=20 && GT="het"' $S.vcf.gz \
    | awk -F, 'NF>=2{r=$1;a=$2;t=r+a; if(t>0){b=a/t;n++;s+=b; if(b>=0.35&&b<=0.65)mid++}} END{if(n>0) printf "n=%d mean_alt_frac=%.3f frac_0.35-0.65=%.3f\n", n, s/n, mid/n; else print "n=0"}'
done
echo DONE
