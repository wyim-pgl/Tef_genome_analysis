#!/bin/bash
#SBATCH --job-name=teff_callable
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=8:00:00
#SBATCH --output=%x_%j.out
set -uo pipefail
W=$HOME/scratch/data/Teff/het_test
export PATH=/data/gpfs/assoc/pgl/bin/conda/conda_envs/wasp/bin:$PATH
cd "$W"

# The het counts are meaningless without a denominator: RNA-seq only covers
# exons, so "per Mb of chromosome" understates density by ~an order of
# magnitude.  Count the positions actually callable at DP>=20.
echo "=== callable footprint at DP>=20 (H1A + H5A + H3B) ==="
printf "%-14s %14s %14s %12s %12s %12s\n" sample callable_bp callable_Mb het het_per_Mb hom_per_Mb
for S in D_0_Rep1 P37_2_Rep2 P55C_3_Rep3; do
  [ -s $S.srt.bam ] || continue
  cb=$(samtools depth -a -q 20 -Q 30 -r HAP1_Teff1H1A $S.srt.bam 2>/dev/null | awk '$3>=20{n++} END{print n+0}')
  cb2=$(samtools depth -a -q 20 -Q 30 -r HAP1_Teff1H5A $S.srt.bam 2>/dev/null | awk '$3>=20{n++} END{print n+0}')
  cb3=$(samtools depth -a -q 20 -Q 30 -r HAP1_Teff1H3B $S.srt.bam 2>/dev/null | awk '$3>=20{n++} END{print n+0}')
  tot=$((cb+cb2+cb3))
  het=$(bcftools view -H -v snps -i 'FMT/DP>=20 && GT="het"' $S.vcf.gz | wc -l)
  hom=$(bcftools view -H -v snps -i 'FMT/DP>=20 && GT="AA"' $S.vcf.gz | wc -l)
  printf "%-14s %14s %14.2f %12s %12s %12s\n" "$S" "$tot" "$(awk -v t=$tot 'BEGIN{print t/1e6}')" "$het" \
    "$(awk -v h=$het -v t=$tot 'BEGIN{printf "%.1f", (t>0)?h/(t/1e6):0}')" \
    "$(awk -v h=$hom -v t=$tot 'BEGIN{printf "%.1f", (t>0)?h/(t/1e6):0}')"
done
echo
echo "one het site per N callable bases:"
for S in D_0_Rep1 P37_2_Rep2 P55C_3_Rep3; do
  [ -s $S.srt.bam ] || continue
  tot=$( { samtools depth -a -q 20 -Q 30 -r HAP1_Teff1H1A $S.srt.bam; \
           samtools depth -a -q 20 -Q 30 -r HAP1_Teff1H5A $S.srt.bam; \
           samtools depth -a -q 20 -Q 30 -r HAP1_Teff1H3B $S.srt.bam; } 2>/dev/null | awk '$3>=20{n++} END{print n+0}')
  het=$(bcftools view -H -v snps -i 'FMT/DP>=20 && GT="het"' $S.vcf.gz | wc -l)
  awk -v s="$S" -v h=$het -v t=$tot 'BEGIN{printf "  %-14s 1 per %s bp\n", s, (h>0)?sprintf("%.0f", t/h):"inf"}'
done
echo DONE
