#!/bin/bash
#SBATCH --job-name=teff_div20
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=%x_%j.out
set -uo pipefail
REF=$HOME/scratch/data/Teff/ref
W=$HOME/scratch/data/Teff/div20
export PATH=/data/gpfs/assoc/pgl/bin/conda/conda_envs/wasp/bin:$PATH
mkdir -p "$W"; cd "$W"

printf "%-6s %11s %11s %11s %7s %7s %8s %9s\n" chr hap1_bp hap2_bp single_cov cov_pct subs vcf_rec subs_per_Mb
for n in 1 2 3 4 5 6 7 8 9 10; do
 for sg in A B; do
  c="H${n}${sg}"; r="HAP1_Teff1$c"; q="HAP2_Teff2$c"
  samtools faidx "$REF/HAP1.fa" "$r" > $c.ref.fa 2>/dev/null || continue
  samtools faidx $c.ref.fa
  samtools faidx "$REF/HAP2.fa" "$q" > $c.qry.fa 2>/dev/null || continue
  minimap2 -cx asm5 --cs=long -t 8 $c.ref.fa $c.qry.fa 2> $c.err | sort -k6,6 -k8,8n > $c.paf
  paftools.js call -f $c.ref.fa $c.paf 2> $c.log > $c.vcf
  bp=$(cut -f2 $c.ref.fa.fai); qbp=$(grep -v ">" $c.qry.fa | tr -d "\n" | wc -c)
  sc=$(grep -m1 "covered by exactly one" $c.log | awk "{print \$1}"); sc=${sc:-0}
  sb=$(grep -m1 "substitutions" $c.log | awk "{print \$1}"); sb=${sb:-0}
  vr=$(grep -c -v "^#" $c.vcf)
  printf "%-6s %11s %11s %11s %6.2f%% %7s %8s %9.3f\n" "$c" "$bp" "$qbp" "$sc" \
    "$(awk -v a=$sc -v b=$bp 'BEGIN{print (b>0)?100*a/b:0}')" "$sb" "$vr" \
    "$(awk -v s=$sb -v c=$sc 'BEGIN{print (c>0)?s/(c/1e6):0}')"
  rm -f $c.paf
 done
done
echo DONE
