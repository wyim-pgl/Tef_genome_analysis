#!/bin/bash
#SBATCH --job-name=dabbi_id_sum
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=logs/sum_%j.out
# Step 4: per-library / per-genotype summaries, verdict, and the EIAR panel comparison.
# Usage, from workdir W after steps 1-3: sbatch scripts/04_summarize.sbatch
set -euo pipefail
W=$PWD; T=$HOME/scratch/data/Teff; E=$T/diversity_p37_eiar
WASP=/data/gpfs/assoc/pgl/bin/conda/conda_envs/wasp/bin
PY=$HOME/scratch/bin/conda/conda_envs/teff-tests/bin/python
$PY scripts/summarize.py --work $W --samples $T/hap1_quant/samples.txt --out results
[ -s eiar/panel_gt.tsv.gz ] || $WASP/bcftools query -H -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' $E/EIAR_filtered.vcf.gz \
  | gzip > eiar/panel_gt.tsv.gz
$PY scripts/eiar_compare.py --work $W --panel-gt eiar/panel_gt.tsv.gz --out results
# P37 HiFi (Dabbi-mapped) genotypes at diagnostic sites that are panel sites: expected hap1 allele (hom-alt)
tail -n +2 sites/sites.tsv | awk 'BEGIN{OFS="\t"}{print $5,$6}' > results/diag_dabbi_regions.tsv
$WASP/bcftools query -R results/diag_dabbi_regions.tsv -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' $E/p37.named.vcf.gz \
  > results/p37_hifi_at_diag.tsv || true
cut -f5 results/p37_hifi_at_diag.tsv | sort | uniq -c
echo DONE
