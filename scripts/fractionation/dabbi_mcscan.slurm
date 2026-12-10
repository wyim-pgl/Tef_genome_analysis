#!/bin/bash
#SBATCH --job-name=teff_frac_dabbi
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --output=%x_%j.out
# Dabbi (VanBuren 2020, Salk_teff_dabbi_3.0) A/B subgenomes vs Oropetium and Zoysia
# (same jcvi settings as scripts/outgroups/outgroup_mcscan.sh), plus Dabbi A vs B
# for a strict 1:1 homoeolog table.  Usage: sbatch dabbi_mcscan.slurm <workdir>
set -euo pipefail
W=${1:?workdir}
T=$HOME/scratch/data/Teff
JP=/data/gpfs/assoc/pgl/bin/conda/conda_envs/jcvi/bin
WP=/data/gpfs/assoc/pgl/bin/conda/conda_envs/wasp/bin  # seqkit (as in outgroup_mcscan.sh)
export PATH=$JP:$WP:$PATH
mkdir -p "$W"; cd "$W"
log(){ echo "$*" | tee -a run_summary.txt; }

# Dabbi BED/CDS from ab_label (selected transcript per gene; genes without CDS drop out)
grep '>' $T/ab_label/dabbi.cds | tr -d '>' | awk '{print $1}' | sort > .cdsids
for SG in A B; do
  awk -v s=$SG -F'\t' '$1 ~ ("^[0-9]+" s "$")' $T/ab_label/dabbi.bed | sort -k1,1 -k2,2n > .bed$SG
  cut -f4 .bed$SG | sort | comm -12 - .cdsids > .ids$SG
  awk 'NR==FNR{k[$1];next} ($4 in k)' .ids$SG .bed$SG > dabbi$SG.bed
  seqkit grep -f .ids$SG $T/ab_label/dabbi.cds > dabbi$SG.cds
  log "dabbi$SG: genes=$(wc -l < dabbi$SG.bed) cds=$(grep -c '>' dabbi$SG.cds)"
done
for SP in oth zjn; do
  ln -sf $T/mcscan_outgroups/$SP/$SP.bed $SP.bed; ln -sf $T/mcscan_outgroups/$SP/$SP.cds $SP.cds
  for SG in A B; do
    [ -s $SP.dabbi$SG.anchors ] || python -m jcvi.compara.catalog ortholog $SP dabbi$SG \
        --no_strip_names --cpus=16 > ortholog_${SP}_$SG.log 2>&1
    log "$SP-dabbi$SG: blocks=$(grep -c '^###' $SP.dabbi$SG.anchors)"
  done
done
[ -s dabbiA.dabbiB.anchors ] || python -m jcvi.compara.catalog ortholog dabbiA dabbiB \
    --no_strip_names --cpus=16 > ortholog_AB.log 2>&1
grep -v '^#' dabbiA.dabbiB.anchors | awk -F'\t' 'NF>=2{print $1"\t"$2}' | sort -u > dabbi_AB.all.tsv
awk -F'\t' 'NR==FNR{a[$1]++;b[$2]++;next} a[$1]==1 && b[$2]==1' dabbi_AB.all.tsv dabbi_AB.all.tsv > dabbi_AB.1to1.tsv
log "dabbi A-B strict 1:1 pairs: $(wc -l < dabbi_AB.1to1.tsv)"
sha256sum dabbi?.bed *.anchors dabbi_AB.1to1.tsv > outputs.sha256
echo COMPLETE "$(date)" > COMPLETE
