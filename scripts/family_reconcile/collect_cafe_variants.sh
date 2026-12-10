#!/bin/bash
# Collect the CAFE5 robustness variants from pronghorn and summarise them (2026-10-04).
# Jobs: noZ 6186873/6186874, clock 6186875/6186876, mpl 6186877/6186878, TEfilt 6186879/6186880
# (sbatch scripts/gene_families/run_cafe5_design.sh <variant dir> <design>; success = output files).
# Usage: bash scripts/family_reconcile/collect_cafe_variants.sh <stage_dir>
set -euo pipefail
S=${1:?stage dir}
R=$(cd "$(dirname "$0")/../.." && pwd)
P=scratch/data/Teff/family_reconcile_20261004/cafe
O=$R/analysis/family_reconcile/cafe_variants
mkdir -p "$S/cafe_runs" "$O"
for v in noZ clock mpl TEfilt; do
  for d in own_AB dabbi_AB; do
    for k in k1e k3e; do
      pre=$([ $k = k1e ] && echo Base || echo Gamma)
      mkdir -p "$S/cafe_runs/$v/${d}_$k"
      scp -q pronghorn:$P/$v/${d}_$k/${pre}_{family_results.txt,change.tab,branch_probabilities.tab,asr.tre,results.txt} "$S/cafe_runs/$v/${d}_$k/"
    done
  done
  for d in own_AB dabbi_AB; do scp -q pronghorn:$P/$v/$d.gate70_excluded.tsv "$O/$v.$d.gate70_excluded.tsv"; done
  python3 "$R/scripts/gene_families/cafe_summary.py" "$S/cafe_runs/$v" "$R/analysis/gene_families/orthogroup_counts_annotated.tsv.gz" "$S/cafe_sum/$v" > /dev/null
  cp "$S/cafe_sum/$v/cafe_summary.json" "$O/$v.cafe_summary.json"
  cp "$S/cafe_sum/$v/cafe_replicated_tef_calls.tsv" "$O/$v.cafe_replicated_tef_calls.tsv"
done
scp -q pronghorn:$P/TEfilt/te_og_flags.tsv "$O/TEfilt.te_og_flags.tsv"
python3 "$R/scripts/family_reconcile/cafe_variants_compare.py" \
  --baseline "$R/analysis/gene_families/cafe/cafe_replicated_tef_calls.tsv" \
  --variant noZ="$S/cafe_sum/noZ" --variant TEfilt="$S/cafe_sum/TEfilt" \
  --variant clock="$S/cafe_sum/clock" --variant mpl="$S/cafe_sum/mpl" \
  --te-flags "$O/TEfilt.te_og_flags.tsv" --out "$O"
