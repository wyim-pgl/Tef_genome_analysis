#!/bin/bash
# Run the cross-species chain (scripts/ecurv_pipeline/, unchanged) on a given tef DE folder.
# Usage: run_ecurv_chain.sh <tef_DE_dir> <harvest_list> <heb_dir> <out_dir>
# Local R stack (R 4.2.0 / DESeq2 1.38.3), the stack the canonical analysis/ecurv/ outputs were made with.
# ecurv_de_compare.R refits curvula (unaffected by the exclusion); its DE_simple_Ecurvula.csv is compared
# with the canonical file by the caller.
set -euo pipefail
R=$(cd "$(dirname "$0")/../.." && pwd); cd "$R"
TDE=$1; HT=$2; HEB=$3; OUT=$4; mkdir -p "$OUT"
RS=${RSCRIPT:-$HOME/miniconda3/envs/R/bin/Rscript}
P=scripts/ecurv_pipeline
EC=analysis/run_confounding/inputs/pronghorn__ecurv_quant__ecurv_counts_s0.tsv
TRI=analysis/ecurv/triplets.tsv; ANN=analysis/gene_model_evidence/inputs/hap1_annot.tsv
"$RS" $P/ecurv_de_compare.R "$EC" "$TRI" "$TDE" "$ANN" "$OUT" > "$OUT/report.txt" 2>&1
DEC=$OUT/DE_simple_Ecurvula.csv
"$RS" $P/conserved_drought.R "$TRI" "$DEC" "$TDE" "$ANN" "$HT" "$OUT" > "$OUT/conserved_report.txt" 2>&1
"$RS" $P/stress_index.R "$TRI" "$DEC" "$TDE" "$ANN" "$OUT" > "$OUT/stress_index_report.txt" 2>&1
"$RS" $P/followups.R analysis/ecurv/teff_marker.keep.tsv analysis/ecurv/ecurv_marker.keep.tsv "$DEC" "$TDE" \
      "$OUT/conserved_drought_triplets.csv" "$HEB" "$OUT" > "$OUT/followups_report.txt" 2>&1
"$RS" $P/divergent_enrich.R "$OUT" "$ANN" "$HEB" > "$OUT/divergent_report.txt" 2>&1
echo "ecurv chain done: $OUT"
