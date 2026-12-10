#!/bin/bash
# P37C_1_Rep3 exclusion (author decision 2026-10-08, quarantine Q28.1).
# Generate path-patched analysis scripts in patched/, or prepare a self-contained scripts/ folder for Pronghorn.
# Usage: bash make_patched.sh [staged_scripts_dir]
# The generated patches adjust input/output paths and, for heb_v09.R, the library-count labels and
# callability threshold described below. Other scripts are copied unchanged.
#   - the gene filter rowSums(cts >= 10) >= 3 is computed over whatever count matrix is passed:
#     with the 71-library matrix it is recomputed over 71 libraries (filter decision, README §1).
#   - MIN_N = 48 (pooled HEB / P3 pair callability) is kept as the absolute number (48/71 = 67.6 %, i.e. at least
#     two-thirds); heb_v09.R uses ceiling(2n/3) for the same reason (48 / 24 / 18 for 71 / 35 / 26 libraries).
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
R=$(cd "$here/../.." && pwd)
if (( $# > 1 )); then
  echo "usage: $0 [staged_scripts_dir]" >&2
  exit 2
fi
dest=${1:-$here}
P="$dest/patched"; mkdir -p "$P"
if [[ "$(cd "$dest" && pwd)" != "$here" ]]; then
  cp "$here/"*.py "$here/"*.R "$here/"*.sbatch "$here/run_ecurv_chain.sh" "$dest/"
  cp "$here/patched/t5_vanburen_heb_on_ours.R" "$P/"
fi

# de_simple_v2.R: Q and OUT from the command line (args: <counts_dir> <out_dir>)
sed -e 's|^Q   <- path.expand("~/scratch/data/Teff/hap1_quant")|ARGS <- commandArgs(trailingOnly = TRUE); Q <- ARGS[1]   # exclude_P37C_1_Rep3: was ~/scratch/data/Teff/hap1_quant|' \
    -e 's|^OUT <- path.expand("~/scratch/data/Teff/v2_reruns_20261004/de_simple_v2"); dir.create(OUT, showWarnings = FALSE)   # v2|OUT <- ARGS[2]; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)   # exclude_P37C_1_Rep3|' \
    "$R/scripts/v2_reruns/de_simple_v2.R" > "$P/de_simple_v2.R"

# heb_v3.R and heb_p3_simple.R: Q and OUT from the command line
for f in heb_v3 heb_p3_simple; do
  sed -e 's|^Q   <- path.expand("~/scratch/data/Teff/hap1_quant")|ARGS <- commandArgs(trailingOnly = TRUE); Q <- ARGS[1]   # exclude_P37C_1_Rep3|' \
      -e 's|^OUT <- path.expand("~/scratch/data/Teff/heb_[a-z0-9_]*"); dir.create(OUT, showWarnings = FALSE)|OUT <- ARGS[2]; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)   # exclude_P37C_1_Rep3|' \
      "$R/scripts/hap1_pipeline/$f.R" > "$P/$f.R"
done

# heb_v09.R: labels carry the library count actually used (pooled71 / control35 / control_noT0_26), and the
# callability threshold is ceiling(2n/3) so that the pooled fit uses the same 48 as heb_v3.R (round() gave 47 for 71)
sed -e 's|^p2("pooled72", seq_len(ncol(cts)))|p2(paste0("pooled", ncol(cts)), seq_len(ncol(cts)))   # exclude_P37C_1_Rep3: label = n libraries|' \
    -e 's|^p2("control36", which(coldata$condition == "control"))|p2(paste0("control", sum(coldata$condition == "control")), which(coldata$condition == "control"))|' \
    -e 's|^p2("control_noT0_27", which(coldata$condition == "control" \& coldata$time != "0"))|p2(paste0("control_noT0_", sum(coldata$condition == "control" \& coldata$time != "0")), which(coldata$condition == "control" \& coldata$time != "0"))|' \
    -e 's|  ns <- length(samp); MIN_N <- as.integer(round(ns \* 2 / 3))|  ns <- length(samp); MIN_N <- as.integer(ceiling(ns * 2 / 3))   # exclude_P37C_1_Rep3: at least two-thirds (48/71, 24/35, 18/26); identical to round() for 72/36/27|' \
    "$R/scripts/v09_reviewer_checks/heb_v09.R" > "$P/heb_v09.R"

# unchanged (already take paths as arguments): refit.R, refit_p37_rep.R, refit_v09.R, t8_de_scale.R,
# clock_phase.R, sens_t2_diel.R -> copied verbatim so the pronghorn run is self-contained
cp "$R/scripts/run_confounding/refit.R" "$R/scripts/run_confounding/refit_p37_rep.R" \
   "$R/scripts/v09_reviewer_checks/refit_v09.R" "$R/scripts/hap1_pipeline/t8_de_scale.R" \
   "$R/scripts/hap1_pipeline/clock_phase.R" "$R/scripts/hap1_pipeline/sens_t2_diel.R" "$P/"

for f in de_simple_v2 heb_v3 heb_p3_simple heb_v09; do
  n=$(grep -c "exclude_P37C_1_Rep3" "$P/$f.R" || true)
  echo "$f.R: $n patched line(s)"; [ "$n" -ge 1 ] || { echo "patch failed: $f" >&2; exit 1; }
done
