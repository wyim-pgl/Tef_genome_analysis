#!/bin/bash
#SBATCH --job-name=excl_p37c
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --output=%x_%j.out
# P37C_1_Rep3 exclusion reanalysis on pronghorn (quarantine Q28.1; README analysis/exclude_P37C_1_Rep3/).
# Usage: sbatch run_pronghorn.sbatch <workdir> <stage>     stage = de | heb | refit | hebv09
#   Stage <workdir>/scripts using make_patched.sh before rsync; put flowcells in <workdir>/inputs/run_ids.tsv.
# Env: timecourse (R 4.3.3 / DESeq2 1.42.0 / edgeR), lab wiki micromamba/README.md.
set -euo pipefail
W=$1; STAGE=$2; cd "$W" || exit 1
export PATH=/data/gpfs/assoc/pgl/bin/conda/conda_envs/timecourse/bin:$PATH
T=~/scratch/data/Teff
C72=$T/hap1_quant/teff_hap1_counts_s0.tsv
EXCL=$T/v2_reruns_20261004/scripts/excluded_v2_genes.txt
AB=$T/jcvi_AB/AB_homoeolog_pairs.tsv
SIM=$T/mapbias/mapping_bias_per_pair.csv
ECC=$T/ecurv_quant/ecurv_counts_s0.tsv
S=$W/scripts/patched; NC=${SLURM_CPUS_PER_TASK:-4}
Rscript --version 2>&1 | head -1; Rscript -e 'cat("DESeq2", as.character(packageVersion("DESeq2")), "\n")'

# 71-library count matrix (column P37C_1_Rep3 removed); identical construction in every stage
mkdir -p q71
if [ ! -s q71/teff_hap1_counts_s0.tsv ]; then
  python3 - "$C72" q71/teff_hap1_counts_s0.tsv <<'EOF'
import sys
src, dst = sys.argv[1:]
import os
tmp = dst + ".tmp%d" % os.getpid()
with open(src) as f, open(tmp, "w") as o:
    hdr = f.readline().rstrip("\n").split("\t")
    j = hdr.index("P37C_1_Rep3"); assert len(hdr) == 73
    o.write("\t".join(hdr[:j] + hdr[j + 1:]) + "\n")
    for line in f:
        x = line.rstrip("\n").split("\t"); o.write("\t".join(x[:j] + x[j + 1:]) + "\n")
os.replace(tmp, dst)
EOF
fi
C71=$W/q71/teff_hap1_counts_s0.tsv
head -1 "$C71" | tr '\t' '\n' | wc -l | xargs echo "columns incl. gene id (expect 72):"
md5sum "$C72" "$C71"

run_r() {
  local step=$1 log=$2 rc=0
  shift 2
  Rscript "$@" > "$log" 2>&1 || rc=$?
  echo "$step exit=$rc"
  return "$rc"
}

case $STAGE in
de)
  run_r de72_repro de72_repro.log "$S/de_simple_v2.R" "$T/hap1_quant" de72_repro
  run_r de71 de71.log "$S/de_simple_v2.R" "$W/q71" de71
  run_r de_filter72 de_filter72.log "$W/scripts/de_filter72_variant.R" "$C72" "$EXCL" de_filter72
  mkdir -p clock71 sens71 sens72v2
  run_r clock71 clock71/clock_phase_report.txt "$S/clock_phase.R" "$C71" de71 clock71
  run_r sens71 sens71/report.txt "$S/sens_t2_diel.R" "$C71" de71 sens71
  run_r sens72v2 sens72v2/report.txt "$S/sens_t2_diel.R" "$C72" de72_repro sens72v2
  ;;
heb)
  run_r heb_v3_71 heb_v3_71.log "$S/heb_v3.R" "$W/q71" heb_v3_71
  run_r heb_p3_71 heb_p3_71.log "$S/heb_p3_simple.R" "$W/q71" heb_p3_71
  run_r v09heb71 v09heb71.log "$S/heb_v09.R" "$C71" "$AB" "$SIM" "$EXCL" v09heb71 "$NC"
  # t8 (lfcThreshold, TMM; v1-style, no 629-gene exclusion, as the original run): 72 reproduction and 71
  mkdir -p t8in72 t8in71
  ln -sf "$C72" t8in72/teff_hap1_counts_s0.tsv; ln -sf $T/heb_v3/P2_HEB_bias_corrected.csv t8in72/P2_HEB_bias_corrected.csv
  ln -sf "$C71" t8in71/teff_hap1_counts_s0.tsv; ln -sf "$W/heb_v3_71/P2_HEB_bias_corrected.csv" t8in71/P2_HEB_bias_corrected.csv
  run_r t8_72 t8_72.log "$S/t8_de_scale.R" t8in72 t8_72
  run_r t8_71 t8_71.log "$S/t8_de_scale.R" t8in71 t8_71
  ;;
hebv09)
  # rerun of heb_v09 only, after its callability threshold was changed to ceiling(2n/3) (README §1)
  rm -rf v09heb71; run_r v09heb71 v09heb71.log "$S/heb_v09.R" "$C71" "$AB" "$SIM" "$EXCL" v09heb71 "$NC"
  ;;
refit)
  # refit.R reads <dirname(OUT)>/../figures_final/inputs/run_ids.tsv
  mkdir -p rc/analysis/figures_final/inputs rc/analysis/run_confounding
  cp inputs/run_ids.tsv rc/analysis/figures_final/inputs/run_ids.tsv
  run_r refit71 refit71.log "$S/refit.R" "$C71" "$EXCL" "$ECC" rc/analysis/run_confounding/refit "$NC"
  run_r refit_p37_rep71 refit_p37_rep71.log "$S/refit_p37_rep.R" "$C71" "$EXCL" rc/analysis/run_confounding/refit
  run_r v09refit71 v09refit71.log "$S/refit_v09.R" "$C71" "$EXCL" "$ECC" v09refit71 "$NC"
  ;;
*) echo "unknown stage $STAGE"; exit 2 ;;
esac
echo "stage $STAGE done"
