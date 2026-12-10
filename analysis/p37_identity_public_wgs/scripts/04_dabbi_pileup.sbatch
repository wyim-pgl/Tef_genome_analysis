#!/bin/bash
#SBATCH --job-name=p37wgs_dpile
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --cpus-per-task=2
#SBATCH --mem=6G
#SBATCH --array=1-20
#SBATCH --output=logs/dpile_%A_%a.out
# Joint 5-sample mpileup per Dabbi chromosome; same counter and filters as 02_pileup (no exon scope).
set -euo pipefail
W=$HOME/scratch/data/Teff/p37_identity_public_wgs_20261118
CONDA=/data/gpfs/assoc/pgl/bin/conda/conda_envs
export PATH=$CONDA/wasp/bin:$PATH
PY=$CONDA/teff-tests/bin/python
REF=$HOME/scratch/data/Teff/genome_comparison_remaining_20260924/inputs/Dabbi.chr.fa
cd "$W"
R=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$REF.fai" | cut -f1)
RUNS=$(tail -n +2 runs.tsv | cut -f1 | paste -sd,)
GS=$(awk '{s+=$2}END{print s}' "$REF.fai")
CAPS=$(for r in ${RUNS//,/ }; do
  awk -F'\t' -v g=$GS '$2=="bases mapped (cigar):"{m=$3} $2=="bases duplicated:"{d=$3} END{c=int(3*(m-d)/g+0.5); if(c<6)c=6; print c}' dstats/$r.stats.txt
done | paste -sd,)
echo "$R caps $CAPS" | tee -a logs/dcaps.txt
mkdir -p dcnt
: > dcnt/empty.bed
bcftools mpileup -f "$REF" -r "$R" -a AD -q 30 -Q 20 -I -d 500 --threads 2 \
    $(for r in ${RUNS//,/ }; do echo dbam/$r.bam; done) 2> dcnt/$R.mpileup.err \
  | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%AD]\n' \
  | $PY -I scripts/count_sites.py dcnt/empty.bed "$RUNS" "$CAPS" dcnt/$R
echo "DONE $R"
