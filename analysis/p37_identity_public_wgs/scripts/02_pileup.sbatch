#!/bin/bash
#SBATCH --job-name=p37wgs_pile
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --cpus-per-task=2
#SBATCH --mem=6G
#SBATCH --array=1-21
#SBATCH --output=logs/pile_%A_%a.out
# Joint 5-sample mpileup per region (all covered positions, SNVs only); streamed into a counter.
# Per-sample depth cap = round(3 x mean mapped depth), min 6 (caps.txt written on first use).
set -euo pipefail
W=$HOME/scratch/data/Teff/p37_identity_public_wgs_20261118
CONDA=/data/gpfs/assoc/pgl/bin/conda/conda_envs
export PATH=$CONDA/wasp/bin:$PATH
PY=$CONDA/teff-tests/bin/python
REF=$HOME/scratch/data/Teff/ref/HAP1.fa
cd "$W"
R=$(sed -n "${SLURM_ARRAY_TASK_ID}p" regions/regions.txt)
RUNS=$(tail -n +2 runs.tsv | cut -f1 | paste -sd,)
GS=$(awk '{s+=$2}END{print s}' "$REF.fai")
CAPS=$(for r in ${RUNS//,/ }; do
  awk -F'\t' -v g=$GS '$2=="bases mapped (cigar):"{m=$3} $2=="bases duplicated:"{d=$3} END{c=int(3*(m-d)/g+0.5); if(c<6)c=6; print c}' stats/$r.stats.txt
done | paste -sd,)
echo "$R caps $CAPS" | tee -a logs/caps.txt
mkdir -p cnt
BAMS=$(for r in ${RUNS//,/ }; do echo bam/$r.bam; done)
bcftools mpileup -f "$REF" -R regions/$R.bed -a AD -q 30 -Q 20 -I -d 500 --threads 2 $BAMS 2> cnt/$R.mpileup.err \
  | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%AD]\n' \
  | $PY -I scripts/count_sites.py regions/$R.exon.bed "$RUNS" "$CAPS" cnt/$R
# RNA-diagnostic sites (all regions in task 1 only)
if [ "$SLURM_ARRAY_TASK_ID" = 1 ]; then
  bcftools mpileup -f "$REF" -T diag/diag_pos.tsv -a AD -q 30 -Q 20 -I -d 500 $BAMS 2> diag/mpileup.err \
    | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%AD]\n' | gzip > diag/diag_wgs_ad.tsv.gz
fi
echo "DONE $R"
