#!/bin/bash
#SBATCH --job-name=ecurv_index
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=8:00:00
#SBATCH --output=%x_%j.out
# STAR index for E. curvula CERZOS_E.curvula1.0 (GCA_007726485.1), Ensembl Plants 63.
# Same parameters as the teff hap1 index (hap1_test/index): sjdbOverhang 149.
set -euo pipefail
R=$HOME/scratch/data/Teff/ref_ecurv
P=Eragrostis_curvula.CERZOS_E.curvula1.0
export PATH=/data/gpfs/assoc/pgl/bin/conda/conda_envs/wasp/bin:$PATH
cd "$R"
[ -s ecurv.fa ]  || zcat $P.dna.toplevel.fa.gz | sed 's/^>\([^ ]*\).*/>\1/' > ecurv.fa
[ -s ecurv.gtf ] || zcat $P.63.gtf.gz > ecurv.gtf
mkdir -p index
STAR --runMode genomeGenerate --runThreadN 16 --genomeDir index \
     --genomeFastaFiles ecurv.fa --sjdbGTFfile ecurv.gtf --sjdbOverhang 149 \
     --outFileNamePrefix index/
echo "exit=$?"
