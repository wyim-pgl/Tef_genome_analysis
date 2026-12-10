#!/bin/bash
#SBATCH --job-name=qcsg_dehyd_db
#SBATCH --partition=cpu-s2-core-0
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=logs/%x_%j.out
# (1) Mean HiFi depth over the chr6A/6B dehydrin arrays of hap1 v2 (first-to-last array gene, coordinates
#     from analysis/assembly_v2/genes_changed.tsv v2 columns) and 1-Mb flanks; per array gene as well.
# (2) Dabbi (Salk_teff_dabbi_3.0) chromosome FASTA used by the genome-structure / LAI runs: N runs and
#     gap-delimited segments, and copies of its -mono LAI outputs.
set -euo pipefail
source $HOME/scratch/data/Teff/qc_subgenome_haplotype_v5_20261123/scripts/common.sh
cd $W/depth
B=bam/PI494237_HiFi.bam
$MOSDEPTH -t 4 -n --by $W/scripts/dehydrin_regions.bed mosdepth/dehydrin_regions $B
$MOSDEPTH -t 4 -n -Q 20 --by $W/scripts/dehydrin_regions.bed mosdepth/dehydrin_regions.q20 $B
$MOSDEPTH -t 4 -n --by $W/scripts/dehydrin_genes.bed mosdepth/dehydrin_genes $B
$MOSDEPTH -t 4 -n -Q 20 --by $W/scripts/dehydrin_genes.bed mosdepth/dehydrin_genes.q20 $B
mkdir -p $W/dabbi; cd $W/dabbi
G=$T/v2_reruns_20261004/genome_structure_v2
DB=$(readlink -f $G/inputs/db.fa)
sha256sum $DB > db.fa.sha256
cp $(readlink -f $G/inputs/db.idmap.tsv) db.idmap.tsv
$WASP/python3 $W/scripts/n_segments.py $DB > db.n_segments.tsv
cp $G/lai/db/db.monoA.LAI $G/lai/db/db.monoB.LAI $G/lai/db/db.perchr.LAI .
echo done > COMPLETE
