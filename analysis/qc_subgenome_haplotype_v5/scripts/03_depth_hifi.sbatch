#!/bin/bash
#SBATCH --job-name=qcsg_dep_hifi
#SBATCH --partition=cpu-s2-core-0
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --cpus-per-task=32
#SBATCH --mem=96G
#SBATCH --output=logs/%x_%j.out
# Own PI-494237 HiFi reads (the SMRT cell used for QV and the k-mer survey) -> curated hap1 v2 (full FASTA,
# chromosomes + unplaced). Same mapper settings as analysis/diversity_p37_eiar (minimap2 2.22
# -ax map-hifi --secondary=no). mosdepth --by 1000000 as in the jcvi wiki (Genome-diversity, CNV between
# varieties); -n skips the per-base file only. A MAPQ >= 20 version is written as well.
set -euo pipefail
source $HOME/scratch/data/Teff/qc_subgenome_haplotype_v5_20261123/scripts/common.sh
O=$W/depth; mkdir -p "$O/bam" "$O/mosdepth" "$O/stats"; cd "$O"
S=PI494237_HiFi
$WASP/minimap2 -ax map-hifi --secondary=no -t 28 -R "@RG\tID:$S\tSM:$S\tPL:PACBIO" "$H1" "$HIFI" 2> logs_mm2_$S.err \
  | $WASP/samtools sort -@ 4 -m 3G -T bam/$S.tmp -o bam/$S.bam -
$WASP/samtools index -@ 8 bam/$S.bam
$WASP/samtools flagstat -@ 8 bam/$S.bam > stats/$S.flagstat.txt
$MOSDEPTH -t 4 -n --by 1000000 mosdepth/$S bam/$S.bam
$MOSDEPTH -t 4 -n --by 1000000 -Q 20 mosdepth/$S.q20 bam/$S.bam
echo "DONE $S"
