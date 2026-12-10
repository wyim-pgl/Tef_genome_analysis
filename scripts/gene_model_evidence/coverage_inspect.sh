#!/bin/bash
# Targeted, descriptive coverage inspection for claim-set genes in the coverage-flag class
# (retention class: CDS intron fully inside an exon). Only P37_2_Rep2 has an indexed P37 BAM.
# Usage (login node, read-only, small): coverage_inspect.sh <regions.bed> <out.tsv>
#   regions.bed: seqid  start0  end  gene|kind|interval   (kind = retained or flank)
# Output: bed columns + summed per-base depth (samtools bedcov) -> mean depth computed locally.
set -euo pipefail
BAM=$HOME/scratch/data/Teff/het_test/P37_2_Rep2.srt.bam
E=/data/gpfs/assoc/pgl/bin/conda/conda_envs/evidencemodeler/bin
test -s "$BAM.bai" || test -s "${BAM%.bam}.bai"
$E/samtools bedcov "$1" "$BAM" > "$2"
