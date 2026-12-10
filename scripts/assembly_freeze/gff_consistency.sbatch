#!/bin/bash
#SBATCH --job-name=af_gffchk
#SBATCH --partition=cpu-s2-core-0
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --output=%x_%j.out
# Usage: sbatch gff_consistency.sbatch <scripts_dir> <hap 1|2> <tag> <fasta> <gff3> <gtf> <removed_gff3> <failed_gff3>
set -euo pipefail
source "$1/common.sh"
H=$2; TAG=$3; FA=$4; GFF=$5; GTF=$6; RM=$7; FL=$8
GR=$P/wasp/bin/gffread
O=$W/partB/gff_$TAG/hap$H; test ! -e "$O"; mkdir -p "$O"; cd "$O"
sha256sum "$FA" "$GFF" "$GTF" > inputs.sha256
"$GR" --version > gffread.version 2>&1
[ -e "$FA.fai" ] || { echo "missing fai" >&2; exit 3; }
"$GR" -g "$FA" -x cds.fa -y pep.fa "$GFF" 2> gffread.log
"$PY" "$1/gff_consistency.py" --fai "$FA.fai" --gff3 "$GFF" --gtf "$GTF" --cds cds.fa --pep pep.fa \
  --ref-cds "$T/ref/teff.cds" --ref-pep "$T/ref/teff.pep" --removed-gff3 "$RM" --failed-gff3 "$FL" > consistency.json || true
grep '"PASS"' consistency.json
echo done > COMPLETE
