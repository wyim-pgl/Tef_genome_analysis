#!/bin/bash
#SBATCH --job-name=v2_gtf_compare
#SBATCH --partition=cpu-s2-core-0
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --output=%x_%j.out
# Usage: sbatch rna_gtf_v2.sbatch <scripts_dir>
# featureCounts used ref/HAP1.gtf (quant_array.sh: -a $REF/HAP1.gtf, exon/gene_id defaults).
set -euo pipefail
source "$1/common.sh"
O=$R/rna_gtf_v2; mkdir -p "$O"; cd "$O"
sha256sum "$T/ref/HAP1.gtf" "$LIFT1/HAP1.v2.gtf" > inputs.sha256
$P/wasp/bin/python "$1/gtf_compare_v2.py" --v1 "$T/ref/HAP1.gtf" --v2 "$LIFT1/HAP1.v2.gtf" --out-prefix hap1_v1_v2
echo done > COMPLETE
