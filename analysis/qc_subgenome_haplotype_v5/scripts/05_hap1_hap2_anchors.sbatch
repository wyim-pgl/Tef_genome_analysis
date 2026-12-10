#!/bin/bash
#SBATCH --job-name=qcsg_h1h2anch
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=logs/%x_%j.out
# hap1 v2 - hap2 v2.2 synteny anchors for Fig. S2 ribbons. Same jcvi env and options as the original
# jcvi_pairs.sh (jcvi.compara.catalog ortholog --no_strip_names --cscore=0.99), reusing its LAST output
# (jcvi_pair/HAP1.HAP2.last; primary-transcript CDS are identical between v1 and v2/v2.2, see
# analysis/hap_pav_final), but with the final-assembly jcvi BEDs (the same BEDs hap_pav_final used).
set -euo pipefail
source $HOME/scratch/data/Teff/qc_subgenome_haplotype_v5_20261123/scripts/common.sh
JP=$CONDA/jcvi/bin
export PATH=$JP:$WASP:$PATH
O=$W/anchors_h1h2; mkdir -p "$O"; cd "$O"
cp $T/jcvi_pair/HAP1.cds $T/jcvi_pair/HAP2.cds .
cp $T/assembly_v2/hap1/lift/jcvi_pair.HAP1.v2.bed HAP1.bed
cp $T/assembly_freeze_20261004/v2_2/hap2/jcvi_pair.HAP2.v2_2.bed HAP2.bed
cp $T/jcvi_pair/HAP1.HAP2.last .
touch HAP1.HAP2.last          # newer than the CDS so catalog does not rerun LAST
sha256sum HAP1.cds HAP2.cds HAP1.bed HAP2.bed HAP1.HAP2.last > inputs.sha256
python -m jcvi.compara.catalog ortholog HAP1 HAP2 --no_strip_names --cscore=0.99 --cpus=4
# anchor genes absent from the final BEDs would be dropped by jcvi; record counts
for f in HAP1.HAP2.anchors HAP1.HAP2.lifted.anchors; do
  [ -s $f ] && echo "$f pairs=$(grep -vc '^#' $f) blocks=$(grep -c '^#' $f)"
done | tee counts.txt
# blocks of >= 30 genes for karyotype ribbons (writes HAP1.HAP2.anchors.new and .anchors.simple)
python -m jcvi.compara.synteny screen HAP1.HAP2.anchors HAP1.HAP2.anchors.new --simple --minspan=30
ls -la
echo done > COMPLETE
