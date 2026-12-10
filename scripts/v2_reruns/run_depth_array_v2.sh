#!/bin/bash
# v2 rerun copy of scripts/synteny_depth/run_depth_array.sh: tef BED/CDS from jcvi_AB_v2, OUT path,
# array 0-5 (only the six tasks that involve tef; tasks 6-10 have no tef side and are unchanged).
#SBATCH --job-name=v2_synteny_depth
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --array=0-5
#SBATCH --output=logs/depth_%a_%A.out
# Cross-genome and self syntenic depth, modelled on opuntia_analysis
# output/reanalysis/final_annotation_20260926/self_depth_all/run_depth_array.sh (Methods S1.8 there).
# Whole tef hap1 (subgenome A + B in ONE genome file) is run against each outgroup, so the outgroup gene
# can be met by both homoeologous blocks; the A1 per-subgenome anchors (analysis/outgroups) cannot show
# that because each run saw only one subgenome.
# Settings = scripts/outgroups/outgroup_mcscan.sh: jcvi 1.5.8 catalog ortholog --no_strip_names
# (jcvi defaults: cscore 0.7, min cluster size 4, liftover on). Depth on <A>.<B>.lifted.anchors (no synteny
# screen), as in opuntia; a --minspan=5 screened set is written separately for sensitivity.
# Usage: sbatch run_depth_array.sh   (no positional args; task list below)
set -uo pipefail
JCVI_ENV=/data/gpfs/assoc/pgl/bin/conda/conda_envs/jcvi
export PATH=${JCVI_ENV}/bin:${PATH}
unset PYTHONPATH PYTHONHOME 2>/dev/null || true
PY=${JCVI_ENV}/bin/python
T0=$HOME/scratch/data/Teff
OUT=$T0/v2_reruns_20261004/synteny_depth_v2   # v2
TASKS=(tef:oth tef:zjn tef:sbi tef:osa tef:ecurv tef:tef dabbi:dabbi sbi:sbi osa:osa oth:oth ecurv:ecurv)
T=${TASKS[$SLURM_ARRAY_TASK_ID]}; A=${T%%:*}; B=${T##*:}
if [ "$A" = "$B" ]; then LABEL=${A}_self; else LABEL=${A}_${B}; fi
D=$OUT/$LABEL; W=$D/work
rm -rf "$D"; mkdir -p "$W"; cd "$W" || exit 1
die() { echo "FAIL: $*" | tee -a $D/status.txt; exit 1; }

stage() { # species -> <sp>.bed, <sp>.cds in cwd
  local s=$1
  case $s in
    tef)   cat $T0/v2_reruns_20261004/jcvi_AB_v2/subgA.bed $T0/v2_reruns_20261004/jcvi_AB_v2/subgB.bed | sort -k1,1 -k2,2n > tef.bed
           cat $T0/v2_reruns_20261004/jcvi_AB_v2/subgA.cds $T0/v2_reruns_20261004/jcvi_AB_v2/subgB.cds > tef.cds ;;
    dabbi) cat $T0/fractionation/dabbi_mcscan/dabbiA.bed $T0/fractionation/dabbi_mcscan/dabbiB.bed | sort -k1,1 -k2,2n > dabbi.bed
           cat $T0/fractionation/dabbi_mcscan/dabbiA.cds $T0/fractionation/dabbi_mcscan/dabbiB.cds > dabbi.cds ;;
    ecurv) cp $T0/mcscan_ecurv/ecurv.bed ecurv.bed; cp $T0/mcscan_ecurv/ecurv.cds ecurv.cds ;;
    oth|zjn|sbi|osa) cp $T0/mcscan_outgroups/$s/$s.bed $s.bed; cp $T0/mcscan_outgroups/$s/$s.cds $s.cds ;;
    *) die "unknown species $s" ;;
  esac
  [ -s $s.bed ] && [ -s $s.cds ] || die "staging $s"
  local nb nc; nb=$(wc -l < $s.bed); nc=$(grep -c '^>' $s.cds)
  [ "$(cut -f4 $s.bed | sort | uniq -d | wc -l)" -eq 0 ] || die "duplicate gene ids in $s.bed"
  echo -e "input\t$s.bed\t$(sha256sum < $s.bed | cut -d' ' -f1)\t$nb" >> $D/input_sha256.tsv
  echo -e "input\t$s.cds\t$(sha256sum < $s.cds | cut -d' ' -f1)\t$nc" >> $D/input_sha256.tsv
}
for S in $(echo $A $B | tr ' ' '\n' | sort -u); do stage $S; done

$PY -m jcvi.compara.catalog ortholog $A $B --no_strip_names --cpus=16 > $D/catalog.log 2>&1 || die "catalog ortholog"
P=$A.$B
[ -s $P.lifted.anchors ] || die "no lifted anchors"
$PY -m jcvi.compara.synteny screen --minspan=5 --simple $P.anchors $P.screened.anchors > $D/screen.log 2>&1 || true
cp $P.anchors $P.lifted.anchors $A.bed $D/; [ "$A" != "$B" ] && cp $B.bed $D/
[ -f $P.screened.anchors ] && cp $P.screened.anchors $D/
for SET in lifted screened; do
  [ -f $P.$SET.anchors ] || continue
  $PY -m jcvi.compara.synteny depth --histogram --depthfile $D/$LABEL.$SET.depth.txt $P.$SET.anchors > $D/depth_$SET.log 2>&1 \
    || echo "depth $SET failed" >> $D/status.txt
  mv -f $P.$SET.depth.pdf $D/ 2>/dev/null; mv -f *.depth.pdf $D/ 2>/dev/null
done
for f in $P.anchors $P.lifted.anchors $P.screened.anchors; do [ -f $f ] && \
  echo -e "anchors\t$f\t$(sha256sum < $f | cut -d' ' -f1)\t$(grep -c '^[^#]' $f)\t$(grep -c '^###' $f)"; done > $D/anchors_sha256.tsv
rm -f $W/*.suf $W/*.tis $W/*.bck $W/*.sds $W/*.ssp $W/*.des $W/*.prj
echo "COMPLETE $LABEL $(date -Is)" >> $D/status.txt
