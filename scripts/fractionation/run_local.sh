#!/bin/bash
# Local driver for the A/B fractionation test (todo: biased fractionation).
# Usage: bash scripts/fractionation/run_local.sh <stage_dir>
#   stage 1 (fetch)   : copies teff/curvula/Dabbi synteny inputs from pronghorn into <stage_dir>/in
#   stage 2 (classify): classify_retention.py per outgroup -> <stage_dir>/loci_*.tsv
#   stage 3 (gaps)    : make_gap_intervals.py -> gap_intervals.tsv (+ control_intervals.tsv made
#                       from 300 random canonical pairs, seed 1; see README) -> pronghorn
#                       gap_miniprot.slurm (job 6186774, miniprot_gap_v2/)
#   stage 4 (summary) : summarize_fractionation.py -> analysis/fractionation/
set -euo pipefail
S=${1:?stage dir}
R=$(cd "$(dirname "$0")/../.." && pwd)
C=$R/analysis/outgroups/collected
P=scratch/data/Teff
mkdir -p "$S/in" "$S/dabbi" "$S/v2"
scp -q pronghorn:$P/jcvi_AB/{subgA.bed,subgB.bed,AB_homoeolog_pairs.tsv} "$S/in/"
scp -q pronghorn:$P/mcscan_ecurv/{ecurv.bed,ecurv.subgA.lifted.anchors,ecurv.subgB.lifted.anchors,E_A.1to1.tsv,E_B.1to1.tsv} "$S/in/"
scp -q pronghorn:$P/fractionation/miniprot_gap_v2/miniprot.gff "$S/v2/"
scp -q pronghorn:$P/fractionation/dabbi_mcscan/{dabbiA.bed,dabbiB.bed,dabbi_AB.1to1.tsv,oth.dabbiA.lifted.anchors,oth.dabbiB.lifted.anchors,zjn.dabbiA.lifted.anchors,zjn.dabbiB.lifted.anchors,oth.dabbiA.anchors,oth.dabbiB.anchors,zjn.dabbiA.anchors,zjn.dabbiB.anchors} "$S/dabbi/"

cls() { python3 "$R/scripts/fractionation/classify_retention.py" "$@"; }
for sp in oth zjn sbi osa; do
  cls --outgroup $sp --obed $C/$sp/$sp.bed --abed $S/in/subgA.bed --bbed $S/in/subgB.bed \
      --anchors-a $C/$sp/$sp.subgA.lifted.anchors --anchors-b $C/$sp/$sp.subgB.lifted.anchors \
      --pairs $S/in/AB_homoeolog_pairs.tsv --out $S/loci_$sp.tsv
done
cls --outgroup ecu --obed $S/in/ecurv.bed --abed $S/in/subgA.bed --bbed $S/in/subgB.bed \
    --anchors-a $S/in/ecurv.subgA.lifted.anchors --anchors-b $S/in/ecurv.subgB.lifted.anchors \
    --pairs $S/in/AB_homoeolog_pairs.tsv --out $S/loci_ecu.tsv
python3 "$R/scripts/fractionation/make_gap_intervals.py" --abed $S/in/subgA.bed --bbed $S/in/subgB.bed \
    --out $S/gap_intervals.tsv $S/loci_{oth,zjn,sbi,osa,ecu}.tsv

O=$R/analysis/fractionation
python3 "$R/scripts/fractionation/summarize_fractionation.py" --loci $S/loci_{oth,zjn,sbi,osa,ecu}.tsv \
    --intervals $S/intervals.tsv --miniprot $S/v2/miniprot.gff --abed $S/in/subgA.bed --bbed $S/in/subgB.bed \
    --one2one oth=$C/oth/oth_A.1to1.tsv,$C/oth/oth_B.1to1.tsv zjn=$C/zjn/zjn_A.1to1.tsv,$C/zjn/zjn_B.1to1.tsv \
              sbi=$C/sbi/sbi_A.1to1.tsv,$C/sbi/sbi_B.1to1.tsv osa=$C/osa/osa_A.1to1.tsv,$C/osa/osa_B.1to1.tsv \
              ecu=$S/in/E_A.1to1.tsv,$S/in/E_B.1to1.tsv --outdir $O/hap1

# Dabbi: strict 1:1 from non-lifted anchors (same rule as outgroup_mcscan.sh), no genomic check
D=$S/dabbi
for sp in oth zjn; do
  for SG in A B; do
    grep -v '^#' $D/$sp.dabbi$SG.anchors | awk -F'\t' 'NF>=2{print $1"\t"$2}' | sort -u > $D/${sp}_$SG.all.tsv
    awk -F'\t' 'NR==FNR{a[$1]++;b[$2]++;next} a[$1]==1&&b[$2]==1' $D/${sp}_$SG.all.tsv $D/${sp}_$SG.all.tsv > $D/${sp}_$SG.1to1.tsv
  done
  cls --outgroup ${sp}_dabbi --obed $C/$sp/$sp.bed --abed $D/dabbiA.bed --bbed $D/dabbiB.bed \
      --anchors-a $D/$sp.dabbiA.lifted.anchors --anchors-b $D/$sp.dabbiB.lifted.anchors \
      --pairs $D/dabbi_AB.1to1.tsv --out $D/loci_${sp}_dabbi.tsv
done
python3 "$R/scripts/fractionation/summarize_fractionation.py" --loci $D/loci_{oth,zjn}_dabbi.tsv \
    --abed $D/dabbiA.bed --bbed $D/dabbiB.bed \
    --one2one oth_dabbi=$D/oth_A.1to1.tsv,$D/oth_B.1to1.tsv zjn_dabbi=$D/zjn_A.1to1.tsv,$D/zjn_B.1to1.tsv \
    --outdir $O/dabbi
