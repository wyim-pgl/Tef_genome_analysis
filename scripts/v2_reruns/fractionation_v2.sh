#!/bin/bash
# v2 local driver for the A/B fractionation test (v1: scripts/fractionation/run_local.sh, unchanged method).
# Usage: bash scripts/v2_reruns/fractionation_v2.sh <stage_dir> fetch|classify|summary
#   fetch    : copy v2 synteny inputs (jcvi_AB_v2, mcscan_ecurv_v2, mcscan_outgroups_v2) from pronghorn
#   classify : classify_retention.py per outgroup; make_gap_intervals.py; positive controls = the same
#              300 v1 control (query, partner) pairs at v2 partner BED coords +-20 kb (v1 rule, verified
#              300/300 on v1); upload intervals.tsv for gap_miniprot_v2.slurm
#   summary  : summarize_fractionation.py -> analysis/fractionation_v2/hap1 (Dabbi part not rerun: no hap1 input)
set -euo pipefail
S=${1:?stage dir}; STEP=${2:?step}
R=$(cd "$(dirname "$0")/../.." && pwd)
P=scratch/data/Teff/v2_reruns_20261004
F=$R/scripts/fractionation
case $STEP in
fetch)
  mkdir -p "$S/in" "$S/og" "$S/v2mp"
  scp -q pronghorn:$P/jcvi_AB_v2/{subgA.bed,subgB.bed,AB_homoeolog_pairs.tsv} "$S/in/"
  scp -q pronghorn:$P/mcscan_ecurv_v2/{ecurv.bed,ecurv.subgA.lifted.anchors,ecurv.subgB.lifted.anchors,E_A.1to1.tsv,E_B.1to1.tsv} "$S/in/"
  for sp in oth zjn sbi osa; do mkdir -p "$S/og/$sp"
    scp -q pronghorn:$P/mcscan_outgroups_v2/$sp/{$sp.bed,$sp.subgA.lifted.anchors,$sp.subgB.lifted.anchors,${sp}_A.1to1.tsv,${sp}_B.1to1.tsv} "$S/og/$sp/"
  done
  ( cd "$S" && sha256sum in/* og/*/* > input_sha256.txt ) ;;
classify)
  cls() { python3 "$F/classify_retention.py" "$@"; }
  for sp in oth zjn sbi osa; do C=$S/og/$sp
    cls --outgroup $sp --obed $C/$sp.bed --abed $S/in/subgA.bed --bbed $S/in/subgB.bed \
        --anchors-a $C/$sp.subgA.lifted.anchors --anchors-b $C/$sp.subgB.lifted.anchors \
        --pairs $S/in/AB_homoeolog_pairs.tsv --out $S/loci_$sp.tsv
  done
  cls --outgroup ecu --obed $S/in/ecurv.bed --abed $S/in/subgA.bed --bbed $S/in/subgB.bed \
      --anchors-a $S/in/ecurv.subgA.lifted.anchors --anchors-b $S/in/ecurv.subgB.lifted.anchors \
      --pairs $S/in/AB_homoeolog_pairs.tsv --out $S/loci_ecu.tsv
  python3 "$F/make_gap_intervals.py" --abed $S/in/subgA.bed --bbed $S/in/subgB.bed --out $S/gap_intervals.tsv $S/loci_{oth,zjn,sbi,osa,ecu}.tsv
  python3 - "$S" "$R/analysis/fractionation/miniprot_intervals.tsv" <<'PY'
import csv, sys
S, v1 = sys.argv[1], sys.argv[2]
bed = {}
for f in ('subgA.bed', 'subgB.bed'):
    for l in open(f'{S}/in/{f}'):
        c = l.split('\t'); bed[c[3]] = (c[0], int(c[1]), int(c[2]))
out = open(f'{S}/intervals.tsv', 'w')
out.write(open(f'{S}/gap_intervals.tsv').read())
n = drop = 0
for r in csv.DictReader(open(v1), delimiter='\t'):
    if not r['interval_id'].startswith('ctl'):
        continue
    p = r['outgroups'].split(':')[1]
    if p not in bed or r['query_gene'] not in bed:
        drop += 1; continue
    c, s, e = bed[p]
    out.write(f"{r['interval_id']}\t{r['query_gene']}\tHAP1_{c}\t{max(0, s - 20000)}\t{e + 20000}\t{r['outgroups']}\n"); n += 1
print(f'controls written {n} dropped {drop}', file=sys.stderr)
PY
  ssh pronghorn "mkdir -p $P/fractionation_v2/miniprot_gap" 2>/dev/null
  scp -q $S/intervals.tsv pronghorn:$P/fractionation_v2/miniprot_gap/intervals.tsv ;;
summary)
  scp -q pronghorn:$P/fractionation_v2/miniprot_gap/miniprot.gff "$S/v2mp/"
  O=$R/analysis/fractionation_v2
  mkdir -p $O
  C=$S/og
  python3 "$F/summarize_fractionation.py" --loci $S/loci_{oth,zjn,sbi,osa,ecu}.tsv \
      --intervals $S/intervals.tsv --miniprot $S/v2mp/miniprot.gff --abed $S/in/subgA.bed --bbed $S/in/subgB.bed \
      --one2one oth=$C/oth/oth_A.1to1.tsv,$C/oth/oth_B.1to1.tsv zjn=$C/zjn/zjn_A.1to1.tsv,$C/zjn/zjn_B.1to1.tsv \
                sbi=$C/sbi/sbi_A.1to1.tsv,$C/sbi/sbi_B.1to1.tsv osa=$C/osa/osa_A.1to1.tsv,$C/osa/osa_B.1to1.tsv \
                ecu=$S/in/E_A.1to1.tsv,$S/in/E_B.1to1.tsv --outdir $O/hap1
  cp $S/input_sha256.txt $O/ ;;
*) echo "unknown step $STEP"; exit 2 ;;
esac
