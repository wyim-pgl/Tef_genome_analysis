#!/bin/bash
# Collect small v2 rerun products from pronghorn into analysis/*_v2 (never FASTA, BAM, LAST db, Ks work dirs).
# Usage (repo root): bash scripts/v2_reruns/collect_v2.sh <part> [dir]   part = structure <copy_dir>|busco|busco_hap2|hic|dabbi|synteny|rna|de
set -euo pipefail
P=pronghorn:scratch/data/Teff/v2_reruns_20261004
RS="rsync -rL --inplace --no-times --no-perms --no-owner --no-group"
A=analysis
case ${1:?part} in
structure) GS=${2:?local copy dir outside the repo (TRF output is ~300 MB)}; mkdir -p "$GS"
  $RS --exclude 'chr/' --exclude '*.fa' --exclude '*.fa.*' --exclude '*.suf' --exclude '*.lcp' --exclude '*.llv' --exclude '*.esq' \
      --exclude '*.des' --exclude '*.ssp' --exclude '*.sds' --exclude '*.prj' --exclude '*.scn' --exclude '*.out' --exclude '*.list' \
      --exclude '*.gff*' --exclude '*.mask*' --exclude '*retriever*' --exclude '*.tsd' --exclude 'scripts/' \
      --include '*/' --include '*.tsv' --include '*.ngs' --include '*.LAI' --include '*.txt' --exclude '*' \
      $P/genome_structure_v2/ "$GS"/ ;;
busco) mkdir -p $A/genome_busco_v2
  $RS --exclude 'run_poales_odb10/busco_sequences' --exclude 'run_poales_odb10/hmmer_output' --exclude 'run_poales_odb10/metaeuk_output' \
      --exclude 'inputs/' --exclude 'hap2_v2_2/' $P/genome_busco_v2/ $A/genome_busco_v2/collected/ ;;
busco_hap2) mkdir -p $A/genome_busco_v2/hap2_v2_2   # job 6187118, busco_hap2_v2_2.sbatch (final hap2 v2.2 full FASTA)
  $RS --exclude 'run_poales_odb10/busco_sequences' --exclude 'run_poales_odb10/hmmer_output' --exclude 'run_poales_odb10/metaeuk_output' \
      --exclude 'inputs/' $P/genome_busco_v2/hap2_v2_2/ $A/genome_busco_v2/hap2_v2_2/
  $RS $P/logs/v2_2_hap2_genome_busco_6187118.out $A/genome_busco_v2/hap2_v2_2/ ;;
hic) mkdir -p $A/hic_qc_v2
  $RS --exclude '*.bam' --exclude 'reference/' --exclude 'sort_tmp*' $P/hic_qc_v2/ $A/hic_qc_v2/pilot/
  $RS $P/hic_full_lift_v2/ $A/hic_qc_v2/full_lift/
  $RS $P/hic_full_lift_v2.inputs.sha256 $A/hic_qc_v2/full_lift/ ;;
dabbi) mkdir -p $A/genome_comparison_v2
  $RS --exclude '*.paf' --exclude '*.fa' --exclude '*.fai' --exclude '*.vcf' $P/dabbi_v2/ $A/genome_comparison_v2/dabbi_v2/ ;;
synteny) mkdir -p $A/synteny_v2
  $RS --include '*/' --include '*.ks' --include '*.ks.report' --include '*.1to1.tsv' --include '*.all.tsv' --include '*.triplets.tsv' \
      --include '*_triplet_chromosome_pairing.txt' --include '*.bed' --include '*.anchors' --include 'run_summary.txt' --include '*.sha256' \
      --include 'MCSCAN_COMPLETE' --exclude '*' $P/mcscan_outgroups_v2/ $A/synteny_v2/outgroups_collected/
  $RS --include 'AB_homoeolog_pairs*.tsv' --include 'inputs.sha256' --include 'subg?.bed' --exclude '*' $P/jcvi_AB_v2/ $A/synteny_v2/jcvi_AB_v2/
  $RS --include '*.tsv' --include '*.anchors' --exclude '*' $P/mcscan_ecurv_v2/ $A/synteny_v2/mcscan_ecurv_v2/
  $RS --include '*/' --include '*.depth.txt' --include '*.bed' --include '*.log' --include '*sha256.tsv' --include 'status.txt' --exclude 'work/' --exclude '*' \
      $P/synteny_depth_v2/ $A/synteny_v2/depth_raw_uncompressed/
  # gzip into the v1 raw layout + copy the five non-tef v1 self runs, then summarize_depth.py (see analysis/v2_reruns/README.md)
  for d in $A/synteny_v2/depth_raw_uncompressed/tef_*; do l=$(basename $d); mkdir -p $A/synteny_depth_v2/raw/$l
    cp $d/*.log $d/*.tsv $d/status.txt $A/synteny_depth_v2/raw/$l/
    for f in $d/*.bed $d/*.depth.txt; do gzip -c $f > $A/synteny_depth_v2/raw/$l/$(basename $f).gz; done; done
  for l in dabbi_self ecurv_self osa_self oth_self sbi_self; do cp -r $A/synteny_depth/raw/$l $A/synteny_depth_v2/raw/; done
  rm -rf $A/synteny_v2/depth_raw_uncompressed ;;
rna) mkdir -p $A/rna_v2; $RS $P/rna_gtf_v2/ $A/rna_v2/gtf_compare/ ;;
de) mkdir -p $A/rna_v2/de_simple_v2; $RS --include 'DE_simple_*.csv' --exclude '*' $P/de_simple_v2/ $A/rna_v2/de_simple_v2/ ;;
*) echo "unknown part"; exit 2 ;;
esac
