#!/bin/bash
# Family-to-locus reconciliation driver (2026-10-04). See analysis/family_reconcile/README.md.
# Usage: bash scripts/family_reconcile/run_local.sh <stage_dir>
#  stage 1 fetch : OrthoFinder Orthogroups.tsv + gene_map, hap1 subgenome BEDs and canonical 1:1
#                  homoeolog pairs (jcvi_AB), curvula anchors, Dabbi BEDs/anchors/1:1 pairs,
#                  remote_search.sbatch outputs (te_overlap_*.tsv from job 6186872; hits_*.gff from job 6186881)
#  stage 2 local : hap1 gene coordinates incl. unplaced from the read-only GETA teff.gff3,
#                  Pfam rows from the 2022 InterProScan, then reconcile.py and reconcile_stats.py
set -euo pipefail
S=${1:?stage dir}
R=$(cd "$(dirname "$0")/../.." && pwd)
P=scratch/data/Teff
C=$R/analysis/outgroups/collected
L=$R/analysis/fractionation/loci
mkdir -p "$S/in" "$S/dabbi"
if [ ! -s "$S/hits_dabbi.gff" ]; then
  scp -q pronghorn:$P/gene_families_20261003/of_out/Results_teff10/Orthogroups/Orthogroups.tsv \
      pronghorn:$P/gene_families_20261003/gene_map.tsv "$S/in/"
  scp -q pronghorn:$P/jcvi_AB/{subgA.bed,subgB.bed,AB_homoeolog_pairs.tsv} "$S/in/"
  scp -q pronghorn:$P/mcscan_ecurv/{ecurv.bed,ecurv.subgA.lifted.anchors,ecurv.subgB.lifted.anchors} "$S/in/"
  scp -q pronghorn:$P/fractionation/dabbi_mcscan/{dabbiA.bed,dabbiB.bed,dabbi_AB.1to1.tsv,oth.dabbiA.lifted.anchors,oth.dabbiB.lifted.anchors} "$S/dabbi/"
  scp -q pronghorn:$P/family_reconcile_20261004/search/{te_overlap_own.tsv,te_overlap_dabbi.tsv,hits_own.gff,hits_dabbi.gff,outputs.sha256,miniprot_version.txt} "$S/"
fi
G="$R/box_data/Reference  Genome"
[ -s "$S/own_hap1_all_genes.bed" ] || awk -F'\t' '$3=="gene"{match($9,/ID=[^;]+/); id=substr($9,RSTART+3,RLENGTH-3); print $1"\t"$4-1"\t"$5"\t"id}' "$G/teff.gff3" \
    | awk '$1 ~ /^Teff1H/ || $1 ~ /^un1h/' > "$S/own_hap1_all_genes.bed"
[ -s "$S/own_pfam.tsv" ] || awk -F'\t' '$4=="Pfam"{print $1"\t"$5"\t"$6"\t"$12"\t"$13}' "$G/teff.pep.interpro.interpro_kegg" | sort -u > "$S/own_pfam.tsv"
# hap1 end_placement terminal components (all judged misplaced at their current position)
awk -F'\t' '$6=="term_comp" && $2=="h1"{sub("HAP1_Teff1H","",$3); print $3"\t"$4"\t"$5}' "$R/analysis/end_placement/regions.tsv" > "$S/h1_misplaced.tsv"
cat > "$S/config.json" <<JSON
{"per_og": "$R/analysis/gene_families/absence_check/AB_specific_per_OG_miniprot.tsv",
 "orthogroups": "$S/in/Orthogroups.tsv",
 "te": ["$S/te_overlap_own.tsv", "$S/te_overlap_dabbi.tsv"],
 "flags": "$R/analysis/gene_families/hap1_gene_flags.tsv.gz",
 "own": {"beds": ["$S/in/subgA.bed", "$S/in/subgB.bed"], "all_genes": ["$S/own_hap1_all_genes.bed"],
         "pairs": "$S/in/AB_homoeolog_pairs.tsv", "hits": "$S/hits_own.gff", "zones_file": "$S/h1_misplaced.tsv",
         "anchors": {"oth": ["$C/oth/oth.subgA.lifted.anchors", "$C/oth/oth.subgB.lifted.anchors"],
                     "sbi": ["$C/sbi/sbi.subgA.lifted.anchors", "$C/sbi/sbi.subgB.lifted.anchors"],
                     "osa": ["$C/osa/osa.subgA.lifted.anchors", "$C/osa/osa.subgB.lifted.anchors"],
                     "ecu": ["$S/in/ecurv.subgA.lifted.anchors", "$S/in/ecurv.subgB.lifted.anchors"]},
         "loci": {"oth": ["$L/loci_oth.tsv.gz", "$C/oth/oth.bed"], "sbi": ["$L/loci_sbi.tsv.gz", "$C/sbi/sbi.bed"],
                  "osa": ["$L/loci_osa.tsv.gz", "$C/osa/osa.bed"], "ecu": ["$L/loci_ecu.tsv.gz", "$S/in/ecurv.bed"]}},
 "dabbi": {"beds": ["$S/dabbi/dabbiA.bed", "$S/dabbi/dabbiB.bed"], "all_genes": null,
           "pairs": "$S/dabbi/dabbi_AB.1to1.tsv", "hits": "$S/hits_dabbi.gff", "zones_file": null,
           "anchors": {"oth": ["$S/dabbi/oth.dabbiA.lifted.anchors", "$S/dabbi/oth.dabbiB.lifted.anchors"]},
           "loci": {"oth": ["$L/loci_oth_dabbi.tsv.gz", "$C/oth/oth.bed"]}}}
JSON
O=$R/analysis/family_reconcile
python3 "$R/scripts/family_reconcile/reconcile.py" --config "$S/config.json" --outdir "$O"
python3 "$R/scripts/family_reconcile/reconcile_stats.py" --og "$O/og_classes.tsv" --copies "$O/copy_classes.tsv.gz" --loci-dir "$L" --outdir "$O"
