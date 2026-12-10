#!/bin/bash
# Pull compact validation summaries from the pronghorn run into analysis/ncbi_annotation_draft/<hap>/.
# Usage (repo root): scripts/ncbi_annotation_draft/collect_reports.sh
set -euo pipefail
W=scratch/data/Teff/ncbi_annotation_draft_20261004
for h in hap1 hap2; do
  mkdir -p analysis/ncbi_annotation_draft/$h
  ssh -o BatchMode=yes pronghorn "cd $W/$h && \
    grep -oE '^(Warning|Error|Fatal|Reject|Info): valid \[[A-Za-z_.]+\]' out.val | sed 's/: valid \[/\t/; s/\]$//' \
      | sort | uniq -c | awk -v OFS='\t' '{print \$2,\$3,\$1}' | sort -k3,3nr > val_code_counts.tsv; \
    awk '/^Detailed Report/{exit} {print}' out.dr > dr_summary.txt; \
    sha256sum in.gff out.sqn out.val out.dr out.gbf > outputs.sha256; \
    [ -f out.fixedproducts ] && grep -c '^Changed' out.fixedproducts > fixedproducts_count.txt || echo 0 > fixedproducts_count.txt" \
    2>/dev/null
  for f in val_code_counts.tsv dr_summary.txt outputs.sha256 fixedproducts_count.txt out.stats table2asn.log; do
    scp -q pronghorn:$W/$h/$f analysis/ncbi_annotation_draft/$h/ 2>/dev/null || echo "missing $h/$f"
  done
done
