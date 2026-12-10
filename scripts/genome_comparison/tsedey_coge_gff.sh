#!/bin/bash
# Fetch the Cannarozzi 2014 MAKER annotation (CoGe gid 22790, dataset "makergenes.round3.gff")
# scaffold by scaffold. CoGe's whole-genome GFF export returns only a header (tried 2026-10-23,
# 3 parameter sets), while per-scaffold export works. Only scaffolds with gene_count > 0 in the
# CoGe genome record are fetched (4 concurrent requests). Run on the pronghorn login node.
# Usage: bash tsedey_coge_gff.sh <workdir>
set -euo pipefail
W=$1
C=$W/inputs/coge
PY=/data/gpfs/assoc/pgl/bin/conda/conda_envs/syri/bin/python
mkdir -p "$C/gff_parts"
"$PY" - "$C/genome_22790.json" > "$C/gene_scaffolds.tsv" <<'PYX'
import json, sys
d = json.load(open(sys.argv[1]))
for c in d['chromosomes']:
    if c.get('gene_count', 0) > 0:
        print(c['name'], c['gene_count'], c['length'], sep='\t')
PYX
fetch() {
  s=$1; out=$2/gff_parts/$s.gff
  [ -s "$out" ] && grep -q $'\tgene\t' "$out" && return 0
  for try in 1 2 3; do
    r=$(curl -s -m 300 "https://genomevolution.org/coge/GenomeInfo.pl?fname=get_gff&gid=22790&id_type=name&cds=1&annos=0&nu=0&upa=0&add_chr=0&chr=$s") || true
    f=$(printf '%s' "$r" | sed -nE 's/.*"files":\["([^"]+)".*/\1/p')
    if [ -n "$f" ] && curl -sf -m 300 -o "$out.tmp" "https://genomevolution.org$f" && grep -q $'\tgene\t' "$out.tmp"; then
      mv "$out.tmp" "$out"; return 0
    fi
    sleep 10
  done
  echo "FAILED $s" >&2
}
export -f fetch
cut -f1 "$C/gene_scaffolds.tsv" | xargs -P4 -I{} bash -c 'fetch "$1" "$2"' _ {} "$C" 2> "$C/fetch_errors.log"
n_want=$(wc -l < "$C/gene_scaffolds.tsv")
n_got=$(find "$C/gff_parts" -name '*.gff' -size +0 | wc -l)
echo "scaffolds wanted $n_want, fetched $n_got"
