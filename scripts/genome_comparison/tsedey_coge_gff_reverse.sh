#!/bin/bash
# Second fetcher for tsedey_coge_gff.sh: same per-scaffold request, smallest scaffolds first
# (separate tmp suffix). Usage: bash tsedey_coge_gff_reverse.sh <workdir>
set -euo pipefail
C=$1/inputs/coge
fetch() {
  s=$1; out=$2/gff_parts/$s.gff
  [ -s "$out" ] && return 0
  for try in 1 2 3; do
    r=$(curl -s -m 300 "https://genomevolution.org/coge/GenomeInfo.pl?fname=get_gff&gid=22790&id_type=name&cds=1&annos=0&nu=0&upa=0&add_chr=0&chr=$s") || true
    f=$(printf "%s" "$r" | sed -nE "s/.*\"files\":\\[\"([^\"]+)\".*/\\1/p")
    if [ -n "$f" ] && curl -sf -m 300 -o "$out.rtmp" "https://genomevolution.org$f" && grep -q $'\tgene\t' "$out.rtmp"; then
      [ -s "$out" ] || mv "$out.rtmp" "$out"; rm -f "$out.rtmp"; return 0
    fi
    sleep 10
  done
  echo "FAILED $s" >&2
}
export -f fetch
tac "$C/gene_scaffolds.tsv" | cut -f1 | xargs -P4 -I{} bash -c 'fetch "$1" "$2"' _ {} "$C" 2>> "$C/fetch_errors_reverse.log"
