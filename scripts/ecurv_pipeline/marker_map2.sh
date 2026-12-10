set -euo pipefail
W=~/scratch/data/Teff/clock; cd $W
DM=/data/gpfs/assoc/pgl/bin/conda/conda_envs/busco5/bin/diamond
printf "P54887\tP5CS\nP54888\tP5CS\nO04226\tP5CS\nP10795\tRBCS\nQ0INY7\tRBCS\nP18566\tRBCS\n" > marker_panel.tsv
: > markers.fa
while IFS=$'\t' read a f; do curl -sS "https://rest.uniprot.org/uniprotkb/$a.fasta" | sed "1s/^>.*/>${f}__${a}/" >> markers.fa; done < marker_panel.tsv
$DM makedb --in markers.fa -d markers --quiet
# every teff hap1 protein / curvula CDS -> best marker hit; keep near-full-length, >=50% identity
$DM blastp -q hap1.pep -d markers -o teff_marker.tsv --quiet --more-sensitive -k 1 -e 1e-20 --outfmt 6 qseqid sseqid pident length slen bitscore
$DM blastx -q ../mcscan_ecurv/ecurv.cds -d markers -o ecurv_marker.tsv --quiet --more-sensitive -k 1 -e 1e-20 --outfmt 6 qseqid sseqid pident length slen bitscore
for f in teff_marker.tsv ecurv_marker.tsv; do
  awk -F'\t' '$3>=50 && $4>=0.6*$5 {split($2,a,"__"); print $1"\t"a[1]"\t"$3"\t"$4"/"$5}' $f > ${f%.tsv}.keep.tsv
  echo "== $f"; cut -f2 ${f%.tsv}.keep.tsv | sort | uniq -c; cat ${f%.tsv}.keep.tsv
done
