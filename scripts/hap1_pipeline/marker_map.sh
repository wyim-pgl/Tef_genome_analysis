set -euo pipefail
W=~/scratch/data/Teff/clock; cd $W
DM=/data/gpfs/assoc/pgl/bin/conda/conda_envs/busco5/bin/diamond
: > marker_panel.tsv
q() { curl -sS "https://rest.uniprot.org/uniprotkb/search?query=$1&format=tsv&fields=accession,gene_names,protein_name,length&size=3" | tail -n +2; }
for spec in "P5CS1:3702" "P5CS2:3702" "RBCS1A:3702" "RBCS-1A:3702" "P5CS:39947" "RBCS:39947" "RBCS1:39947"; do
  g=${spec%%:*}; o=${spec##*:}
  echo "## $g ($o)"; q "gene_exact:$g+AND+organism_id:$o+AND+reviewed:true" | head -2
done
