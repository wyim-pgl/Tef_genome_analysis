#!/bin/bash
# Login-node chain: wait for the three CoGe GFF fetchers to exit, run one more pass of
# tsedey_coge_gff.sh (fetches any scaffold still missing), then submit tsedey_busco_protein.slurm
# only if every gene scaffold is present. Usage: nohup bash tsedey_after_fetch.sh <workdir> &
set -euo pipefail
W=$1; cd "$W"
while pgrep -u "$USER" -f 'tsedey_coge_gff(_reverse|_shuffled)?\.sh' > /dev/null; do sleep 60; done
bash repo/scripts/genome_comparison/tsedey_coge_gff.sh "$W" > coge_gff_fetch_final.log 2>&1
want=$(wc -l < inputs/coge/gene_scaffolds.tsv)
got=$(cut -f1 inputs/coge/gene_scaffolds.tsv | while read -r s; do [ -s "inputs/coge/gff_parts/$s.gff" ] && echo; done | wc -l)
echo "want $want got $got" > protein_submit.log
[ "$want" -eq "$got" ] || { echo "INCOMPLETE; not submitted" >> protein_submit.log; exit 1; }
sbatch repo/scripts/genome_comparison/tsedey_busco_protein.slurm "$W" >> protein_submit.log 2>&1
