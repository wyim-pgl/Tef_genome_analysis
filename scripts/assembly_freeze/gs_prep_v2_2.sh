#!/bin/bash
#SBATCH --job-name=af_gs_prep
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=%x_%j.out
# Usage: sbatch gs_prep_v2_2.sh <scripts_dir> <gs_workdir>
# Structure metrics for the final assembly: only hap2 changed (v2 -> v2.2), so h2 is rebuilt here and the
# v2 h1 / db inputs and outputs are symlinked read-only from v2_reruns_20261004/genome_structure_v2.
set -euo pipefail
source "$1/common.sh"
GW=$2; V2GS=$T/v2_reruns_20261004/genome_structure_v2
mkdir -p "$GW/inputs" "$GW/struct" "$GW/struct_pg" "$GW/lai"; cd "$GW/inputs"
H2=$W/v2_2/hap2/PI494237_hap2.v2_2.fa
sed 's/^>Teff2H/>HAP2_Teff2H/' "$H2" > tmp_h2_prefixed.fa
grep '^>' tmp_h2_prefixed.fa | head -3
$P/benchmark/bin/python3 "$GW/scripts/fasta_tools.py" subset --assembly h2 --fasta tmp_h2_prefixed.fa --out h2.fa --map h2.idmap.tsv
rm -f tmp_h2_prefixed.fa
for f in h1.fa h1.idmap.tsv db.fa db.idmap.tsv; do ln -sfn "$(readlink -f $V2GS/inputs/$f)" $f; done
for d in struct struct_pg lai; do for a in h1 db; do ln -sfn "$(readlink -f $V2GS/$d/$a)" "$GW/$d/$a"; done; done
sha256sum "$H2" h2.fa > sha256.txt
echo done
