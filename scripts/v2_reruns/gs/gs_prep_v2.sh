#!/bin/bash
#SBATCH --job-name=v2_struct_prep
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=%x_%j.out
# Usage: sbatch gs_prep_v2.sh <workdir>
# v2 analogue of scripts/genome_structure/01_prep.sh. fasta_tools.py subset is unchanged; it expects
# HAP1_Teff1H<n><A|B> ids, so v2 chromosome headers get the HAP1_/HAP2_ prefix on a temporary copy.
# Dabbi (db) is not rerun: v1 struct/db, struct_pg/db and lai/db are symlinked read-only.
set -euo pipefail
W=$1
source "$W/scripts/common.sh"
PY=$P/benchmark/bin/python3
V1W=$T/genome_structure_20261003
mkdir -p "$W/inputs" "$W/struct" "$W/struct_pg" "$W/lai"; cd "$W/inputs"
sed 's/^>Teff1H/>HAP1_Teff1H/' "$H1V2" > tmp_h1_prefixed.fa
sed 's/^>Teff2H/>HAP2_Teff2H/' "$H2V2" > tmp_h2_prefixed.fa
grep '^>' tmp_h1_prefixed.fa | head -3; grep '^>' tmp_h2_prefixed.fa | head -3
$PY "$W/scripts/fasta_tools.py" subset --assembly h1 --fasta tmp_h1_prefixed.fa --out h1.fa --map h1.idmap.tsv
$PY "$W/scripts/fasta_tools.py" subset --assembly h2 --fasta tmp_h2_prefixed.fa --out h2.fa --map h2.idmap.tsv
rm -f tmp_h1_prefixed.fa tmp_h2_prefixed.fa
ln -sfn "$V1W/inputs/db.fa" db.fa; ln -sfn "$V1W/inputs/db.idmap.tsv" db.idmap.tsv
ln -sfn "$V1W/struct/db" "$W/struct/db"; ln -sfn "$V1W/struct_pg/db" "$W/struct_pg/db"; ln -sfn "$V1W/lai/db" "$W/lai/db"
sha256sum "$H1V2" "$H2V2" h1.fa h2.fa > sha256.txt
echo done
