#!/bin/bash
#SBATCH --job-name=tsedey_pbusco
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --partition=cpu-s2-core-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --output=%x_%j.out
# Protein-mode BUSCO on one MAKER protein per gene of the Cannarozzi 2014 annotation (CoGe gid 22790),
# with the exact Dabbi command (dabbi_busco.slurm): BUSCO 5.8.3 --offline -m proteins, cached poales_odb10.
# Usage: sbatch tsedey_busco_protein.slurm <workdir>
set -euo pipefail
W=$1
T=$HOME/scratch/data/Teff
P=/data/gpfs/assoc/pgl/bin/conda/conda_envs
PY=$P/syri/bin/python
S=$W/repo/scripts/genome_comparison
LINEAGE=$T/busco_haps/busco_downloads/lineages/poales_odb10
O=$W/busco_protein; mkdir -p "$O"; cd "$O"
test ! -e tsedey_busco
"$PY" "$S/tsedey_maker_proteins.py" merge "$W/inputs/coge" "$O"


"$PY" "$S/tsedey_maker_proteins.py" pick coge22790.maker.gff3 coge22790.genome.clean.fa "$O"
export PATH=$P/busco5/bin:$PATH
busco --version > busco.version
grep -q '5.8.3' busco.version
sha256sum tsedey_maker.one_per_gene.pep coge22790.maker.gff3 coge22790.genome.clean.fa "$LINEAGE/dataset.cfg" > busco_input_sha256.txt
busco --offline -i tsedey_maker.one_per_gene.pep -m proteins -l "$LINEAGE" -o tsedey_busco \
  --cpu "$SLURM_CPUS_PER_TASK" > tsedey_busco.log 2>&1
find tsedey_busco -maxdepth 1 -name 'short_summary*.txt' -print
echo done
