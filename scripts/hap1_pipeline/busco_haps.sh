#!/bin/bash
#SBATCH --job-name=teff_busco
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=12:00:00
#SBATCH --output=%x_%j.out
set -uo pipefail
REF=$HOME/scratch/data/Teff/ref
W=$HOME/scratch/data/Teff/busco_haps
WP=/data/gpfs/assoc/pgl/bin/conda/conda_envs/wasp/bin
BP=/data/gpfs/assoc/pgl/bin/conda/conda_envs/busco5/bin
export PATH=$BP:$WP:$PATH
mkdir -p "$W"; cd "$W"
rm -rf hap1_busco hap2_busco busco_downloads/lineages/*.tmp 2>/dev/null

for H in 1 2; do
  [ -s hap$H.pep ] || $WP/seqkit grep -nrp "^Teff$H" "$REF/teff.pep" \
      | $WP/seqkit grep -nrp '\.t1$' > hap$H.pep
  echo "hap$H proteins: $(grep -c '>' hap$H.pep)"
done

busco --version
for H in 1 2; do
  echo "### BUSCO hap$H"
  busco -f -i hap$H.pep -m proteins -l poales_odb10 -c 16 -o hap${H}_busco \
      > busco.hap$H.log 2>&1
  echo "exit=$?"
  tail -3 busco.hap$H.log
done
echo "=== SUMMARY ==="
for H in 1 2; do
  echo "-- hap$H"
  cat hap${H}_busco/short_summary.specific.*.txt 2>/dev/null | grep -E "^\s+(C:|[0-9]+)" | head -8
done
echo DONE
