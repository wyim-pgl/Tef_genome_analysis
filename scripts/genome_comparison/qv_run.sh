#!/usr/bin/env bash
#SBATCH --job-name=teff_qv_hifi
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --partition=cpu-s2-core-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=24:00:00
set -euo pipefail
ROOT=$HOME/scratch/data/Teff/qv_hifi_k21_20260924
source "$ROOT/scripts/qv_environment.sh"
test -s "$ROOT/smoke/PASS"
test -s "$ROOT/reads/PASS"
mkdir "$ROOT/evaluation"
cd "$ROOT/evaluation"
sha256sum "$HOME/scratch/data/Teff/ref/HAP1.fa" "$HOME/scratch/data/Teff/ref/HAP2.fa" > "$ROOT/logs/assembly.sha256"
printf 'k=21\nreads=genomic HiFi CCS used for assembly; not independent resequencing\nmode=non-trio, no hapmers; no phasing accuracy claim\n' > "$ROOT/logs/parameters.txt"
meryl count k=21 threads=8 memory=56 output hifi.k21.meryl "$ROOT/reads/m64047_210613_103336.ccs.fastq.gz" > "$ROOT/logs/count.log" 2>&1
meryl histogram hifi.k21.meryl > hifi.k21.hist
bash "$MERQURY/merqury.sh" hifi.k21.meryl "$HOME/scratch/data/Teff/ref/HAP1.fa" "$HOME/scratch/data/Teff/ref/HAP2.fa" own_hifi > "$ROOT/logs/merqury.log" 2>&1
python3 "$ROOT/scripts/qv_validate.py" own_hifi > "$ROOT/logs/validation.txt"
printf 'numerical outputs validated; biological interpretation still requires spectra review\n' > "$ROOT/evaluation/PASS"
