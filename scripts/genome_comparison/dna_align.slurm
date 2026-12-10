#!/bin/bash
#SBATCH --job-name=teff_dna_asm5
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --partition=cpu-s2-core-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=slurm-%j.out
#SBATCH --error=slurm-%j.err
set -euo pipefail
cd "$HOME/scratch/data/Teff/genome_comparison_remaining_20260924/dna_alignment"
# Exclusive claim persists on failure; inspect scheduler/logs before any retry.
mkdir alignment_claim
trap 'code=$?; printf "%s\n" "$code" > alignment_claim/exit_code; exit "$code"' EXIT
test ! -e hap1_vs_dabbi.paf
test ! -e hap1_vs_dabbi.paf.tmp
PY=/data/gpfs/assoc/pgl/bin/conda/conda_envs/syri/bin/python
"$PY" dna_verify_inputs.py ../inputs prepared_inputs.json > input_verification.json
MM=/data/gpfs/assoc/pgl/bin/conda/conda_envs/ragtag/bin/minimap2
"$MM" --version > minimap2.version.txt
test "$(< minimap2.version.txt)" = '2.31-r1302'
sha256sum "$MM" "$0" dna_summarize.py dna_verify_inputs.py chromosome_lengths.tsv > software.sha256
printf '%s\n' 'minimap2 -t8 -cx asm5 --eqx --cs=short ../inputs/Dabbi.chr.fa ../inputs/PI494237_hap1.chr.fa' > command.txt
"$MM" -t8 -cx asm5 --eqx --cs=short ../inputs/Dabbi.chr.fa ../inputs/PI494237_hap1.chr.fa > hap1_vs_dabbi.paf.tmp 2> minimap2.log
test -s hap1_vs_dabbi.paf.tmp
mv hap1_vs_dabbi.paf.tmp hap1_vs_dabbi.paf
sha256sum hap1_vs_dabbi.paf > paf.sha256
"$PY" dna_summarize.py --paf hap1_vs_dabbi.paf --lengths chromosome_lengths.tsv --out stats > parser.log 2>&1
