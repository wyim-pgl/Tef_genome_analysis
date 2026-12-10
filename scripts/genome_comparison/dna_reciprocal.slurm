#!/bin/bash
#SBATCH --job-name=teff_syri_reverse
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --partition=cpu-s2-core-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --output=reverse_%j.out
#SBATCH --error=reverse_%j.err
set -euo pipefail
module load gcc/9.2.0
ROOT="$HOME/scratch/data/Teff/genome_comparison_remaining_20260924"
test -s "$ROOT/syri_smoke/PASS"
mkdir "$ROOT/dna_reverse"
cd "$ROOT/dna_reverse"
MM=/data/gpfs/assoc/pgl/bin/conda/conda_envs/ragtag/bin/minimap2
SYRI="$ROOT/tools/syri_venv/bin/syri"
"$MM" --version > minimap2.version.txt
"$SYRI" --version > syri.version.txt
sha256sum "$ROOT/inputs/PI494237_hap1.chr.fa" "$ROOT/inputs/Dabbi.chr.fa" > inputs.sha256
"$MM" -t "$SLURM_CPUS_PER_TASK" -cx asm5 --eqx --cs=short "$ROOT/inputs/PI494237_hap1.chr.fa" "$ROOT/inputs/Dabbi.chr.fa" > reverse.paf.partial 2> minimap2.log
mv reverse.paf.partial reverse.paf
"$SYRI" -c reverse.paf -r "$ROOT/inputs/PI494237_hap1.chr.fa" -q "$ROOT/inputs/Dabbi.chr.fa" -F P --prefix reverse_ --nc "$SLURM_CPUS_PER_TASK" --no-chrmatch --nosnp > syri.stdout 2> syri.stderr
test -s reverse_syri.out
test -s reverse_syri.summary
printf 'Reverse-direction application completed; compare candidates, not validated variants\n' > COMPLETE
