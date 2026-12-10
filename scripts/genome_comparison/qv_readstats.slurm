#!/bin/bash
#SBATCH --job-name=teff_hifi_readstats
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --partition=cpu-s2-core-0
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --output=readstats_%j.out
#SBATCH --error=readstats_%j.err
set -euo pipefail
W="$HOME/scratch/data/Teff/qv_hifi_k21_20260924"
test -s "$W/reads/PASS"
mkdir "$W/read_stats"
S=/data/gpfs/assoc/pgl/bin/conda/conda_envs/wasp/bin/seqkit
"$S" version > "$W/read_stats/seqkit.version.txt"
"$S" stats -a -T -j "$SLURM_CPUS_PER_TASK" "$W/reads/m64047_210613_103336.ccs.fastq.gz" > "$W/read_stats/hifi_stats.tsv"
test -s "$W/read_stats/hifi_stats.tsv"
printf 'Raw FASTQ statistics completed; coverage denominator must be explicit\n' > "$W/read_stats/COMPLETE"
