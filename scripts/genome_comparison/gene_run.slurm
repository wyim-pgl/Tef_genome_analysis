#!/bin/bash
#SBATCH --job-name=teff_gene_correspondence
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --partition=cpu-s2-core-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=gene_%j.out
#SBATCH --error=gene_%j.err
set -euo pipefail
set -o noclobber
ROOT="$HOME/scratch/data/Teff/genome_comparison_remaining_20260924/gene_correspondence/attempt2"
cd "$ROOT"
BIN=/data/gpfs/assoc/pgl/bin/conda/conda_envs/busco5/bin
PY="$BIN/python"
DM="$BIN/diamond"
# Exclusive new directories prevent accidental repeated execution or overwriting.
mkdir run_started
"$DM" version > diamond_version.txt
"$PY" --version > python_version.txt
"$PY" gene_correspondence.py freeze --kind own --gff own.gff3.gz --peptide "$HOME/scratch/data/Teff/ref/teff.pep" --out own
"$PY" gene_correspondence.py freeze --kind dabbi --gff dabbi.gff3.gz --peptide "$HOME/scratch/data/Teff/genome_comparison_20260924/dabbi.pep" --out dabbi
"$DM" makedb --in own/proteins.fa --db own/proteins --threads 8
"$DM" makedb --in dabbi/proteins.fa --db dabbi/proteins --threads 8
for direction in own_to_dabbi dabbi_to_own; do
    if [ "$direction" = own_to_dabbi ]; then q=own; s=dabbi; else q=dabbi; s=own; fi
    "$DM" blastp --query "$q/proteins.fa" --db "$s/proteins" --out "$direction.tsv" --sensitive --evalue 1e-5 --max-target-seqs 0 --max-hsps 1 --threads 8 --outfmt 6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen slen
 done
"$PY" gene_correspondence.py summarize --own own --dabbi dabbi --forward own_to_dabbi.tsv --reverse dabbi_to_own.tsv --out tables
printf 'completed\n' > COMPLETE
