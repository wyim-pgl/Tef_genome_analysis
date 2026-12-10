#!/bin/bash
#SBATCH --job-name=rqc_kmer
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --cpus-per-task=2
#SBATCH --mem=2G
#SBATCH --array=1-72%36
#SBATCH --output=logs/kmer_%A_%a.out
# Relative rRNA / plastid read index (the hap1 annotation has no rRNA genes and no plastid contig).
# First 1,000,000 R1 reads per library; reads containing a universal primer-site k-mer (either strand):
#   rRNA:    18S 1391 site GTACACACCGCCCGTC, 18S EukA AACCTGGTTGATCCTGCCAGT,
#            5.8S ITS3 site GCATCGATGAAGAACGCAGC, 28S LR0R site ACCCGCTGAACTTAAGC
#   plastid: rbcLa-F ATGTCACCACAAACAGAGACTAAAGC, psbA3'f GTTATGCATGAACGTAATGCTC
# The 1391 site is shared by plastid / mito 16S, so 'rrna' includes organellar rRNA.
# Usage: sbatch rrna_kmer.sbatch W   -> W/kmer/<S>.tsv
set -euo pipefail
W=$1; T=$HOME/scratch/data/Teff
cd "$W"; mkdir -p kmer
S=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $T/hap1_quant/samples.txt)
rc() { echo "$1" | rev | tr ACGT TGCA; }
pat() { for k in "$@"; do echo "$k"; rc "$k"; done; }
pat GTACACACCGCCCGTC AACCTGGTTGATCCTGCCAGT GCATCGATGAAGAACGCAGC ACCCGCTGAACTTAAGC > kmer/$S.rrna.pat
pat ATGTCACCACAAACAGAGACTAAAGC GTTATGCATGAACGTAATGCTC > kmer/$S.pt.pat
zcat $T/RNASeq/${S}_R1.fastq.gz | head -n 4000000 | awk 'NR%4==2' > kmer/$S.seq || true
n=$(wc -l < kmer/$S.seq)
r=$(grep -c -F -f kmer/$S.rrna.pat kmer/$S.seq || true)
p=$(grep -c -F -f kmer/$S.pt.pat kmer/$S.seq || true)
printf "sample\treads\trrna_kmer_reads\tplastid_kmer_reads\n%s\t%s\t%s\t%s\n" "$S" "$n" "$r" "$p" > kmer/$S.tsv
rm -f kmer/$S.seq kmer/$S.rrna.pat kmer/$S.pt.pat
cat kmer/$S.tsv
