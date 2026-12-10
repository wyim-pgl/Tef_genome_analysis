#!/bin/bash
#SBATCH --job-name=apf_screen
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --output=%x_%j.out
# Usage: sbatch pronghorn_screen.sh <workdir> <hap1|hap2>
# Archive preflight (todo G6): for one haplotype of the PI494237 release candidate
#  1) per-sequence md5 identity of the HiFi-mapping reference (HAPn.fa, "HAPn_" prefix) vs release FASTA
#  2) HiFi per-sequence depth from the end_placement BAM (MAPQ>=0 and MAPQ>=20)
#  3) kraken2 on 10-kb windows against the lab's custom bacteria/archaea/viral DB (opuntia_coche)
set -euo pipefail
W=$1; H=$2
case $H in hap1) P=HAP1_;; hap2) P=HAP2_;; *) exit 2;; esac
E=/data/gpfs/assoc/pgl/bin/conda/conda_envs
SAM=$E/wasp/bin/samtools
SEQKIT=$E/RNASEQ_bch709/bin/seqkit
K2=$E/kraken2/bin/kraken2
PY=$E/RNASEQ_bch709/bin/python3   # compute nodes have no system python3
DB=/data/gpfs/assoc/pgl/data/opuntia_coche/kraken2/Opuntia
REF=$HOME/scratch/data/Teff/ref/${H^^}.fa
BAM=$HOME/scratch/data/Teff/end_placement_20261003/hifi/$H/hifi.bam
REL=$W/inputs/PI494237_$H.genome.fa.gz
O=$W/$H; rm -rf "$O"; mkdir -p "$O"; cd "$O"
"$PY" $W/scripts/seq_md5.py "$REF" "$P" | sort > ref.md5.tsv
"$PY" $W/scripts/seq_md5.py "$REL" | sort > rel.md5.tsv
cmp ref.md5.tsv rel.md5.tsv && echo IDENTICAL > identity.txt || echo DIFFERENT > identity.txt
"$SAM" --version | head -1 > versions.txt; "$K2" --version | head -1 >> versions.txt
"$SAM" coverage --min-MQ 0  "$BAM" > cov_mq0.tsv
"$SAM" coverage --min-MQ 20 "$BAM" > cov_mq20.tsv
"$SEQKIT" sliding -g -s 10000 -W 10000 "$REL" -o windows.fa.gz
"$K2" --db "$DB" --threads 8 --confidence 0.1 --use-names \
  --report kraken.report --output kraken.out.tmp windows.fa.gz 2> kraken.log
awk -F'\t' '$1=="C"' kraken.out.tmp | cut -f2-4 > kraken.classified.tsv
rm kraken.out.tmp windows.fa.gz
echo done > COMPLETE
