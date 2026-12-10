#!/bin/bash
# Fetch the cv. Tsedey (DZ-Cr-37) draft assembly (Cannarozzi et al., 2014, BMC Genomics 15:581)
# from NCBI GenBank GCA_000970635.1 / ASM97063v1 and verify the official NCBI md5 checksums.
# Also fetch the CoGe gid 22790 genome record (the paper's "genome and maker annotations") for the
# MAKER annotation used by protein-mode BUSCO. Run on pronghorn login node (network).
# Usage: bash tsedey_fetch.sh <workdir>
set -euo pipefail
W=$1
mkdir -p "$W/inputs/ncbi" "$W/inputs/coge"
cd "$W/inputs/ncbi"
B=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/970/635/GCA_000970635.1_ASM97063v1
A=GCA_000970635.1_ASM97063v1
for f in md5checksums.txt uncompressed_checksums.txt README.txt assembly_status.txt \
         ${A}_assembly_report.txt ${A}_assembly_stats.txt ${A}_fcs_report.txt \
         ${A}_genomic.fna.gz ${A}_genomic_gaps.txt.gz \
         ${A}_assembly_structure/Primary_Assembly/scaffold_localID2acc; do
  test -e "$(basename "$f")" || curl -sSf -m 900 -o "$(basename "$f")" "$B/$f"
done
# official md5 for every downloaded file that NCBI lists
for f in ${A}_assembly_report.txt ${A}_assembly_stats.txt ${A}_fcs_report.txt \
         ${A}_genomic.fna.gz ${A}_genomic_gaps.txt.gz; do
  want=$(awk -v f="./$f" '$2==f{print $1}' md5checksums.txt)
  got=$(md5sum "$f" | cut -d' ' -f1)
  test -n "$want" && test "$want" = "$got" || { echo "MD5 MISMATCH $f" >&2; exit 1; }
  echo "md5 OK $f $got"
done
want=$(awk '$2=="./'${A}'_assembly_structure/Primary_Assembly/scaffold_localID2acc"{print $1}' md5checksums.txt)
test "$want" = "$(md5sum scaffold_localID2acc | cut -d' ' -f1)" && echo "md5 OK scaffold_localID2acc"
sha256sum ./* > sha256.txt
cd "$W/inputs/coge"
test -e genome_22790.json || curl -sSf -m 300 -o genome_22790.json https://genomevolution.org/coge/api/v1/genomes/22790
sha256sum genome_22790.json > sha256.txt
echo FETCH_OK
