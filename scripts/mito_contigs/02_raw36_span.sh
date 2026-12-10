#!/bin/bash
#SBATCH --job-name=mito_r36
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --output=%x_%j.out
# Usage: sbatch 02_raw36_span.sh <workdir>
# Re-joins v1 pieces of hifiasm contig h1tg000036l (raw 700,001-1,202,999; built locally as
# <workdir>/inputs/raw36.fa) and maps the HiFi reads that sat on those pieces to it, so reads can
# span the scaffolder cut points (raw 879,000 / 882,000 / 973,000 = offsets 179,000 / 182,000 / 273,000).
set -euo pipefail
W=$1
P=/data/gpfs/assoc/pgl/bin/conda/conda_envs
SAM=$P/wasp/bin/samtools; MM=$P/ragtag/bin/minimap2
B=$HOME/scratch/data/Teff/end_placement_20261003/hifi/hap1/hifi.bam
cd "$W"; mkdir -p raw36 && cd raw36
"$SAM" view -b -F 0x904 "$B" HAP1_Teff1H10A:3454448-3684448 HAP1_Teff1H10A:5960000-5975000 \
   HAP1_Teff1H10A:6595284-6774283 HAP1_un1h000036l_882000_957999 HAP1_un1h000036l_958000_961999 \
   HAP1_un1h000036l_962000_964999 HAP1_un1h000036l_965000_972999 > src.bam
"$SAM" fastq src.bam 2>/dev/null > src.fq
# add the full mt-candidate read set so that mt reads compete for the 91-kb piece
cat src.fq ../mt_reads.fq | awk 'NR%4==1{keep=!($1 in s); s[$1]=1} keep' > reads.fq
"$MM" -ax map-hifi --secondary=no -t 8 ../inputs/raw36.fa reads.fq 2> map.log | "$SAM" sort -o raw36.bam -
"$SAM" index raw36.bam
"$SAM" depth -a -Q 0 raw36.bam > depth_q0.tsv
"$SAM" depth -a -Q 20 raw36.bam > depth_q20.tsv
# reads spanning each cut with >= 2 kb aligned on both sides (primary, MAPQ>=20)
for J in 179000 182000 273000; do
  n=$("$SAM" view -F 0x904 -q 20 raw36.bam | awk -v j=$J '{p=$4; c=$6; l=0; while(match(c,/[0-9]+[MDN=X]/)){l+=substr(c,RSTART,RLENGTH-1); c=substr(c,RSTART+RLENGTH)} if(p<=j-2000 && p+l>=j+2000) n++} END{print n+0}')
  echo -e "$J\t$n"
done > span.tsv
echo done > COMPLETE
