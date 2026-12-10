#!/bin/bash
#SBATCH --job-name=ep_segaln
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --output=%x_%j.out
# Usage: sbatch 03_seg_align.sh <workdir>
# Where else does each terminal segment's sequence sit? minimap2 asm5 of every candidate
# terminal component (plus Dabbi terminal windows and the two contig-65/70 tail pieces) against
# the full hap1, hap2 and Dabbi assemblies (chromosomes + unplaced). Secondary hits kept (-N 20).
set -euo pipefail
W=$1
P=/data/gpfs/assoc/pgl/bin/conda/conda_envs
MM=$P/ragtag/bin/minimap2
SAM=$P/wasp/bin/samtools
H1=$HOME/scratch/data/Teff/ref/HAP1.fa
H2=$HOME/scratch/data/Teff/ref/HAP2.fa
DB=$HOME/scratch/data/Teff/genome_comparison_remaining_20260924/inputs/Dabbi.toplevel.fa.gz
O=$W/segaln; mkdir -p "$O"; cd "$O"
[ -e db.fa ] || { zcat "$DB" > db.fa; "$SAM" faidx db.fa; }
for f in "$H1" "$H2"; do [ -e "$f.fai" ] || "$SAM" faidx "$f"; done
# query list: region_id asm seq start0 end0
awk -F'\t' 'NR>1 && $6=="term_comp"{print $1"\t"$2"\t"$3"\t"$4"\t"$5}' "$W/inputs/regions.tsv" > q.tsv
cat >> q.tsv <<'EOQ'
db_3B_5p_term150k	db	3B	0	150000
db_5B_3p_term300k	db	5B	23906550	24206550
h1_10B_3p_c70tail415k	h1	HAP1_Teff1H10B	19592445	20007445
h2_10B_5p_c65tail442k	h2	HAP2_Teff2H10B	1100	443100
h1_4B_3p_term300k	h1	HAP1_Teff1H4B	28851000	29151000
h1_4A_3p_term300k	h1	HAP1_Teff1H4A	32410000	32710000
EOQ
: > q.fa
while IFS=$'\t' read -r id asm seq s e; do
  case $asm in h1) F=$H1;; h2) F=$H2;; db) F=db.fa;; esac
  "$SAM" faidx "$F" "$seq:$((s+1))-$e" | sed "1s/.*/>$id/" >> q.fa
done < q.tsv
"$SAM" faidx q.fa
for t in h1:$H1 h2:$H2 db:db.fa; do
  n=${t%%:*}; f=${t#*:}
  "$MM" -x asm5 -t 14 --secondary=yes -N 20 -c "$f" q.fa 2> mm_$n.log | cut -f1-12,13-17 > q_vs_$n.paf
done
echo done > COMPLETE
