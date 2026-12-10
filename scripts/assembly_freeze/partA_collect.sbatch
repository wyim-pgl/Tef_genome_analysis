#!/bin/bash
#SBATCH --job-name=af_partA
#SBATCH --partition=cpu-s2-core-0
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --cpus-per-task=12
#SBATCH --mem=48G
#SBATCH --output=%x_%j.out
# Usage: sbatch partA_collect.sbatch <scripts_dir>
# hap2 6B 5' h2tg000113l (v1 = v2 = Teff2H6B 1-71557): collect the raw evidence only.
#  1. sequence: 113l (whole + 2-kb tiles), the 29l head and the hap1 30l head vs hap1 v2, hap2 v2, Dabbi
#  2. HiFi (v1 BAMs from end_placement, primary + supplementary records) around both 6B/6A/10B 5' ends
#  3. Hi-C (v1 pairs, both ends MAPQ>=30) with an end in those regions
set -euo pipefail
source "$1/common.sh"
O=$W/partA; mkdir -p "$O"; cd "$O"
test ! -e COMPLETE
sha256sum "$H1V2" "$H2V2" > inputs.sha256
# --- 1. sequence
"$SAM" faidx "$H2V2" Teff2H6B:1-71557 | sed '1s/.*/>h2_113l/' > q.fa
"$SAM" faidx "$H2V2" Teff2H6B:71658-146656 | sed '1s/.*/>h2_29l_head/' >> q.fa
"$SAM" faidx "$H1V2" Teff1H6B:1-74999 | sed '1s/.*/>h1_30l_head/' >> q.fa
for s in $(seq 1 2000 71557); do e=$((s+1999)); [ $e -gt 71557 ] && e=71557
  "$SAM" faidx "$H2V2" Teff2H6B:$s-$e | sed "1s/.*/>tile_${s}_${e}/"; done > tiles.fa
for t in h1:$H1V2 h2:$H2V2 db:$DB; do n=${t%%:*}; f=${t#*:}
  "$MM" -x asm5 -t 12 --secondary=yes -N 50 -c "$f" q.fa 2> mm_q_$n.log | cut -f1-12,13-17 > q_vs_$n.paf
  "$MM" -x asm5 -t 12 --secondary=yes -N 50 -c "$f" tiles.fa 2> mm_t_$n.log | cut -f1-12,13-17 > tiles_vs_$n.paf
done
# --- 2. HiFi (v1 coordinates: hap2 6B 1-71557 = 113l, 71658.. = 29l core; 29l head at 6A 10200-85199 (-);
#        hap1 6B 1.. = 30l core; hap1 30l head at 10B 3101-78099 (-))
"$SAM" view -b -o hifi_h2.bam "$EP/hifi/hap2/hifi.bam" HAP2_Teff2H6B:1-300000 HAP2_Teff2H6A:1-300000
"$SAM" view -b -o hifi_h1.bam "$EP/hifi/hap1/hifi.bam" HAP1_Teff1H6B:1-300000 HAP1_Teff1H10B:1-300000
for b in hifi_h2.bam hifi_h1.bam; do "$SAM" sort -o ${b%.bam}.s.bam $b; mv ${b%.bam}.s.bam $b; "$SAM" index $b; done
"$SAM" idxstats "$EP/hifi/hap2/hifi.bam" > h2_idxstats.tsv
# --- 3. Hi-C (v1 pairs: chr1 pos1 mapq1 chr2 pos2 mapq2)
for h in 1 2; do
  zcat "$EP/hic/hap$h/pairs.tsv.gz" | awk -F'\t' -v H=$h 'BEGIN{OFS="\t"}
    function hit(c,p){ return ((c=="HAP"H"_Teff"H"H6B"||c=="HAP"H"_Teff"H"H6A"||c=="HAP"H"_Teff"H"H10B") && p<1100000) }
    $3>=30 && $6>=30 && (hit($1,$2)||hit($4,$5))' | gzip > hic_h$h.region_pairs.tsv.gz &
done
wait
cp "$EP/results/hic_hap2.marginal.tsv" "$EP/results/hic_hap1.marginal.tsv" .
echo done > COMPLETE
