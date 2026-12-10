#!/bin/bash
#SBATCH --job-name=v2_hic_pilot
#SBATCH --partition=cpu-s2-core-0
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=%x_%j.out
# Usage: sbatch hic_pilot_v2.sbatch <scripts_dir>
# Re-maps the SAME 1% name-hash pilot FASTQs (hic_qc/sample/R{1,2}.fq, seed PI494237-hic-pilot-v1,
# 3,260,070 pairs) to the full v2 hap1 FASTA with the unchanged map phase of
# scripts/genome_publication/hic_qc_job.sh (bwa 0.7.19 mem -5SP, samtools 1.18 sort -n, hic_qc.py
# contacts/plot). Pilot directory is read-only.
set -euo pipefail
source "$1/common.sh"
export HIC_BWA=$P/hic/bin/bwa HIC_SAMTOOLS=$P/wasp/bin/samtools
PY=$P/wasp/bin/python
PILOT=$HOME/scratch/data/Teff/Teff_genome_publication/hic_qc
O=$R/hic_qc_v2; mkdir -p "$O/reference" "$O/logs"; cd "$O"
test ! -e MAP_COMPLETE
cp "$H1V2" reference/hap1_v2.fa
sha256sum "$H1V2" reference/hap1_v2.fa "$PILOT/sample/R1.fq" "$PILOT/sample/R2.fq" "$1/hic_qc.py" > inputs.sha256
"$PY" -c 'import sys;sys.path.insert(0,sys.argv[1]);import hic_qc,re;n=hic_qc.reference("reference/hap1_v2.fa");print(len(n),sum(n.values()));assert len([x for x in n if re.fullmatch(r"Teff1H(?:[1-9]|10)[AB]",x)])==20' "$1"
"$HIC_BWA" index reference/hap1_v2.fa 2> logs/bwa.index.log
"$HIC_BWA" mem -t 6 -5SP reference/hap1_v2.fa "$PILOT/sample/R1.fq" "$PILOT/sample/R2.fq" 2> logs/bwa.mem.log |
    "$HIC_SAMTOOLS" sort -n -@ 1 -m 2G -T "$O/sort_tmp" -o sample.namesort.bam -
"$HIC_SAMTOOLS" quickcheck -v sample.namesort.bam
"$HIC_SAMTOOLS" view -h sample.namesort.bam | "$PY" "$1/hic_qc.py" contacts reference/hap1_v2.fa qc
"$PY" - <<'PYX'
import json
b=json.load(open('qc/qc.json'))
assert b['counts']['input_pairs']==3260070, 'SAM/input pair accounting mismatch (pilot selected 3,260,070)'
print('pair accounting OK', b['counts']['input_pairs'])
PYX
"$PY" "$1/hic_qc.py" plot qc
sha256sum qc/* > output.sha256
rm -f reference/hap1_v2.fa.{bwt,sa,pac,ann,amb}
touch MAP_COMPLETE
