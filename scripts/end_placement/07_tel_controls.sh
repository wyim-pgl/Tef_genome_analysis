#!/bin/bash
#SBATCH --job-name=ep_telctl
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=%x_%j.out
# Usage: sbatch 07_tel_controls.sh <workdir>
# Control for tel_read_ends: terminal telomere arrays (last/first 30 kb) of every telomere-positive
# hap1 end (ctl_tel_end regions). Expected: reads come from the inner side only and end in repeat.
set -euo pipefail
W=$1
P=/data/gpfs/assoc/pgl/bin/conda/conda_envs
export SAMTOOLS=$P/wasp/bin/samtools
PY=$P/wasp/bin/python3
cd "$W/results"
"$PY" - "$W" <<'EOPY'
import csv, sys
sys.path.insert(0, sys.argv[1] + '/scripts')
import hifi_query as hq
fa = '/data/gpfs/home/wyim/scratch/data/Teff/ref/HAP1.fa'
L = {l.split('\t')[0]: int(l.split('\t')[1]) for l in open(fa + '.fai')}
with open('ctl_h1.tel.tsv', 'w') as out:
    out.write('region_id\tseq\tarray_start\tarray_end\torient\ttel_bp\n')
    for r in csv.DictReader(open(sys.argv[1] + '/inputs/regions.tsv'), delimiter='\t'):
        if r['asm'] != 'h1' or r['kind'] != 'ctl_tel_end':
            continue
        s, e = int(r['start']), int(r['end'])
        lo, hi = (0, 30000) if s == 0 else (L[r['seq']] - 30000, L[r['seq']])
        runs = hq.find_tel_runs(hq.fetch(fa, r['seq'], lo, hi), lo)
        if runs:
            x, y, o, bp = max(runs, key=lambda q: q[3])
            out.write(f"{r['region_id']}\t{r['seq']}\t{x}\t{y}\t{o}\t{bp}\n")
EOPY
"$PY" "$W/scripts/tel_read_ends.py" --bam "$W/hifi/hap1/hifi.bam" --tel ctl_h1.tel.tsv --out telends_ctl_h1.tsv
echo done > COMPLETE_telctl
