#!/bin/bash
#SBATCH --job-name=teff_frac_miniprot
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --output=%x_%j.out
# Genomic check of "lost" copies: align the retained copy's protein (longest isoform,
# ref/teff.pep) to the syntenic-gap interval of the other subgenome with miniprot.
# Usage: sbatch gap_miniprot.slurm <workdir containing intervals.tsv>
# (time limit comes from SBATCH_TIMELIMIT; do not pass --time)
set -euo pipefail
W=${1:?workdir}
REF=$HOME/scratch/data/Teff/ref
ENV=/data/gpfs/assoc/pgl/bin/conda/conda_envs/evidencemodeler/bin
cd "$W"
test -s intervals.tsv

# 1. query proteins: longest isoform per gene, terminal '*' stripped, named by gene
"$ENV/python3" - <<'PY'
import re
want = {l.split("\t")[1] for i, l in enumerate(open("intervals.tsv")) if i}
best, seq, name = {}, [], None
def flush():
    if name:
        g = re.sub(r"\.t\d+$", "", name)
        s = "".join(seq).rstrip("*")
        if g in want and len(s) > len(best.get(g, "")):
            best[g] = s
import os
for line in open(os.path.expanduser("~/scratch/data/Teff/ref/teff.pep")):
    if line.startswith(">"):
        flush(); name = line[1:].split()[0]; seq = []
    else:
        seq.append(line.strip())
flush()
missing = want - best.keys()
with open("query.faa", "w") as o:
    for g in sorted(best):
        o.write(f">{g}\n{best[g]}\n")
print(f"queries={len(best)} missing={len(missing)}")
PY

# 2. target intervals, renamed by interval_id
awk -F'\t' 'NR>1{print $3":"$4+1"-"$5"\t"$1}' intervals.tsv > regions.map
cut -f1 regions.map > regions.txt
"$ENV/samtools" faidx "$REF/HAP1.fa" -r regions.txt > targets.raw.fa
awk 'NR==FNR{m[">"$1]=">"$2; next} /^>/{print m[$1]; next} {print}' regions.map targets.raw.fa > targets.fa
grep -c '>' targets.fa

# 3. miniprot, permissive secondary reporting (-p/--outs 0.05, -N 300) so the own-interval hit is
#    reported even when the query self-hits another interval (first run with -p 0.7 default lost
#    15/300 positive controls this way); own-interval hits are selected downstream.
"$ENV/miniprot" -t "$SLURM_CPUS_PER_TASK" -d targets.mpi targets.fa
"$ENV/miniprot" -t "$SLURM_CPUS_PER_TASK" --gff -N 300 -p 0.05 --outs=0.05 targets.mpi query.faa > miniprot.gff
"$ENV/miniprot" --version > miniprot.version
sha256sum intervals.tsv query.faa targets.fa miniprot.gff > outputs.sha256
echo COMPLETE "$(date)" > COMPLETE
