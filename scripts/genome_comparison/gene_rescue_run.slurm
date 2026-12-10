#!/bin/bash
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --partition=cpu-s2-core-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --job-name=teff_gene_rescue
set -euo pipefail
ROOT="$HOME/scratch/data/Teff/genome_comparison_remaining_20260924"
RUN="$ROOT/gene_rescue"
PY=/data/gpfs/assoc/pgl/bin/conda/conda_envs/busco5/bin/python
MM=/data/gpfs/assoc/pgl/bin/conda/conda_envs/ragtag/bin/minimap2
KIND="$1"
if [[ "$KIND" == own ]]; then
  CDS="$HOME/scratch/data/Teff/ref/teff.cds"
  TARGET="$ROOT/inputs/Dabbi.toplevel.fa.gz"
  GFF="$ROOT/gene_correspondence/dabbi.gff3.gz"
  EXPECT=24719
  printf '002f82993aa5aa14b687368d1e5cdde0cc5afce25e94cb385d07c1c370821d2d  %s\n' "$TARGET" | sha256sum -c -
elif [[ "$KIND" == dabbi ]]; then
  CDS="$HOME/scratch/data/Teff/ab_label/dabbi.cds"
  TARGET="$HOME/scratch/data/Teff/ref/HAP1.fa"
  GFF="$ROOT/gene_correspondence/own.gff3.gz"
  EXPECT=26847
else exit 2; fi
WORK="$RUN/$KIND"
"$PY" "$RUN/gene_rescue.py" prepare --selected "$ROOT/gene_correspondence/attempt2/$KIND/selected.tsv" --status "$ROOT/gene_correspondence/attempt2/tables/${KIND}_status_cov70.tsv" --cds "$CDS" --out "$WORK"
"$PY" -c 'import json,sys; d=json.load(open(sys.argv[1])); assert d["candidates"]==int(sys.argv[2]); assert d["missing_CDS"]==0' "$WORK/preparation.json" "$EXPECT"
"$MM" --version > "$WORK/minimap2.version.txt"
sha256sum "$TARGET" "$RUN/gene_rescue.py" "$RUN/gene_correspondence.py" > "$WORK/input_sha256.txt"
printf '%s\n' "$MM -cx splice:hq -uf --eqx --cs=short --secondary=yes -N 100 -p 0.5 -t 8 $TARGET $WORK/queries.fa" > "$WORK/command.txt"
"$MM" -cx splice:hq -uf --eqx --cs=short --secondary=yes -N 100 -p 0.5 -t 8 "$TARGET" "$WORK/queries.fa" > "$WORK/alignments.paf" 2> "$WORK/minimap2.log"
"$PY" "$RUN/gene_rescue.py" summarize --work "$WORK" --paf "$WORK/alignments.paf" --gff "$GFF"
touch "$WORK/COMPLETE"
