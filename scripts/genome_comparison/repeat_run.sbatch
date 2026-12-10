#!/bin/bash
#SBATCH --job-name=teff_repeat
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --partition=cpu-s2-core-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --array=0-1%2
set -euo pipefail
ROOT="$HOME/scratch/data/Teff/genome_comparison_remaining_20260924"
PY=/data/gpfs/assoc/pgl/bin/conda/conda_envs/busco5/bin/python
RM=/data/gpfs/assoc/pgl/bin/REPET/RepeatMasker-4.1.0/RepeatMasker/RepeatMasker
MODE=${1:?supply smoke or full}
case "$MODE" in smoke|full) ;; *) exit 2 ;; esac
NAMES=(Dabbi.chr.fa PI494237_hap1.chr.fa)
NAME=${NAMES[$SLURM_ARRAY_TASK_ID]}
LIB="$ROOT/inputs/PI494237.archival.EDTA.TElib.fa"
OUT="$ROOT/repeats/${MODE}_${NAME}"
mkdir "$OUT"
# Fail closed on changed genome, library, or manifest; never mask a partial transfer.
"$PY" -c 'import json,sys; from pathlib import Path; sys.path.insert(0,sys.argv[1]); from repeat_summary import sha256; r=Path(sys.argv[2]); m=json.loads((r/"repeats/frozen_manifest.json").read_text()); assert all(sha256(r/"inputs"/n)==v["sha256"] for n,v in m["inputs"].items())' "$ROOT/repeats/scripts" "$ROOT"
FASTA="$ROOT/inputs/$NAME"
if [ "$MODE" = smoke ]; then
    FASTA="$ROOT/repeats/$NAME.smoke.fa"
else
    test -s "$ROOT/repeats/smoke_Dabbi.chr.fa/validated.json"
    test -s "$ROOT/repeats/smoke_PI494237_hap1.chr.fa/validated.json"
fi
"$RM" -e rmblast -pa 2 -lib "$LIB" -libdir "$ROOT/repeats/library_snapshot" -cutoff 225 -frag 60000 -gc 40 -no_is -a -gff -dir "$OUT" "$FASTA" > "$OUT/RepeatMasker.log" 2>&1
HASH=$("$PY" -c 'import json,sys; from pathlib import Path; m=json.loads(Path(sys.argv[1]).read_text()); print(m["smoke" if sys.argv[2]=="smoke" else "inputs"][sys.argv[3]+(".smoke.fa" if sys.argv[2]=="smoke" else "")]["sha256"])' "$ROOT/repeats/frozen_manifest.json" "$MODE" "$NAME")
"$PY" "$ROOT/repeats/scripts/repeat_summary.py" --fasta "$FASTA" --rm-out "$OUT/$(basename "$FASTA").out" --expected-sha256 "$HASH" --output "$OUT/validated.json"
# Validated output is written only after successful RepeatMasker and bounds/union parsing.
printf 'job=%s task=%s mode=%s complete\n' "$SLURM_ARRAY_JOB_ID" "$SLURM_ARRAY_TASK_ID" "$MODE"
