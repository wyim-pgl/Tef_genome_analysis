#!/bin/bash
#SBATCH --job-name=teff_helixer
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --partition=cpu-s2-core-0
#SBATCH --cpus-per-task=32
#SBATCH --mem=200G
#SBATCH --output=%x_%j.out
# Evidence-free Helixer gene prediction, matched to the 2026 teff pangenome (Helixer --lineage land_plant).
# Usage (positional args, not --export; quarantine Q17.1):
#   sbatch helixer_run.sbatch <name> <genome.fa> [cpu|gpu]      (default cpu)
# GPU note (2026-10-04, job 6186781): pronghorn gpu-s2-core-0 (Tesla P100) runs NVIDIA driver 470.57.02 (CUDA 11.4);
# the container's TensorFlow 2.15 needs a CUDA 12 driver -> "CUDA driver version is insufficient for CUDA runtime
# version". GPU mode would need `sbatch -A gpu-s2-pgl-0 -p gpu-s2-core-0 --gres=gpu:1 ... gpu` on a newer driver.
# Container: Sylvan_20260930_helixer.sif (Helixer v0.3.7; pangenome used v0.3.6) - lab wiki installs.md
# "Helixer v0.3.7 in the Sylvan container". land_plant parameters = what `--lineage land_plant` sets:
# subsequence 64152, overlap offset 32076, overlap core 48114. The bundled land_plant.h5 is used instead of
# `--lineage` so that no model download happens at run time; its sha256 is recorded.
set -euo pipefail
NAME=${1:?name}; FA=${2:?genome fasta}; DEV=${3:-cpu}
SIF=/data/gpfs/assoc/pgl/data/Deschampsia/sylvan/singularity/Sylvan_20260930_helixer.sif
SIF_SHA=be38cf023592bd356f3a4efb2b1780a863a832af01cc1343a5cab4a2207c9621
W=$HOME/scratch/data/Teff/helixer_20261003
OUT=$W/$NAME; mkdir -p "$OUT"; cd "$OUT"
log() { echo "[$(date -u +%FT%TZ)] $*" | tee -a run_summary.txt; }
log "job=$SLURM_JOB_ID node=$(hostname) name=$NAME fasta=$FA device=$DEV"
got=$(sha256sum "$SIF" | cut -d' ' -f1)
[ "$got" = "$SIF_SHA" ] || { log "FAIL: SIF sha256 $got != $SIF_SHA"; exit 2; }
log "SIF sha256 OK"
sha256sum "$FA" > input.sha256
NV=""; ENVX="--env TF_XLA_FLAGS=--tf_xla_auto_jit=0"
if [ "$DEV" = gpu ]; then NV="--nv"; nvidia-smi -L | tee -a run_summary.txt; else ENVX="$ENVX --env CUDA_VISIBLE_DEVICES=-1"; fi
X="singularity exec $NV $ENVX -B $W -B $(dirname "$(readlink -f "$FA")") $SIF"
$X micromamba run -p /opt/envs/helixer python -c 'import helixer, tensorflow as tf; print("helixer", getattr(helixer,"__version__","?"), "tf", tf.__version__, "gpus", tf.config.list_physical_devices("GPU"))' 2>&1 | tail -3 | tee -a run_summary.txt
$X sha256sum /usr/local/src/Helixer/models/land_plant.h5 | tee model.sha256
$X micromamba run -p /opt/envs/helixer pip show helixer 2>/dev/null | grep -E "^(Name|Version)" | tee -a run_summary.txt
$X micromamba run -p /opt/envs/helixer Helixer.py --help > helixer_help.txt 2>&1 || true
mkdir -p "$OUT/tmp"
t0=$(date +%s); rc=0
$X micromamba run -p /opt/envs/helixer Helixer.py \
  --fasta-path "$(readlink -f "$FA")" --species "$NAME" \
  --model-filepath /usr/local/src/Helixer/models/land_plant.h5 \
  --subsequence-length 64152 --overlap-offset 32076 --overlap-core-length 48114 \
  --temporary-dir "$OUT/tmp" --gff-output-path "$OUT/${NAME}.helixer.gff3" > helixer.log 2>&1 || rc=$?
log "Helixer rc=$rc runtime_s=$(( $(date +%s) - t0 ))"
[ -s "${NAME}.helixer.gff3" ] || { log "FAIL: empty GFF"; tail -30 helixer.log; exit 3; }
log "genes=$(awk -F'\t' '$3=="gene"' ${NAME}.helixer.gff3 | wc -l) mRNA=$(awk -F'\t' '$3=="mRNA"' ${NAME}.helixer.gff3 | wc -l)"
touch COMPLETE
