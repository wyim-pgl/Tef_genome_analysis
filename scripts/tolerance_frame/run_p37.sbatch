#!/usr/bin/env bash
#SBATCH --job-name=tf_p37
#SBATCH --partition=cpu-s2-core-0
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --output=%x_%j.log
# Tolerance frame with P37 focal (analysis/tolerance_frame_p37/PREREGISTRATION.md) plus the P55-mode regression run.
# Run from the repo CI copy: cd ~/scratch/data/Teff/teff_repo_ci && sbatch scripts/tolerance_frame/run_p37.sbatch
# Time limit comes from SBATCH_TIMELIMIT (lab rule); no --time here.
set -euo pipefail
ENV=~/scratch/bin/conda/conda_envs/teff-tests
export PATH=$ENV/bin:$PATH TMPDIR=~/scratch/tmp OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
W=~/scratch/data/Teff/tolerance_frame_p37_run/$SLURM_JOB_ID
mkdir -p "$W/p55" "$W/p37"
python -c "import sys, numpy, pandas, scipy; print(sys.version.split()[0], numpy.__version__, pandas.__version__, scipy.__version__)"
python -I scripts/tolerance_frame/tolerance_tests.py --focal P55 --out "$W/p55" > "$W/p55.log" 2>&1
python -I scripts/tolerance_frame/tolerance_tests.py --focal P37 --out "$W/p37" > "$W/p37.log" 2>&1
python -I scripts/tolerance_frame/curvula_p37.py > "$W/curvula.log" 2>&1
cp analysis/tolerance_frame_p37/curvula_* "$W/p37/"
for f in analysis/tolerance_frame/*.tsv; do
  if cmp -s "$f" "$W/p55/$(basename "$f")"; then echo "identical $(basename "$f")"; else echo "DIFFERS $(basename "$f")"; fi
done
