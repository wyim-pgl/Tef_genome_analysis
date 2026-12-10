#!/usr/bin/env bash
ROOT=$HOME/scratch/data/Teff/qv_hifi_k21_20260924
export MERQURY=$ROOT/tools/merqury-88f37c0f4dbb073001d194bcc5d5989a0b0527df
export PATH=$ROOT/tools/meryl-1.4.1/bin:$HOME/scratch/bin/miniconda3/envs/r_plot/bin:$HOME/scratch/bin/miniconda3/bin:$HOME/scratch/bin/bedtools2/bin:$HOME/scratch/bin/samtools-1.9:$PATH
export R_LIBS_USER=$ROOT/Rlib
# User startup profiles otherwise replace .libPaths and hide the isolated library.
export R_ENVIRON_USER=/dev/null
export R_PROFILE_USER=/dev/null
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-2}
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
# Prevent upstream optional module load R from replacing the verified R runtime.
unset -f module 2>/dev/null || true
