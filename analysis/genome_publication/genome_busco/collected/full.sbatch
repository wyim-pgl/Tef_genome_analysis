#!/bin/bash
set -euo pipefail
export PATH=/data/gpfs/assoc/pgl/bin/conda/conda_envs/busco5/bin:$PATH
unset BUSCO_CONFIG_FILE
cd /data/gpfs/home/wyim/scratch/data/Teff/genome_publication_20260925/genome_busco/run_20260925T175731Z
names=(own_hap1_full Dabbi_full)
name=${names[$SLURM_ARRAY_TASK_ID]}
busco -i /data/gpfs/home/wyim/scratch/data/Teff/genome_publication_20260925/genome_busco/run_20260925T175731Z/inputs/${name}.fa -o $name --mode genome --metaeuk --offline --datasets_version odb10 --lineage_dataset /data/gpfs/home/wyim/scratch/data/Teff/busco_haps/busco_downloads/lineages/poales_odb10 --cpu 8 --skip_bbtools --opt-out-run-stats --out_path /data/gpfs/home/wyim/scratch/data/Teff/genome_publication_20260925/genome_busco/run_20260925T175731Z
python /data/gpfs/home/wyim/scratch/data/Teff/genome_publication_20260925/genome_busco/run_20260925T175731Z/genome_busco_run.py validate /data/gpfs/home/wyim/scratch/data/Teff/genome_publication_20260925/genome_busco/run_20260925T175731Z/$name
