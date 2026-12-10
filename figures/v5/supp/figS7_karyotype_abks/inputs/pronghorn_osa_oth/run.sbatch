#!/bin/bash
#SBATCH -J figS7_osa_oth
#SBATCH -p cpu-s2-core-0
#SBATCH -A cpu-s2-pgl-0
#SBATCH -c 16
#SBATCH --mem=32G
#SBATCH -o /data/gpfs/home/wyim/scratch/data/Teff/figS7_osa_oth/run_%j.out
cd /data/gpfs/home/wyim/scratch/data/Teff/figS7_osa_oth
PY=/data/gpfs/assoc/pgl/bin/conda/conda_envs/jcvi/bin/python
export PATH=/data/gpfs/assoc/pgl/bin/conda/conda_envs/jcvi/bin:$PATH
$PY -m jcvi.compara.catalog ortholog osa oth --no_strip_names --cpus=16 > catalog.log 2>&1 || { echo FAIL; exit 1; }
sha256sum osa.oth.anchors osa.oth.lifted.anchors > anchors_sha256.tsv
echo COMPLETE > status.txt
