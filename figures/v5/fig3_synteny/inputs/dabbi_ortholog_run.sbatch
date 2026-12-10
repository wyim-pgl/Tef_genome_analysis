#!/bin/bash
#SBATCH -J figS7_dabbi_cur
#SBATCH -p cpu-s2-core-0
#SBATCH -A cpu-s2-pgl-0
#SBATCH -c 16
#SBATCH --mem=48G
#SBATCH -o /data/gpfs/home/wyim/scratch/data/Teff/figS7_dabbi_curated/run_%j.out
# MCScan Dabbi vs CURATED hap1 (subgA, subgB separately; same settings as the outgroup and archived Dabbi runs)
cd /data/gpfs/home/wyim/scratch/data/Teff/figS7_dabbi_curated
ENV=/data/gpfs/assoc/pgl/bin/conda/conda_envs/jcvi
export PATH=$ENV/bin:$PATH
for SG in A B; do
  $ENV/bin/python -m jcvi.compara.catalog ortholog subg$SG dabbi --no_strip_names --cpus=16 > ortholog_$SG.log 2>&1 || { echo FAIL $SG; exit 1; }
done
$ENV/bin/python -c "import jcvi; print(jcvi.__version__)" > jcvi_version.txt
sha256sum subgA.dabbi.anchors subgB.dabbi.anchors subgA.dabbi.lifted.anchors subgB.dabbi.lifted.anchors > anchors_sha256.tsv
echo COMPLETE > status.txt
