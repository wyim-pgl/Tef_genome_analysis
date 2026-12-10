# Shared paths for the assembly freeze checks (sourced by every job). v1 and v2 files are read-only;
# any new assembly version is written under $W/v2_1 (never over assembly_v2 or ref/).
T=$HOME/scratch/data/Teff
W=$T/assembly_freeze_20261004
V2=$T/assembly_v2
EP=$T/end_placement_20261003
P=/data/gpfs/assoc/pgl/bin/conda/conda_envs
MM=$P/ragtag/bin/minimap2          # 2.31 (end_placement)
SAM=$P/wasp/bin/samtools           # 1.18
PY=$P/wasp/bin/python3
H1V2=$V2/hap1/PI494237_hap1.v2.fa  # seqids Teff1H1A ... (no HAP1_ prefix)
H2V2=$V2/hap2/PI494237_hap2.v2.fa
DB=$EP/segaln/db.fa                # Dabbi toplevel (end_placement copy)
