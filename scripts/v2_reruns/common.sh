# Shared paths for the v2 reruns (sourced by every job script). v1 outputs are never written.
T=$HOME/scratch/data/Teff
R=$T/v2_reruns_20261004                      # all v2 outputs live under here
V2=$T/assembly_v2                            # curated assembly v2 (read-only)
H1V2=$V2/hap1/PI494237_hap1.v2.fa            # seqids: Teff1H1A ... (no HAP1_ prefix!) + un1h*
H2V2=$V2/hap2/PI494237_hap2.v2.fa
LIFT1=$V2/hap1/lift                          # HAP1.v2.bed (Teff1H1A), HAP1.v2.gtf (HAP1_Teff1H1A!)
P=/data/gpfs/assoc/pgl/bin/conda/conda_envs
# Q19.4: v2 FASTA ids carry no HAP1_ prefix, the v2 GTF does, v1 HAP1.fa does. Always check.
