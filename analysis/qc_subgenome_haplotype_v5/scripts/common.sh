# Shared paths (sourced by every job). Workdir on pronghorn scratch; inputs are read-only.
T=$HOME/scratch/data/Teff
W=$T/qc_subgenome_haplotype_v5_20261123
H1=$T/assembly_v2/hap1/PI494237_hap1.v2.fa                      # sha256 529af794...7223e (merqury assembly.sha256)
H2=$T/assembly_freeze_20261004/v2_2/hap2/PI494237_hap2.v2_2.fa  # sha256 3f023c37...a8fe2
Q=$T/qv_hifi_k21_20260924                                       # Meryl 1.4.1 / Merqury 88f37c0, hifi.k21.meryl
HIFI=$Q/reads/m64047_210613_103336.ccs.fastq.gz                 # sha256 524aaa4d...bccae
CONDA=/data/gpfs/assoc/pgl/bin/conda/conda_envs
WASP=$CONDA/wasp/bin                                            # minimap2 2.22-r1101, samtools 1.18, seqkit
MOSDEPTH=$HOME/scratch/bin/miniconda3/envs/jcvi/bin/mosdepth    # 0.2.9
