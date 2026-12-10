#!/bin/bash
#SBATCH --job-name=p37cur_hmm
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --partition=cpu-s2-core-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --output=logs/hmm_%j.out
# Prespecified drought-family panel (PLAN.md Q2): Pfam HMMs (InterPro API) searched with
# hmmsearch --cut_ga against the one-protein-per-gene OrthoFinder proteomes
# (own hap1 A/B, Dabbi A/B, curvula). HMMs are downloaded on the login node by the caller
# (hmm/*.hmm.gz) because compute nodes may lack internet.
set -euo pipefail
T=$HOME/scratch/data/Teff
W=$T/p37_curvula_genes_20261027
P=$T/gene_families_20261003/proteomes
export PATH=$HOME/scratch/bin/conda/conda_envs/busco5/bin:$PATH
cd "$W"; mkdir -p hmm_out logs
zcat hmm/PF*.hmm.gz > hmm/panel.hmm
grep -c '^NAME' hmm/panel.hmm
hmmsearch -h | sed -n 2p
for sp in EtefOwnA EtefOwnB EtefDabbiA EtefDabbiB ecu; do
  hmmsearch --cpu 8 --cut_ga --noali --domtblout hmm_out/$sp.domtbl -o /dev/null hmm/panel.hmm $P/$sp.fa
done
sha256sum hmm/PF*.hmm.gz $P/EtefOwnA.fa $P/EtefOwnB.fa $P/EtefDabbiA.fa $P/EtefDabbiB.fa $P/ecu.fa > hmm_out/inputs.sha256
echo DONE
