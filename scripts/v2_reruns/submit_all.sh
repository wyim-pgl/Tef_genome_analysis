#!/bin/bash
# Run on pronghorn login node: bash submit_all.sh   (positional args only; no --time, no --export)
set -euo pipefail
S=$HOME/scratch/data/Teff/v2_reruns_20261004/scripts
source $S/common.sh
cd $R; mkdir -p logs
GW=$R/genome_structure_v2; mkdir -p $GW/scripts
cp $S/gs/*.sh $S/gs/*.py $S/common.sh $GW/scripts/   # gs/ = scripts/genome_structure/* (v1, unchanged) + gs_prep_v2.sh
j() { sbatch --parsable "$@"; }
prep=$(j $GW/scripts/gs_prep_v2.sh $GW)
ids="gs_prep=$prep"
for A in h1 h2; do
  s=$(j --dependency=afterok:$prep $GW/scripts/02_struct.sh $GW $A); ids="$ids gs_struct_$A=$s"
  p=$(j --dependency=afterok:$s $GW/scripts/04_pangenome_params.sh $GW $A); ids="$ids gs_pg_$A=$p"
  l=$(j --dependency=afterok:$prep $GW/scripts/03_lai.sh $GW $A); ids="$ids gs_lai_$A=$l"
  m=$(j --dependency=afterany:$l $GW/scripts/05_lai_mono.sh $GW $A); ids="$ids gs_laimono_$A=$m"
done
ids="$ids busco=$(j $S/busco_v2.sbatch $S)"
ids="$ids hic_pilot=$(j $S/hic_pilot_v2.sbatch $S)"
ids="$ids hic_lift=$(j $S/hic_lift_v2.sbatch $S)"
ids="$ids dabbi=$(j $S/dabbi_v2.sbatch $S)"
ids="$ids rna_gtf=$(j $S/rna_gtf_v2.sbatch $S)"
ab=$(j $S/jcvi_AB_v2.sbatch $S); ids="$ids jcvi_AB=$ab"
ec=$(j --dependency=afterok:$ab $S/ecurv_mcscan_v2.sh); ids="$ids ecurv_mcscan=$ec"
for SP in AB oth zjn sbi osa; do ids="$ids og_$SP=$(j --dependency=afterok:$ab $S/outgroup_mcscan_v2.sh $SP)"; done
ids="$ids og_ecurv=$(j --dependency=afterok:$ec $S/outgroup_mcscan_v2.sh ecurv)"
ids="$ids depth=$(j --dependency=afterok:$ab $S/run_depth_array_v2.sh)"
echo "$(date -u +%FT%TZ) $ids" | tee -a $R/submitted.txt
