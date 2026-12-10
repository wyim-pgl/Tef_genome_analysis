#!/bin/bash
# Usage (login node): bash submit_gs_v2_2.sh <scripts_dir>
set -euo pipefail
source "$1/common.sh"
GW=$W/genome_structure_v2_2; test ! -e "$GW"; mkdir -p "$GW/scripts"
cp $T/v2_reruns_20261004/genome_structure_v2/scripts/{02_struct.sh,03_lai.sh,04_pangenome_params.sh,05_lai_mono.sh,fasta_tools.py,common.sh} "$GW/scripts/"
cp "$1/gs_prep_v2_2.sh" "$GW/scripts/"
cd $W/logs
j() { sbatch --parsable "$@"; }
p=$(j $GW/scripts/gs_prep_v2_2.sh $1 $GW)
s=$(j -d afterok:$p $GW/scripts/02_struct.sh $GW h2)
g=$(j -d afterok:$s $GW/scripts/04_pangenome_params.sh $GW h2)
l=$(j -d afterok:$p $GW/scripts/03_lai.sh $GW h2)
m=$(j -d afterany:$l $GW/scripts/05_lai_mono.sh $GW h2)
echo "gs_prep=$p struct_h2=$s pg_h2=$g lai_h2=$l laimono_h2=$m" | tee $GW/submitted.txt
