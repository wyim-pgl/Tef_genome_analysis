#!/bin/bash
# OMArk on four proteomes (teff hap1, hap2, Dabbi, E. curvula) and BUSCO 5.8.3
# on E. curvula (genome and protein mode), with the settings of the existing
# teff BUSCO runs (claims A6, A7). Run on pronghorn:
#   bash scripts/omark_curvula/run_omark_busco.sh prep
#   sbatch ... (printed by prep)
# Environments follow the lab wiki (guide/installs.md "OMArk 2.1.2 + OMAmer"):
# omark-0.4.1 (OMArk 0.4.1, OMAmer 2.1.2), not the shared omark 0.3.1 env.
set -euo pipefail

T=/data/gpfs/assoc/pgl/data/Teff
W=$T/omark_curvula_20261106
OMARK_BIN=/data/gpfs/assoc/pgl/bin/conda/conda_envs/omark-0.4.1/bin
BUSCO_BIN=/data/gpfs/assoc/pgl/bin/conda/conda_envs/busco5/bin
DB=/data/gpfs/assoc/pgl/data/Btournefortii/Viridiplantae.h5
LINEAGE=$T/busco_haps/busco_downloads/lineages/poales_odb10
TAGS=(hap1 hap2 dabbi ecurvula)

prep () {
    mkdir -p $W/inputs $W/logs
    [ -e $W/inputs/manifest.sha256 ] && { echo "inputs exist; refusing to overwrite" >&2; exit 1; }
    # teff: the same peptide files that gave the protein-mode BUSCO in claim A7
    cp $T/busco_haps/hap1.pep $W/inputs/hap1.pep
    cp $T/busco_haps/hap2.pep $W/inputs/hap2.pep
    awk '/^>/ {print $1; next} {print}' $T/genome_comparison_20260924/dabbi.pep > $W/inputs/dabbi.pep
    # E. curvula CERZOS_E.curvula1.0: PLAZA Monocots 5.0 one protein per gene; Ensembl genome
    zcat $T/outgroups_plaza_monocots05/ecu/proteome.selected_transcript.ecu.fasta.gz \
        | awk '/^>/ {print $1; next} {gsub(/\*/, ""); print}' > $W/inputs/ecurvula.pep
    zcat $T/ref_ecurv/Eragrostis_curvula.CERZOS_E.curvula1.0.dna.toplevel.fa.gz > $W/inputs/ecurvula_genome.fa
    sha256sum $T/busco_haps/hap1.pep $T/busco_haps/hap2.pep \
        $T/genome_comparison_20260924/dabbi.pep \
        $T/outgroups_plaza_monocots05/ecu/proteome.selected_transcript.ecu.fasta.gz \
        $T/ref_ecurv/Eragrostis_curvula.CERZOS_E.curvula1.0.dna.toplevel.fa.gz \
        $DB $W/inputs/* > $W/inputs/manifest.sha256
    for f in $W/inputs/*.pep; do
        n=$(grep -c '>' $f); u=$(grep '>' $f | sort -u | wc -l)
        [ "$n" -eq "$u" ] || { echo "duplicate IDs in $f" >&2; exit 1; }
        echo "$(basename $f) $n proteins"
    done | tee $W/inputs/counts.txt
    cp "$0" $W/run_omark_busco.sh
    echo "sbatch --account=cpu-s2-pgl-0 --partition=cpu-s2-core-0 --cpus-per-task=8 --mem=64g -J omark_teff -o $W/logs/omark_%j.out $W/run_omark_busco.sh omark"
    echo "sbatch --account=cpu-s2-pgl-0 --partition=cpu-s2-core-0 --cpus-per-task=8 --mem=32g -J busco_ecurv --array=0-1 -o $W/logs/busco_%A_%a.out $W/run_omark_busco.sh busco"
}

omark_all () {
    export PATH=$OMARK_BIN:$PATH
    omark --version 2>&1 | tail -1 || true
    omamer --version
    mkdir -p $W/omark
    for t in "${TAGS[@]}"; do
        [ -e $W/omark/$t.omamer ] || omamer search -d $DB -q $W/inputs/$t.pep -o $W/omark/$t.omamer -t 8
    done
    # sequential: omark instances share the ete3 taxa.sqlite
    for t in "${TAGS[@]}"; do
        [ -e $W/omark/$t.omark/$t.sum ] || omark -f $W/omark/$t.omamer -d $DB -o $W/omark/$t.omark
        echo "=== $t ==="; cat $W/omark/$t.omark/$t.sum
    done
    echo "OMARK_ALL_DONE"
}

busco_ecurv () {
    export PATH=$BUSCO_BIN:$PATH
    unset BUSCO_CONFIG_FILE
    busco --version
    mkdir -p $W/busco
    if [ "${SLURM_ARRAY_TASK_ID}" = 0 ]; then
        busco -i $W/inputs/ecurvula_genome.fa -o ecurvula_genome --mode genome --metaeuk --offline \
            --datasets_version odb10 --lineage_dataset $LINEAGE --cpu 8 --skip_bbtools \
            --opt-out-run-stats --out_path $W/busco
    else
        busco -i $W/inputs/ecurvula.pep -o ecurvula_protein --mode proteins --offline \
            --datasets_version odb10 --lineage_dataset $LINEAGE --cpu 8 \
            --opt-out-run-stats --out_path $W/busco
    fi
    echo "BUSCO_DONE"
}

case "${1:-}" in
    prep) prep ;;
    omark) omark_all ;;
    busco) busco_ecurv ;;
    *) echo "usage: $0 prep|omark|busco" >&2; exit 2 ;;
esac
