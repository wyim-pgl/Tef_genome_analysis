#!/bin/bash
# Matched TE comparison of four Eragrostis assemblies (design agreed with Codex
# 2026-11-06): identical de novo EDTA 2.2.2 per assembly (own-library result =
# sensitivity), then one non-redundant combined library re-masks every assembly
# with identical RepeatMasker settings (primary result). LAI for E. curvula and
# E. nindensis uses the LTRharvest/LTR_FINDER/LTR_retriever settings of
# scripts/genome_structure/03_lai.sh (teff hap1 v2 and Dabbi LAI already exist).
# EDTA usage follows the lab wiki (guide/installs.md, EDTA 2.2.2): --cleanenv,
# sequence IDs <= 13 characters.
#   bash te_compare.sh prep      (login node; writes inputs + prints sbatch lines)
#   te_compare.sh edta|combine|mask|maskown|lai|laistd   (via sbatch)
set -euo pipefail

T=/data/gpfs/assoc/pgl/data/Teff
W=$T/te_compare_20261106
S=/data/gpfs/home/wyim/scratch/singularity/EDTA.sif
X="singularity exec --cleanenv --bind /data $S"
G=(h1 db ec en)          # hap1 v2, Dabbi, E. curvula, E. nindensis
SBATCH="sbatch --parsable --account=cpu-s2-pgl-0 --partition=cpu-s2-core-0"

rename_fa () {   # $1 in (fa or fa.gz)  $2 prefix  $3 out.fa ; writes $3.idmap.tsv
    local cat=cat; [[ $1 == *.gz ]] && cat=zcat
    $cat "$1" | awk -v p="$2" -v map="$3.idmap.tsv" '
        BEGIN {print "short_id\toriginal_id" > map}
        /^>/ {n++; id=sprintf("%s_%06d", p, n); split(substr($0,2), a, " ");
              print id "\t" a[1] >> map; print ">" id; next}
        {print toupper($0)}' > "$3"
}

prep () {
    mkdir -p $W/inputs $W/logs
    [ -e $W/inputs/manifest.sha256 ] && { echo "inputs exist; refusing to overwrite" >&2; exit 1; }
    local NIN=$W/download/GCA_012490785.1_MSU_Enin_2.1_genomic.fna.gz
    (cd $W/download && grep genomic.fna.gz md5checksums.txt | sed 's#\./##' | md5sum -c -)
    rename_fa $T/assembly_v2/hap1/PI494237_hap1.v2.fa h1 $W/inputs/h1.fa
    rename_fa $T/genome_publication_20260925/genome_busco/run_20260925T175731Z/inputs/Dabbi_full.fa db $W/inputs/db.fa
    rename_fa $T/ref_ecurv/Eragrostis_curvula.CERZOS_E.curvula1.0.dna.toplevel.fa.gz ec $W/inputs/ec.fa
    rename_fa $NIN en $W/inputs/en.fa
    # one pooled CDS set for every assembly, from species outside the comparison
    zcat $T/outgroups_plaza_monocots05/sbi/cds.selected_transcript.sbi.fasta.gz \
         $T/outgroups_plaza_monocots05/osa/cds.selected_transcript.osa.fasta.gz \
        | awk '/^>/ {print $1; next} {print toupper($0)}' > $W/inputs/cds_sbi_osa.fa
    sha256sum $T/assembly_v2/hap1/PI494237_hap1.v2.fa \
        $T/genome_publication_20260925/genome_busco/run_20260925T175731Z/inputs/Dabbi_full.fa \
        $T/ref_ecurv/Eragrostis_curvula.CERZOS_E.curvula1.0.dna.toplevel.fa.gz $NIN \
        $T/outgroups_plaza_monocots05/sbi/cds.selected_transcript.sbi.fasta.gz \
        $T/outgroups_plaza_monocots05/osa/cds.selected_transcript.osa.fasta.gz \
        $S $W/inputs/*.fa > $W/inputs/manifest.sha256
    for g in "${G[@]}"; do
        awk -v g=$g '/^>/ {n++; next} {L+=length($0); N+=gsub(/N/,"")} END {print g, n" records", L" bp", N" N"}' $W/inputs/$g.fa
    done | tee $W/inputs/stats.txt
    cp "$0" $W/te_compare.sh
    echo "$SBATCH -J te_edta --array=0-3 --cpus-per-task=32 --mem=160g -o $W/logs/edta_%A_%a.out $W/te_compare.sh edta"
    echo "$SBATCH -J te_lai --array=2-3 --cpus-per-task=32 --mem=96g -o $W/logs/lai_%A_%a.out $W/te_compare.sh lai"
    echo "then: $SBATCH -J te_comb -d afterok:<edta> --cpus-per-task=16 --mem=64g -o $W/logs/comb_%j.out $W/te_compare.sh combine"
    echo "then: $SBATCH -J te_mask -d afterok:<comb> --array=0-3 --cpus-per-task=16 --mem=64g -o $W/logs/mask_%A_%a.out $W/te_compare.sh mask"
}

edta () {
    local g=${G[$SLURM_ARRAY_TASK_ID]}
    mkdir -p $W/edta/$g && cd $W/edta/$g
    ln -sf $W/inputs/$g.fa $g.fa
    $X EDTA.pl --genome $g.fa --species others --step all --sensitive 1 --anno 1 \
        --cds $W/inputs/cds_sbi_osa.fa --threads 32 --overwrite 0
    test -s $g.fa.mod.EDTA.TElib.fa && test -s $g.fa.mod.EDTA.TEanno.sum
    echo EDTA_DONE
}

combine () {
    mkdir -p $W/combined && cd $W/combined
    for g in "${G[@]}"; do
        awk -v g=$g '/^>/ {sub(/^>/, ">" g "|"); print; next} {print}' $W/edta/$g/$g.fa.mod.EDTA.TElib.fa
    done > all_libs.fa
    # 80-80-80 rule (Wicker et al. 2007): >=80% identity over >=80% of the shorter sequence
    $X cd-hit-est -i all_libs.fa -o combined.TElib.fa -c 0.8 -aS 0.8 -G 0 -n 5 -g 1 -d 0 -M 0 -T 16
    grep -c '>' all_libs.fa combined.TElib.fa
    echo COMBINE_DONE
}

mask () {
    local g=${G[$SLURM_ARRAY_TASK_ID]}
    mkdir -p $W/mask/$g && cd $W/mask/$g
    ln -sf $W/inputs/$g.fa $g.fa
    # settings of the earlier common-library comparison (analysis/genome_comparison/repeats)
    $X RepeatMasker -e rmblast -pa 4 -lib $W/combined/combined.TElib.fa -cutoff 225 \
        -frag 60000 -gc 40 -no_is -a -gff -dir . $g.fa
    test -s $g.fa.out && test -s $g.fa.tbl
    echo MASK_DONE
}

# Own-library sensitivity (Codex 2026-11-07): the same RepeatMasker settings and the same summary as `mask`,
# with each assembly's own EDTA library, so the library is the only variable. EDTA's own TEanno.sum mixes
# structural and homology evidence and is not compared with the RepeatMasker coverage.
maskown () {
    local g=${G[$SLURM_ARRAY_TASK_ID]}
    mkdir -p $W/maskown/$g && cd $W/maskown/$g
    ln -sf $W/inputs/$g.fa $g.fa
    $X RepeatMasker -e rmblast -pa 4 -lib $W/edta/$g/$g.fa.mod.EDTA.TElib.fa -cutoff 225 \
        -frag 60000 -gc 40 -no_is -a -gff -dir . $g.fa
    test -s $g.fa.out && test -s $g.fa.tbl
    echo MASKOWN_DONE
}

lai () {
    local g=${G[$SLURM_ARRAY_TASK_ID]}
    mkdir -p $W/lai/$g && cd $W/lai/$g
    cp -f $W/inputs/$g.fa $g.fa
    $X gt suffixerator -db $g.fa -indexname $g -tis -suf -lcp -des -ssp -sds -dna
    $X gt ltrharvest -index $g -minlenltr 100 -maxlenltr 7000 -mintsd 4 -maxtsd 6 \
        -motif TGCA -motifmis 1 -similar 85 -vic 10 -seed 20 -seqids yes > $g.harvest.scn
    $X LTR_FINDER_parallel -seq $g.fa -threads 32 -harvest_out -size 1000000 -time 300
    cat $g.harvest.scn $g.fa.finder.combine.scn > $g.rawLTR.scn
    $X LTR_retriever -genome $g.fa -inharvest $g.rawLTR.scn -threads 32
    cp $g.fa.out.LAI $g.default.LAI
    echo LAI_DONE
}

# Standard-mode LAI (all-versus-all LTR identity) on the whole assembly, for all four assemblies
# (Codex 2026-11-07). LTR_retriever's built-in LAI (*.default.LAI) uses quick identity and is not
# cited (quarantine Q20.2). Same LAI call as scripts/genome_structure/03_lai.sh; its whole_genome
# row is not affected by the window setting. hap1 v2 and Dabbi run the LTR steps on the whole
# assembly here (their existing A15 values cover the 20-chromosome sets only).
laistd () {
    local g=${G[$SLURM_ARRAY_TASK_ID]}
    [ -s $W/lai/$g/$g.fa.pass.list ] || lai
    cd $W/lai/$g
    $X LAI -genome $g.fa -intact $g.fa.pass.list -all $g.fa.out -window 100000000 -step 100000000 -t 32
    mv $g.fa.out.LAI $g.standard.LAI
    echo LAISTD_DONE
}

case "${1:-}" in
    prep|edta|combine|mask|maskown|lai|laistd) "$1" ;;
    *) echo "usage: $0 prep|edta|combine|mask|maskown|lai|laistd" >&2; exit 2 ;;
esac
