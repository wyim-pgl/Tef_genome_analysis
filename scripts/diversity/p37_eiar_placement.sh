#!/bin/bash
#SBATCH --job-name=teff_p37_eiar_pca
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=%x_%j.out
# Place PI-494237 (P37) in the EIAR 220-accession tef diversity panel (Jones et al. 2025, Commun Biol 8,
# 10.1038/s42003-025-08206-5; VCF Zenodo 10.5281/zenodo.13837318, Dabbi "Et_pseudomolecules" coordinates,
# contig names 1A..10B). Procedure mirrors the 2026 pangenome preprint (Methods "Global tef diversity"):
# long reads -> minimap2 (map-hifi) to Dabbi -> bcftools mpileup/call restricted to the panel's SNP sites ->
# merge -> PCA. Output is a descriptive placement (nearest accessions, PC coordinates), not an identity claim.
set -uo pipefail
W=$HOME/scratch/data/Teff/diversity_p37_eiar
REF=$HOME/scratch/data/Teff/genome_comparison_remaining_20260924/inputs/Dabbi.chr.fa
HIFI=$HOME/scratch/data/Teff/qv_hifi_k21_20260924/reads/m64047_210613_103336.ccs.fastq.gz
WP=/data/gpfs/assoc/pgl/bin/conda/conda_envs/wasp/bin
RP=/data/gpfs/assoc/pgl/bin/conda/conda_envs/reseq_bch709/bin
export PATH=$WP:$RP:$PATH
mkdir -p $W; cd $W
for f in $REF $HIFI; do [ -s $f ] || { echo "missing $f"; exit 1; }; done
: > provenance.txt
sha256sum $REF $HIFI >> provenance.txt
minimap2 --version >> provenance.txt; bcftools --version | head -1 >> provenance.txt; plink --version 2>/dev/null | head -1 >> provenance.txt

# 1. panel VCF (md5 from Zenodo API, recorded 2026-10-01)
VCF=EIAR_filtered.vcf.gz; MD5=844accbbd5aab79b3e03fc89a832ac5f
if [ ! -s $VCF ] || [ "$(md5sum $VCF | cut -d' ' -f1)" != "$MD5" ]; then
  wget -q --tries=5 -O $VCF "https://zenodo.org/api/records/15255124/files/EIAR_filtered.vcf.gz/content" || { echo "VCF download failed"; exit 1; }
  [ "$(md5sum $VCF | cut -d' ' -f1)" = "$MD5" ] || { echo "VCF md5 mismatch"; exit 1; }
fi
echo "EIAR_filtered.vcf.gz md5 $MD5 verified" >> provenance.txt
# bgzip check: tabix needs BGZF; re-compress if plain gzip
if ! tabix -p vcf $VCF 2>/dev/null; then zcat $VCF | bgzip -@ 8 -c > panel.vcf.gz && tabix -p vcf panel.vcf.gz && VCF=panel.vcf.gz; fi
bcftools view -H $VCF | wc -l > panel.n_sites.txt; bcftools query -l $VCF | wc -l > panel.n_samples.txt
# contig sanity: panel contig lengths must equal the Dabbi FASTA we map to
samtools faidx $REF
bcftools view -h $VCF | grep '^##contig' | sed 's/.*ID=\([^,]*\),length=\([0-9]*\).*/\1\t\2/' | sort > panel.contigs
cut -f1,2 $REF.fai | sort > ref.contigs
if ! diff -q panel.contigs ref.contigs >/dev/null; then echo "CONTIG LENGTH MISMATCH panel vs Dabbi.chr.fa"; diff panel.contigs ref.contigs | head; exit 1; fi
echo "panel contigs identical to Dabbi.chr.fa (20 chromosomes)" >> provenance.txt

# 2. map P37 HiFi to Dabbi
if [ ! -s p37.dabbi.bam ]; then
  minimap2 -t 16 -ax map-hifi --secondary=no $REF $HIFI 2> minimap2.log | samtools sort -@ 4 -m 2G -o p37.dabbi.bam - && samtools index p37.dabbi.bam
fi
samtools flagstat p37.dabbi.bam > p37.dabbi.flagstat
samtools depth -a p37.dabbi.bam | awk '{s+=$3; n++} END{printf "mean_depth\t%.3f\tbases\t%d\n", s/n, n}' > p37.dabbi.depth.txt

# 3. genotype P37 at the panel's sites only (same-site genotyping, as in the pangenome preprint)
# bcftools call -C alleles needs a 3-column targets file: CHROM, POS, "REF,ALT" (verified 2026-10-02 on 1A:1-200000;
# the 4-column CHROM POS REF ALT layout yields zero records silently -> quarantine Q17.3).
bcftools query -f '%CHROM\t%POS\t%REF,%ALT\n' $VCF | bgzip -c > panel.sites.tsv.gz && tabix -s1 -b2 -e2 panel.sites.tsv.gz
bcftools mpileup -f $REF -T panel.sites.tsv.gz -q 20 -Q 10 -a AD,DP --threads 8 p37.dabbi.bam 2> mpileup.log \
  | bcftools call -m -C alleles -T panel.sites.tsv.gz -Oz -o p37.sites.vcf.gz --threads 8 || { echo "call failed"; exit 1; }
tabix -p vcf p37.sites.vcf.gz
bcftools reheader -s <(echo PI494237_P37) p37.sites.vcf.gz -o p37.named.vcf.gz && tabix -p vcf p37.named.vcf.gz
bcftools view -H p37.named.vcf.gz | wc -l > p37.n_called.txt
bcftools query -f '[%GT]\n' p37.named.vcf.gz | sort | uniq -c > p37.gt_counts.txt
[ "$(cat p37.n_called.txt)" -gt 100000 ] || { echo "P37 genotyping produced $(cat p37.n_called.txt) records; expected ~$(cat panel.n_sites.txt)"; exit 1; }

# 4. merge: bcftools merge leaves P37's ref-only records (ALT '.') unmerged (quarantine Q17.4), so join the
#    P37 genotype onto each panel record by position in Python: 0/0 kept; 0/1 and 1/1 kept only when P37's ALT equals the
#    panel ALT; anything else (other ALT, multi-allelic, missing) becomes ./. and is counted.
python - "$VCF" <<'PY'
import gzip, collections, sys
panel=sys.argv[1]; p37="p37.named.vcf.gz"
gt={}
for line in gzip.open(p37,"rt"):
    if line.startswith("#"): continue
    c=line.rstrip("\n").split("\t"); g=c[9].split(":")[0]
    gt[(c[0],int(c[1]))]=(c[3],c[4],g)
stats=collections.Counter(); out=gzip.open("merged.vcf.gz","wt")
for line in gzip.open(panel,"rt"):
    if line.startswith("##"): out.write(line); continue
    c=line.rstrip("\n").split("\t")
    if line.startswith("#CHROM"): out.write("\t".join(c+["PI494237_P37"])+"\n"); continue
    key=(c[0],int(c[1])); fmt=c[8].split(":"); nfmt=len(fmt)
    rec=gt.get(key); call="./."
    if rec is None: stats["absent_in_p37"]+=1
    else:
        ref,alt,g=rec
        if ref!=c[3]: stats["ref_mismatch"]+=1
        elif g in ("0/0","0|0"): call="0/0"; stats["homref"]+=1
        elif g in ("0/1","0|1","1/0","1|0") and alt.split(",")[0]==c[4]: call="0/1"; stats["het"]+=1
        elif g in ("1/1","1|1") and alt.split(",")[0]==c[4]: call="1/1"; stats["homalt"]+=1
        elif g.replace("|","/") in ("./.","."): stats["missing"]+=1
        else: stats["alt_mismatch_or_multiallelic"]+=1
    out.write("\t".join(c+[call+":."*(nfmt-1)])+"\n")
out.close()
tot=sum(stats.values()); print("merge stats:",dict(stats),"total",tot)
open("merge_stats.txt","w").write("\n".join(f"{k}\t{v}" for k,v in stats.items())+f"\ntotal\t{tot}\n")
assert stats["homref"]+stats["het"]+stats["homalt"]>0.8*tot, "P37 genotypes cover <80% of panel sites"
PY
tabix -f -p vcf merged.vcf.gz 2>/dev/null || { zcat merged.vcf.gz | bgzip -c > merged.bgz.vcf.gz && mv merged.bgz.vcf.gz merged.vcf.gz && tabix -p vcf merged.vcf.gz; }
bcftools view -H merged.vcf.gz | wc -l > merged.n_sites.txt
[ "$(cat merged.n_sites.txt)" -eq "$(cat panel.n_sites.txt)" ] || { echo "merged site count differs from panel"; exit 1; }
plink --vcf merged.vcf.gz --allow-extra-chr --double-id --set-missing-var-ids @:# --vcf-half-call m --make-bed --out merged 2>&1 | tail -3
plink --bfile merged --allow-extra-chr --geno 0.2 --mind 0.5 --maf 0.01 --make-bed --out merged.qc 2>&1 | tail -3
plink --bfile merged.qc --allow-extra-chr --pca 10 --out pca 2>&1 | tail -2
plink --bfile merged.qc --allow-extra-chr --distance square 1-ibs flat-missing --out ibs 2>&1 | tail -2
# nearest panel samples to P37 by IBS distance
python - <<'PY'
import numpy as np
ids=[l.split()[1] for l in open('ibs.mdist.id')]
m=np.loadtxt('ibs.mdist')
i=ids.index('PI494237_P37'); d=m[i]
order=np.argsort(d)
with open('p37_nearest_by_1-IBS.tsv','w') as f:
    f.write('sample\tdistance_1_minus_IBS\n')
    for j in order[:20]:
        if ids[j]!='PI494237_P37': f.write(f'{ids[j]}\t{d[j]:.5f}\n')
print('P37 nearest:', [(ids[j], round(d[j],4)) for j in order[1:6]])
print('P37 median distance to panel:', round(float(np.median(np.delete(d,i))),4), 'panel pairwise median:', round(float(np.median(m[np.triu_indices(len(ids),1)])),4))
PY
for f in pca.eigenvec pca.eigenval ibs.mdist p37.named.vcf.gz merged.qc.bim p37_nearest_by_1-IBS.tsv; do [ -s $f ] || { echo "missing output $f"; exit 1; }; done
sha256sum pca.eigenvec pca.eigenval ibs.mdist p37.named.vcf.gz merged.qc.bim p37_nearest_by_1-IBS.tsv > outputs.sha256
touch PLACEMENT_COMPLETE; date -u
