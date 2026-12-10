set -euo pipefail
W=~/scratch/data/Teff/clock; cd $W
DM=/data/gpfs/assoc/pgl/bin/conda/conda_envs/busco5/bin/diamond
SK=/data/gpfs/assoc/pgl/bin/conda/conda_envs/wasp/bin/seqkit
# query panel, fixed before looking at any expression (independent of the 1,423 set)
# tag = expected peak phase: M = dawn/morning, D = midday, E = evening
cat > panel.tsv <<'P'
P92973	At_CCA1	M
Q6R0H1	At_LHY	M
A0A0P0XBU0	Os_CCA1	M
Q689G9	Os_PRR1_TOC1	E
Q9LKL2	At_TOC1	E
Q0D3B6	Os_PRR37	D
Q10N34	Os_PRR73	D
Q689G6	Os_PRR95	D
Q9AWL7	Os_GI	E
Q9SQI2	At_GI	E
O04211	At_ELF4	E
Q9SNB4	At_LUX	E
Q9SNQ6	Os_ELF3	E
O82804	At_ELF3	E
P
for a in APRR5 APRR7 APRR9; do
  acc=$(curl -sS "https://rest.uniprot.org/uniprotkb/search?query=gene_exact:$a+AND+organism_id:3702+AND+reviewed:true&format=tsv&fields=accession&size=1" | tail -n +2)
  ph=D; [ $a = APRR9 ] && ph=M
  printf "%s\tAt_%s\t%s\n" "$acc" "${a#A}" "$ph" >> panel.tsv
done
cat panel.tsv
: > query.fa
while IFS=$'\t' read acc tag ph; do
  curl -sS "https://rest.uniprot.org/uniprotkb/$acc.fasta" | sed "1s/^>.*/>${tag}/" >> query.fa
done < panel.tsv
echo "queries: $(grep -c '>' query.fa)"
# hap1 proteins, primary isoform (.t1), gene id without suffix
[ -s hap1.pep ] || $SK grep -nrp '^Teff1H.*\.t1( |$)' ../ref/teff.pep | $SK replace -p '\.t1.*' -r '' > hap1.pep
echo "hap1 proteins: $(grep -c '>' hap1.pep)"
$DM makedb --in hap1.pep -d hap1 --quiet
$DM blastp -q query.fa -d hap1 -o hits.tsv --quiet --more-sensitive -k 6 -e 1e-10 \
   --outfmt 6 qseqid sseqid pident length qlen slen evalue bitscore
# reverse: teff hits back to the whole query panel -> reciprocal best within the panel
cut -f2 hits.tsv | sort -u > hitids; $SK grep -f hitids hap1.pep > hitseqs.fa
$DM makedb --in query.fa -d panel --quiet
$DM blastp -q hitseqs.fa -d panel -o rev.tsv --quiet --more-sensitive -k 1 --outfmt 6 qseqid sseqid pident bitscore
echo DONE
