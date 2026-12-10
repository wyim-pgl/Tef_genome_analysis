#!/usr/bin/env python3
"""Descriptive chromosome-gene architecture; no harmonized reannotation claim."""
import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path
import statistics
from urllib.parse import unquote
from assembly_stats import classify, fingerprint, text_open


def union_bp(intervals):
    total, left, right = 0, None, None
    for start, end in sorted(set(intervals)):
        if not 0 <= start < end:
            raise ValueError('Invalid half-open interval')
        if left is None:
            left, right = start, end
        elif start <= right:
            right = max(right, end)
        else:
            total += right-left
            left, right = start, end
    return total+(right-left if left is not None else 0)


def profile(path, kind):
    genes, tx, features = {}, {}, defaultdict(lambda: defaultdict(list))
    with text_open(path) as handle:
        for line in handle:
            if line.startswith('##FASTA'):
                break
            if not line.strip() or line.startswith('#'):
                continue
            f = line.rstrip().split('\t')
            if len(f) != 9:
                raise ValueError('GFF must have nine fields')
            assembly, chrom, _ = classify(f[0], kind)
            if not chrom or f[2] not in ['gene','mRNA','exon','CDS']:
                continue
            start, end = int(f[3])-1, int(f[4])
            if not 0 <= start < end:
                raise ValueError('Invalid GFF coordinates')
            attrs = dict(x.split('=',1) for x in f[8].split(';') if '=' in x)
            attrs = {k: unquote(v) for k,v in attrs.items()}
            if f[2] == 'gene':
                ident = attrs['ID']
                if ident in genes:
                    raise ValueError('Duplicate gene ID')
                genes[ident] = dict(assembly=assembly, chromosome=chrom, seqid=f[0],
                                   start=start, end=end, strand=f[6], source=f[1])
            elif f[2] == 'mRNA':
                ident = attrs['ID']
                if ident in tx or ',' in attrs['Parent']:
                    raise ValueError('Duplicate or multiple-parent transcript')
                tx[ident] = dict(parent=attrs['Parent'], seqid=f[0], start=start, end=end, strand=f[6])
            else:
                for parent in attrs['Parent'].split(','):
                    features[parent][f[2]].append((f[0],start,end,f[6]))
    by_gene = defaultdict(list)
    for ident, rec in tx.items():
        if rec['parent'] not in genes:
            raise ValueError('Transcript has unknown parent')
        gene = genes[rec['parent']]
        if not (rec['seqid']==gene['seqid'] and rec['strand']==gene['strand']
                and gene['start']<=rec['start']<rec['end']<=gene['end']):
            raise ValueError('Transcript outside parent gene')
        by_gene[rec['parent']].append(ident)
    for ident, groups in features.items():
        if ident not in tx:
            raise ValueError('Exon/CDS has unknown transcript')
        rec = tx[ident]
        for records in groups.values():
            for seqid,start,end,strand in records:
                if not (seqid==rec['seqid'] and strand==rec['strand'] and rec['start']<=start<end<=rec['end']):
                    raise ValueError('Exon/CDS outside transcript')
    def intervals(ident, typ):
        return [(r[1],r[2]) for r in features[ident][typ]]
    rows = []
    for ident, gene in genes.items():
        choices = by_gene[ident]
        rep = min(choices, key=lambda t: (-union_bp(intervals(t,'CDS')),
                       -union_bp(intervals(t,'exon')),t)) if choices else ''
        cds, exons = intervals(rep,'CDS'), intervals(rep,'exon')
        rows.append(dict(assembly=gene['assembly'], chromosome=gene['chromosome'],
            gene=ident.removeprefix('gene:') if hasattr(ident,'removeprefix') else ident.replace('gene:','',1),
            gene_bp=gene['end']-gene['start'], n_transcripts=len(choices), representative=rep,
            exon_count=len(set(exons)), exon_union_bp=union_bp(exons),
            cds_segments=len(set(cds)), cds_bp=union_bp(cds), source=gene['source'],
            overlapping_CDS_bp=sum(b-a for a,b in set(cds))-union_bp(cds)))
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--own-gff', type=Path, required=True)
    p.add_argument('--dabbi-gff', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args()
    rows = profile(a.own_gff,'own')+profile(a.dabbi_gff,'dabbi')
    a.out.mkdir(parents=True,exist_ok=True)
    summaries=[]
    for assembly in ['Dabbi','PI494237_hap1','PI494237_hap2']:
        r=[x for x in rows if x['assembly']==assembly]
        coding=[x for x in r if x['cds_bp']>0]
        if not r or not coding:
            raise ValueError('Expected nonempty assembly and coding-gene sets')
        summaries.append(dict(assembly=assembly,genes=len(r),coding_genes=len(coding),
            genes_without_CDS=len(r)-len(coding),multi_transcript_genes=sum(x['n_transcripts']>1 for x in r),
            median_gene_bp=statistics.median(x['gene_bp'] for x in r),
            median_representative_CDS_bp=statistics.median(x['cds_bp'] for x in coding),
            median_representative_exons=statistics.median(x['exon_count'] for x in coding),
            single_exon_coding_genes=sum(x['exon_count']==1 for x in coding),
            genes_with_overlapping_CDS=sum(x['overlapping_CDS_bp']>0 for x in r)))
    for name, data in [('gene_architecture.tsv',rows),('summary.tsv',summaries)]:
        with (a.out/name).open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(data[0]),delimiter='\t');w.writeheader();w.writerows(data)
    (a.out/'metadata.json').write_text(json.dumps(dict(inputs={'own':fingerprint(a.own_gff),'dabbi':fingerprint(a.dabbi_gff)},
       scope='Chromosome-only gene/mRNA/CDS/exon annotations; haplotypes separate',
       selection='Longest union CDS span, then longest union exon span, then lexicographic transcript ID; not necessarily longest peptide used by homology analysis',
       definitions='1-based inclusive GFF converted to half-open. CDS_bp includes annotated CDS spans, not translated protein length. Median CDS/exons excludes zero-CDS genes. Exon count deduplicates exact intervals.',
       interpretation='Annotation architecture, not biological gene gain/loss or reannotation under a common pipeline'),indent=2)+'\n')
    print(json.dumps(summaries,indent=2))


if __name__=='__main__':
    main()
