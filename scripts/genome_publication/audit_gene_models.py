#!/usr/bin/env python3
"""Audit supplied genome/GFF/CDS/proteins without changing any source model."""
import argparse
from collections import Counter,defaultdict
import csv
import json
from pathlib import Path
import sys
from urllib.parse import unquote
import Bio
from Bio.Seq import Seq

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'genome_comparison'))
from assembly_stats import fasta_records, fingerprint, classify, text_open


def reconstruct(sequence, parts, strand):
    if strand not in ['+','-']:raise ValueError('Unknown coding strand')
    parts=sorted(parts,key=lambda x:x[0],reverse=(strand=='-'))
    if not parts:return '',0,['no_annotated_CDS']
    issues=[]
    intervals=[(a,b) for a,b,p in parts]
    if len(intervals)!=len(set(intervals)):issues.append('duplicate_CDS_interval')
    ordered=sorted(intervals)
    if any(a<previous_b for (_,previous_b),(a,_) in zip(ordered,ordered[1:])):
        issues.append('overlapping_CDS_intervals')
    first=parts[0][2]
    if first is None:issues.append('missing_CDS_phase');first=0
    cumulative=-first;pieces=[]
    for i,(a,b,p) in enumerate(parts):
        if not 0<=a<b<=len(sequence):raise ValueError('CDS outside FASTA bounds')
        if p not in [0,1,2,None]:raise ValueError('Invalid phase')
        if p is None:issues.append('missing_CDS_phase')
        elif i and p!=(3-cumulative%3)%3:issues.append('phase_chain_disagreement')
        piece=sequence[a:b]
        pieces.append(str(Seq(piece).reverse_complement()) if strand=='-' else piece)
        cumulative+=b-a
    return ''.join(pieces),first,sorted(set(issues))


def splice_exons(sequence, intervals, strand):
    if strand not in ['+','-']:raise ValueError('Unknown transcript strand')
    pieces=[]
    for a,b in sorted(intervals,reverse=(strand=='-')):
        if not 0<=a<b<=len(sequence):raise ValueError('Exon outside FASTA bounds')
        piece=sequence[a:b]
        pieces.append(str(Seq(piece).reverse_complement()) if strand=='-' else piece)
    return ''.join(pieces)


def translate(cds, phase):
    coding=cds[phase:]
    return str(Seq(coding[:len(coding)//3*3]).translate(table=1))


def trim_stop(pep):
    return pep[:-1] if pep.endswith('*') else pep


def supplied(path):
    result={}
    for ident,seq in fasta_records(path):
        if ident in result:raise ValueError('Duplicate sequence ID '+ident)
        result[ident]=seq
    return result


def load_models(path):
    genes,tx,cds,exons={}, {},defaultdict(list),defaultdict(list)
    with text_open(path) as f:
        for n,line in enumerate(f,1):
            if line.startswith('##FASTA'):break
            if not line.strip() or line.startswith('#'):continue
            c=line.rstrip('\r\n').split('\t')
            if len(c)!=9:raise ValueError('GFF columns at line '+str(n))
            if c[2] not in ['gene','mRNA','CDS','exon']:continue
            attrs={k:unquote(v) for k,v in (x.split('=',1) for x in c[8].split(';') if '=' in x)}
            seqid,start,end,strand=c[0],int(c[3])-1,int(c[4]),c[6]
            if not 0<=start<end:raise ValueError('Invalid GFF bounds')
            if c[2]=='gene':
                ident=attrs['ID']
                if ident in genes:raise ValueError('Duplicate gene ID')
                genes[ident]=(seqid,start,end,strand)
            elif c[2]=='mRNA':
                ident,parent=attrs['ID'],attrs['Parent']
                if ident in tx or ',' in parent:raise ValueError('Duplicate/multigene transcript')
                tx[ident]=dict(gene=parent,seqid=seqid,start=start,end=end,strand=strand,
                               integrity=attrs.get('integrity','unspecified'),source=c[1])
            else:
                phase=None if c[2]=='exon' or c[7]=='.' else int(c[7])
                if phase not in [0,1,2,None]:raise ValueError('Invalid CDS phase')
                dest=cds if c[2]=='CDS' else exons
                for parent in attrs['Parent'].split(','):dest[parent].append((seqid,start,end,strand,phase))
    for ident,r in tx.items():
        if r['gene'] not in genes:raise ValueError('Missing gene parent')
        sid,a,b,s=genes[r['gene']]
        if sid!=r['seqid'] or s!=r['strand'] or not a<=r['start']<r['end']<=b:
            raise ValueError('Transcript outside parent gene')
    for features in [cds,exons]:
        for ident,parts in features.items():
            if ident not in tx:raise ValueError('Feature has missing transcript parent')
            r=tx[ident]
            for sid,a,b,s,p in parts:
                if sid!=r['seqid'] or s!=r['strand'] or not r['start']<=a<b<=r['end']:
                    raise ValueError('Feature outside transcript')
    return genes,tx,cds,exons


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ['genome','gff','cds','peptide','out']:p.add_argument('--'+k,type=Path,required=True)
    p.add_argument('--mrna',type=Path)
    a=p.parse_args()
    if a.out.exists():raise ValueError('Use a fresh output directory')
    genes,tx,parts,exons=load_models(a.gff)
    cds_input,pep_input=supplied(a.cds),supplied(a.peptide)
    mrna_input=supplied(a.mrna) if a.mrna else {}
    bychr=defaultdict(list)
    for ident,r in tx.items():bychr[r['seqid']].append(ident)
    rows=[];seen=set()
    for seqid,seq in fasta_records(a.genome):
        if seqid in seen:raise ValueError('Duplicate genome sequence ID')
        seen.add(seqid)
        assembly,chrom,subgenome=classify(seqid,'own')
        for ident in bychr.get(seqid,[]):
            r=tx[ident]
            if r['end']>len(seq):raise ValueError('Transcript outside genome')
            cds,phase,issues=reconstruct(seq,[(x[1],x[2],x[4]) for x in parts[ident]],r['strand'])
            provided=cds_input.get(ident)
            if not cds:cds_status='no_annotated_CDS'
            elif provided is None:cds_status='missing_supplied_CDS'
            elif provided==cds:cds_status='exact_raw'
            elif phase and provided==cds[phase:]:cds_status='exact_after_initial_phase'
            else:cds_status='mismatch'
            product=translate(cds,phase) if cds else ''
            pep=pep_input.get(ident)
            if not cds:pep_status='no_annotated_CDS'
            elif pep is None:pep_status='missing_supplied_peptide'
            elif trim_stop(product)==trim_stop(pep):pep_status='exact_declared_phase'
            elif phase and trim_stop(translate(cds,0))==trim_stop(pep):pep_status='raw_frame_only_match'
            elif any(trim_stop(translate(cds,o))==trim_stop(pep) for o in [0,1,2] if o!=phase):pep_status='undeclared_frame_only_match'
            elif len(trim_stop(product))==len(trim_stop(pep)) and trim_stop(product)[1:]==trim_stop(pep)[1:]:pep_status='first_residue_only_difference'
            else:pep_status='mismatch'
            coding=cds[phase:]
            mrna=splice_exons(seq,[(x[1],x[2]) for x in exons[ident]],r['strand'])
            if not a.mrna:mrna_status='not_assayed'
            elif not mrna:mrna_status='no_annotated_exons'
            elif ident not in mrna_input:mrna_status='missing_supplied_mRNA'
            elif mrna_input[ident]==mrna:mrna_status='exact_spliced_exons'
            else:mrna_status='mismatch'
            rows.append(dict(assembly=assembly,scope='chromosome' if chrom else 'unplaced',seqid=seqid,
                gene=r['gene'],transcript=ident,strand=r['strand'],integrity=r['integrity'],source=r['source'],
                initial_phase=phase,CDS_segments=len(parts[ident]),genomic_CDS_bp=len(cds),
                supplied_CDS_bp=len(provided) if provided is not None else '',
                CDS_match=cds_status,protein_match=pep_status,mRNA_match=mrna_status,
                genomic_mRNA_bp=len(mrna),supplied_mRNA_bp=len(mrna_input[ident]) if ident in mrna_input else '',
                frame_remainder=len(coding)%3,ATG_start=int(coding.startswith('ATG')),
                terminal_stop=int(product.endswith('*')),internal_stops=trim_stop(product).count('*'),
                ambiguous_CDS_bases=sum(x not in 'ACGT' for x in cds),issues=';'.join(issues)))
    if set(bychr)-seen:raise ValueError('Annotated sequence absent from genome')
    assert len(rows)==len(tx)
    summary=[]
    for assembly in ['PI494237_hap1','PI494237_hap2']:
        for scope in ['all','chromosome','unplaced']:
            r=[x for x in rows if x['assembly']==assembly and (scope=='all' or x['scope']==scope)]
            summary.append(dict(assembly=assembly,scope=scope,transcripts=len(r),genes=len({x['gene'] for x in r}),
                CDS_matches=dict(Counter(x['CDS_match'] for x in r)),protein_matches=dict(Counter(x['protein_match'] for x in r)),
                mRNA_matches=dict(Counter(x['mRNA_match'] for x in r)),
                models_with_internal_stops=sum(x['internal_stops']>0 for x in r),
                models_with_ambiguous_CDS=sum(x['ambiguous_CDS_bases']>0 for x in r),
                models_with_phase_or_interval_flags=sum(bool(x['issues']) for x in r),
                issue_counts=dict(Counter(flag for x in r for flag in x['issues'].split(';') if flag)),
                non_ATG_start=sum(not x['ATG_start'] for x in r),no_terminal_stop=sum(not x['terminal_stop'] for x in r),
                incomplete_terminal_codon=sum(x['frame_remainder']>0 for x in r)))
    a.out.mkdir(parents=True)
    fields=list(rows[0])
    for name,data in [('transcript_audit.tsv',rows),('review_flags.tsv',[r for r in rows if r['CDS_match'] not in ['exact_raw','exact_after_initial_phase'] or r['protein_match']!='exact_declared_phase' or r['issues'] or r['internal_stops'] or r['ambiguous_CDS_bases'] or (a.mrna and r['mRNA_match']!='exact_spliced_exons')])]:
        with (a.out/name).open('w') as f:
            w=csv.DictWriter(f,fieldnames=fields,delimiter='\t');w.writeheader();w.writerows(data)
    result=dict(inputs={k:fingerprint(getattr(a,k)) for k in ['genome','gff','cds','peptide']+(['mrna'] if a.mrna else [])},Biopython=Bio.__version__,genetic_code=1,
        gene_records=len(genes),transcript_records=len(tx),genome_sequences=len(seen),summaries=summary,
        extra_supplied_CDS_IDs=sorted(set(cds_input)-set(tx)),extra_supplied_peptide_IDs=sorted(set(pep_input)-set(tx)),extra_supplied_mRNA_IDs=sorted(set(mrna_input)-set(tx)),
        policy='Genomic CDS reconstruction in transcript order. Internal CDS phases are validated but their bases are retained. Initial phase may trim a partial leading codon for translation. One terminal protein stop is normalized. Partial ends, ambiguity and internal stops remain flags; no models repaired or excluded.',
        limits='Sequence/file consistency and annotation integrity, not gene function, genome error rate, phase accuracy or common-pipeline annotation comparison.')
    (a.out/'summary.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(summary,indent=2))

if __name__=='__main__':main()
