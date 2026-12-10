#!/usr/bin/env python3
"""Prepare an explicitly screened derivative; never replace the raw annotation."""
import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'genome_comparison'))
from assembly_stats import fasta_records,fingerprint


def eligible(row):
    return (row['CDS_match'] in ['exact_raw','exact_after_initial_phase']
            and row['protein_match']=='exact_declared_phase' and not row['issues']
            and int(row['internal_stops'])==0 and int(row['ambiguous_CDS_bases'])==0
            and int(row['ATG_start'])==1 and int(row['terminal_stop'])==1
            and int(row['frame_remainder'])==0)


def choose(candidates):
    return min(candidates,key=lambda x:(-len(x[1]),x[0]))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ['audit','peptide','out']:p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--audit-summary',type=Path,help='summary.json written by audit_gene_models.py (default: next to --audit)')
    a=p.parse_args()
    if a.out.exists():raise ValueError('Use a fresh output directory')
    summary_path=a.audit_summary or a.audit.parent/'summary.json'
    if not summary_path.exists():raise ValueError('Audit summary.json required to bind the catalogue to its peptide source: '+str(summary_path))
    audit_summary=json.loads(summary_path.read_text())
    peptide_fp=fingerprint(a.peptide)
    audit_peptide_sha=audit_summary['inputs']['peptide']['sha256']
    if audit_peptide_sha!=peptide_fp['sha256']:
        raise ValueError('Refusing: audit was produced from a different peptide file (audit %s, supplied %s)'%(audit_peptide_sha[:12],peptide_fp['sha256'][:12]))
    with a.audit.open() as f:rows=list(csv.DictReader(f,delimiter='\t'))
    bytx={r['transcript']:r for r in rows};assert len(bytx)==len(rows)
    genes=defaultdict(list);candidates=defaultdict(list)
    for r in rows:genes[(r['assembly'],r['gene'])].append(r)
    seen=set()
    for ident,seq in fasta_records(a.peptide):
        if ident in seen:raise ValueError('Duplicate peptide ID')
        seen.add(ident)
        if ident not in bytx:continue
        r=bytx[ident]
        if eligible(r):
            clean=seq[:-1] if seq.endswith('*') else seq
            if not clean or '*' in clean:raise ValueError('Unexpected peptide content')
            candidates[r['assembly'],r['gene']].append((ident,clean))
    if any(r['transcript'] not in seen for r in rows if eligible(r)):
        raise ValueError('Audited eligible peptide missing')
    a.out.mkdir(parents=True)
    selected=[];excluded=[];summary=[]
    for assembly in ['PI494237_hap1','PI494237_hap2']:
        dest=a.out/(assembly+'.sequence_consistent.faa')
        with dest.open('w') as f:
            for key in sorted(k for k in genes if k[0]==assembly):
                gene=key[1]
                if not candidates[key]:
                    flags=set()
                    for r in genes[key]:
                        if r['protein_match']!='exact_declared_phase':flags.add('peptide_frame_discrepancy')
                        if int(r['internal_stops']):flags.add('internal_stop')
                        if int(r['ambiguous_CDS_bases']):flags.add('ambiguous_CDS')
                        if not int(r['ATG_start']) or not int(r['terminal_stop']) or int(r['frame_remainder']):flags.add('incomplete_ORF_rule')
                        if r['issues']:flags.add('phase_or_interval_flag')
                        if r['CDS_match'] not in ['exact_raw','exact_after_initial_phase']:flags.add('CDS_mismatch_or_missing')
                    excluded.append(dict(assembly=assembly,gene=gene,reason=';'.join(sorted(flags))))
                    continue
                ident,seq=choose(candidates[key]);r=bytx[ident]
                f.write('>'+gene+' transcript='+ident+'\n'+seq+'\n')
                selected.append(dict(assembly=assembly,gene=gene,transcript=ident,length_aa=len(seq),scope=r['scope'],eligible_isoforms=len(candidates[key])))
        summary.append(dict(assembly=assembly,input_genes=sum(k[0]==assembly for k in genes),
                            selected_genes=sum(r['assembly']==assembly for r in selected),
                            excluded_genes=sum(r['assembly']==assembly for r in excluded),protein_file=fingerprint(dest)))
    for name,data,fields in [('selected.tsv',selected,['assembly','gene','transcript','length_aa','scope','eligible_isoforms']),
                             ('excluded_genes.tsv',excluded,['assembly','gene','reason'])]:
        with (a.out/name).open('w') as f:
            w=csv.DictWriter(f,fieldnames=fields,delimiter='\t');w.writeheader();w.writerows(data)
    meta=dict(inputs={'audit':fingerprint(a.audit),'audit_summary':fingerprint(summary_path),'peptide':peptide_fp},
              audit_peptide_sha256=audit_peptide_sha,summary=summary,
              policy='Exact declared-frame agreement, exact reconstructed CDS (raw/initial-phase-normalized), no phase/interval flags, internal stops or ambiguous CDS; ATG start, terminal stop, codon-complete. Select longest eligible supplied peptide per gene, lexical transcript ties. Remove one terminal stop if present. No recoding or gene-model repair.',
              status='QC-screened optional derivative, not an approved replacement for full annotation or evidence of gene absence/function. Author review required before canonical public release; raw source retained.')
    (a.out/'manifest.json').write_text(json.dumps(meta,indent=2)+'\n')
    print(json.dumps(summary,indent=2))

if __name__=='__main__':main()
