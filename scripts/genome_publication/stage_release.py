#!/usr/bin/env python3
"""Stage representation-separated local review files, not an authorized deposit."""
import argparse
from collections import Counter
from contextlib import contextmanager,ExitStack
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'genome_comparison'))
from assembly_stats import classify,fingerprint

@contextmanager
def gztext(path):
    with Path(path).open('wb') as raw:
        with gzip.GzipFile(filename='',mode='wb',compresslevel=1,fileobj=raw,mtime=0) as compressed:
            with io.TextIOWrapper(compressed,encoding='ascii',newline='\n') as text:
                yield text


def records(path):
    opener=gzip.open if str(path).endswith('.gz') else open
    header=None;pieces=[]
    with opener(path,'rt',encoding='ascii') as f:
        for line in f:
            if line.startswith('>'):
                if header is not None:yield header,''.join(pieces)
                header=line[1:].strip();pieces=[]
                if not header:raise ValueError('Empty FASTA header')
            elif line.strip():
                if header is None:raise ValueError('Sequence before header')
                pieces.append(''.join(line.split()))
    if header is not None:yield header,''.join(pieces)


def emit(f,header,seq):
    f.write('>'+header+'\n')
    for i in range(0,len(seq),60):f.write(seq[i:i+60]+'\n')


def verify_catalogue_binding(cat,audit,audit_tsv_fp,equivalence):
    """Bind a catalogue manifest to the audit it will be staged with.

    cat: catalogue manifest.json; audit: audit summary.json; audit_tsv_fp: fingerprint of the
    staging audit's transcript_audit.tsv; equivalence: verify_audit_equivalence.py report or None.
    Returns the binding record written into the release manifest; raises ValueError otherwise.
    """
    if cat['inputs']['peptide']['sha256']!=audit['inputs']['peptide']['sha256']:raise ValueError('Catalogue uses different peptide source than audit')
    if 'audit_peptide_sha256' in cat and cat['audit_peptide_sha256']!=audit['inputs']['peptide']['sha256']:
        raise ValueError('Catalogue was bound to a different audit peptide source')
    cat_audit=cat['inputs'].get('audit',{}).get('sha256')
    if not cat_audit:raise ValueError('Catalogue manifest lacks its audit table digest')
    if cat_audit==audit_tsv_fp['sha256']:
        return dict(binding='same_audit_table',catalogue_audit_sha256=cat_audit,staging_audit_sha256=audit_tsv_fp['sha256'])
    if equivalence is None:
        raise ValueError('Catalogue was built from audit %s but staging uses audit %s; supply --audit-equivalence from verify_audit_equivalence.py'%(cat_audit[:12],audit_tsv_fp['sha256'][:12]))
    if equivalence.get('status')!='PASS':raise ValueError('Audit equivalence report is not PASS')
    if {equivalence['a']['sha256'],equivalence['b']['sha256']}!={cat_audit,audit_tsv_fp['sha256']}:
        raise ValueError('Audit equivalence report does not cover the catalogue and staging audit tables')
    return dict(binding='verified_shared_field_equivalence',catalogue_audit_sha256=cat_audit,staging_audit_sha256=audit_tsv_fp['sha256'],
                equivalence_rows=equivalence.get('rows'),equivalence_fields_only_in_staging=equivalence.get('fields_only_in_b'))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ['audit-dir','catalogue-dir','out','manifest-dir']:p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--audit-equivalence',type=Path,help='verify_audit_equivalence.py JSON when the catalogue used an earlier audit table')
    p.add_argument('--check-only',action='store_true',help='verify input hashes and catalogue binding, stage nothing')
    a=p.parse_args()
    if a.out.exists() and not a.check_only:raise ValueError('Use a fresh staging directory')
    audit=json.loads((a.audit_dir/'summary.json').read_text())
    paths={key:Path(v['path']) for key,v in audit['inputs'].items()}
    if set(paths)!=set(['genome','gff','cds','peptide','mrna']):raise ValueError('Require full five-file audit')
    for key,path in paths.items():
        if fingerprint(path)['sha256']!=audit['inputs'][key]['sha256']:raise ValueError('Input changed: '+key)
    audit_tsv_fp=fingerprint(a.audit_dir/'transcript_audit.tsv')
    cat=json.loads((a.catalogue_dir/'manifest.json').read_text())
    equivalence=json.loads(a.audit_equivalence.read_text()) if a.audit_equivalence else None
    binding=verify_catalogue_binding(cat,audit,audit_tsv_fp,equivalence)
    for r in cat['summary']:
        if fingerprint(Path(r['protein_file']['path']))['sha256']!=r['protein_file']['sha256']:raise ValueError('Catalogue changed')
    if a.check_only:
        print(json.dumps(dict(check_status='PASS',inputs_unchanged=sorted(paths),audit_table=audit_tsv_fp,catalogue_binding=binding),indent=2));return
    with (a.audit_dir/'transcript_audit.tsv').open() as f:
        tx={r['transcript']:r['assembly'] for r in csv.DictReader(f,delimiter='\t')}
    groups=['PI494237_hap1','PI494237_hap2'];expected=Counter(tx.values())
    a.out.mkdir(parents=True)
    manifest=[];seqmap={};seqhash={};seqcounts=Counter();bpcounts=Counter()
    for role in ['genome','cds','mrna','peptide']:
        counts=Counter();seen=set()
        names={g:a.out/(g+'.'+('source_peptides' if role=='peptide' else role)+'.fa.gz') for g in groups}
        with ExitStack() as stack:
            handles={g:stack.enter_context(gztext(names[g])) for g in groups}
            for header,seq in records(paths[role]):
                ident=header.split()[0]
                if ident in seen:raise ValueError('Duplicate '+role+' ID')
                seen.add(ident)
                if role=='genome':
                    group,chrom,sub=classify(ident,'own');seqmap[ident]=group
                    seqhash[ident]=hashlib.sha256(seq.encode('ascii')).hexdigest()
                    seqcounts[group]+=1;bpcounts[group]+=len(seq)
                else:
                    if ident not in tx:raise ValueError('Unmapped '+role+' ID '+ident)
                    group=tx[ident]
                emit(handles[group],header,seq);counts[group]+=1
        if role!='genome' and seen!=set(tx):raise ValueError('Incomplete '+role+' transcript population')
        for g,path in names.items():
            manifest.append(dict(assembly=g,role=role,records=counts[g],record_unit='FASTA_sequences' if role=='genome' else 'transcript_sequences',**fingerprint(path),
                status='RAW_SOURCE_WITH_KNOWN_QC_FLAGS' if role=='peptide' else 'LOCAL_REVIEW_CANDIDATE'))
    names={g:a.out/(g+'.source_annotation.gff3.gz') for g in groups};features={g:Counter() for g in groups}
    with ExitStack() as stack:
        handles={g:stack.enter_context(gztext(names[g])) for g in groups}
        with paths['gff'].open() as f:
            for line in f:
                if line.startswith('##FASTA'):raise ValueError('Embedded FASTA not supported')
                if line.startswith('##sequence-region'):
                    sid=line.split()[1];handles[seqmap[sid]].write(line)
                elif line.startswith('#') or not line.strip():
                    for h in handles.values():h.write(line)
                else:
                    c=line.rstrip('\n').split('\t')
                    if len(c)!=9 or c[0] not in seqmap:raise ValueError('GFF reference mismatch')
                    g=seqmap[c[0]];handles[g].write(line);features[g][c[2]]+=1
    for g,path in names.items():
        if features[g]['mRNA']!=expected[g]:raise ValueError('GFF population mismatch')
        manifest.append(dict(assembly=g,role='source_annotation',records=features[g]['gene'],record_unit='gene_features',**fingerprint(path),status='ANNOTATION_WITH_QC_FLAGS'))
    for r in cat['summary']:
        src=Path(r['protein_file']['path'])
        dst=a.out/(r['assembly']+'.sequence_consistent_gene_proteins.fa.gz');n=0
        with gztext(dst) as f:
            for header,seq in records(src):emit(f,header,seq);n+=1
        if n!=r['selected_genes']:raise ValueError('Catalogue count mismatch')
        manifest.append(dict(assembly=r['assembly'],role='optional_screened_protein_catalogue',records=n,record_unit='gene_representatives',**fingerprint(dst),status='DERIVATIVE_NOT_CANONICAL_APPROVED'))
    # Verify semantic FASTA identity and GFF population against the audited source.
    for g in groups:
        subset={}
        for header,seq in records(a.out/(g+'.genome.fa.gz')):
            ident=header.split()[0];subset[ident]=hashlib.sha256(seq.encode('ascii')).hexdigest()
        if subset!={k:v for k,v in seqhash.items() if seqmap[k]==g}:raise ValueError('Staged genome sequence mismatch')
    a.manifest_dir.mkdir(parents=True,exist_ok=True)
    data=dict(stage_status='COMPLETE',release_status='AUTHOR_REVIEW_REQUIRED_NOT_FOR_SUBMISSION',files=manifest,
              source_audit=fingerprint(a.audit_dir/'summary.json'),source_audit_table=audit_tsv_fp,catalogue_binding=binding,
              catalogue_manifest=fingerprint(a.catalogue_dir/'manifest.json'),source_inputs=audit['inputs'],sequence_counts=dict(seqcounts),base_counts=dict(bpcounts),
              gene_feature_counts={g:dict(v) for g,v in features.items()},
              rules='No source correction. Case and FASTA descriptions retained, lines rewrapped at60; gzip mtime0. Representations separated, eachcontainsA+B plusunplaced. Original provided peptides explicitly markedsource_with_QC_flags. Screened catalogues areoptionalderivatives, notauthor-approvedcanonicalannotations. Publicrepositorymetadata/headerformattingandlicensingremainunapproved.')
    for root in [a.out,a.manifest_dir]:(root/'release_manifest.json').write_text(json.dumps(data,indent=2)+'\n')
    with (a.manifest_dir/'release_files.tsv').open('w') as f:
        fields=['assembly','role','records','record_unit','size_bytes','sha256','path','status']
        w=csv.DictWriter(f,fieldnames=fields,delimiter='\t');w.writeheader();w.writerows(manifest)
    print(json.dumps({'stage_status':'COMPLETE','release_status':data['release_status'],'files':len(manifest),'base_counts':dict(bpcounts),'data_directory':str(a.out)},indent=2))

if __name__=='__main__':main()
