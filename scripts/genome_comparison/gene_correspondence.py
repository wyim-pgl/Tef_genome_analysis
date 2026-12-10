#!/usr/bin/env python3
"""Frozen longest available gene peptides and conservative reciprocal-hit candidates."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
from urllib.parse import unquote


def text_open(path):
    return gzip.open(path, 'rt') if str(path).endswith('.gz') else open(path)


def fingerprint(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1024*1024), b''):
            h.update(block)
    return {'path': str(Path(path).resolve()), 'bytes': Path(path).stat().st_size, 'sha256': h.hexdigest()}


def table(path, fields, rows):
    with open(path, 'x') as f:
        w = csv.DictWriter(f, fields, delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def fasta(path):
    header, seq = None, []
    with text_open(path) as f:
        for line in f:
            if line.startswith('>'):
                if header is not None:
                    yield header, ''.join(seq).upper()
                header, seq = line[1:].strip(), []
            elif line.strip():
                if header is None:
                    raise ValueError('sequence before FASTA header')
                seq.append(line.strip())
    if header is not None:
        yield header, ''.join(seq).upper()


def clean_id(value):
    return re.sub(r'^(gene|transcript):', '', value)


def freeze(gff, peptide, kind, out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=False)
    genes, transcripts = {}, {}
    with text_open(gff) as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
            c = line.rstrip().split('\t')
            if c[2] not in ('gene','mRNA','transcript'):
                continue
            a = dict(item.split('=',1) for item in c[8].split(';') if '=' in item)
            ident = clean_id(unquote(a['ID']))
            if c[2] == 'gene':
                if ident in genes:
                    raise ValueError('duplicate gene '+ident)
                chrom = c[0].removeprefix('Teff1H') if hasattr(str,'removeprefix') else re.sub('^Teff1H','',c[0])
                selected = bool(re.fullmatch(r'Teff1H(?:[1-9]|10)[AB]', c[0])) if kind == 'own' else True
                genes[ident] = {'gene':ident,'seqid':c[0],'chr':chrom,'start':int(c[3]),'end':int(c[4]),'strand':c[6],'in_scope':selected}
            else:
                parent = clean_id(unquote(a['Parent']))
                if ident in transcripts or ',' in parent:
                    raise ValueError('duplicate or multigene transcript '+ident)
                transcripts[ident] = parent
    if any(parent not in genes for parent in transcripts.values()):
        raise ValueError('transcript parent missing')
    chosen, seen = {}, set()
    stats = Counter()
    for header, seq in fasta(peptide):
        pid = header.split()[0]
        if pid in seen:
            raise ValueError('duplicate peptide ID '+pid)
        seen.add(pid)
        tags = dict(x.split(':',1) for x in header.split()[1:] if ':' in x)
        tid = tags.get('transcript',pid)
        if tid not in transcripts:
            raise ValueError('unmapped transcript '+tid)
        gene = transcripts[tid]
        if 'gene' in tags and tags['gene'] != gene:
            raise ValueError('header/GFF gene mismatch')
        if not genes[gene]['in_scope']:
            stats['out_of_scope_peptides'] += 1
            continue
        terminal = seq.endswith('*')
        if terminal:
            seq = seq[:-1]
            stats['terminal_stop_trimmed'] += 1
        if not seq or not re.fullmatch('[A-Z*]+', seq):
            raise ValueError('empty or invalid peptide '+pid)
        stats['internal_stop_peptides'] += int('*' in seq)
        row = dict(genes[gene], transcript=tid, peptide_id=pid, length=len(seq), terminal_stop_trimmed=int(terminal), internal_stops=seq.count('*'), sequence=seq)
        if gene not in chosen or (-len(seq),tid,pid) < (-chosen[gene]['length'],chosen[gene]['transcript'],chosen[gene]['peptide_id']):
            chosen[gene] = row
        stats['in_scope_available_peptides'] += 1
    fields = ['gene','transcript','peptide_id','length','terminal_stop_trimmed','internal_stops','seqid','chr','start','end','strand']
    table(out/'selected.tsv', fields, ({k:r[k] for k in fields} for _,r in sorted(chosen.items())))
    with (out/'proteins.fa').open('x') as f:
        for gene,r in sorted(chosen.items()):
            f.write('>'+gene+'\n'+r['sequence']+'\n')
    missing = [r for gene,r in sorted(genes.items()) if r['in_scope'] and gene not in chosen]
    table(out/'missing_peptides.tsv',['gene','seqid','chr','start','end','strand'], ({k:r[k] for k in ['gene','seqid','chr','start','end','strand']} for r in missing))
    meta = {'inputs':{'gff':fingerprint(gff),'peptide':fingerprint(peptide)},'kind':kind,'in_scope_genes':sum(r['in_scope'] for r in genes.values()),'selected_genes':len(chosen),'missing_peptide_genes':len(missing),'counts':dict(stats),'policy':'One longest available peptide per GFF gene after trimming exactly one terminal stop; ties lexical transcript then peptide ID. Internal stops preserved as supplied and counted per selected peptide; these annotation-quality flags must not be mistaken for gene absence. Own only Teff1H1..10A/B; Dabbi all annotated genes. This is a new frozen input, not the old BUSCO input.'}
    (out/'metadata.json').write_text(json.dumps(meta,indent=2)+'\n')


def read_hits(path, queries, targets):
    hits = defaultdict(list)
    seen = set()
    with open(path) as f:
        for line in f:
            c = line.split()
            if len(c) != 12:
                raise ValueError('expected 12 DIAMOND columns')
            q,s = c[:2]
            if q not in queries or s not in targets or (q,s) in seen:
                raise ValueError('unknown ID or duplicate query-target pair')
            seen.add((q,s))
            identity, length = float(c[2]), int(c[3])
            qs,qe,ss,se = map(int,c[4:8])
            evalue,bits = map(float,c[8:10])
            qlen,slen = map(int,c[10:12])
            if qlen != queries[q] or slen != targets[s] or not (1<=qs<=qe<=qlen and 1<=ss<=se<=slen) or not 0<=identity<=100 or length<1 or not 0<=evalue or not 0<=bits<float('inf'):
                raise ValueError('invalid coordinates, lengths or scores')
            if evalue <= 1e-5:
                hits[q].append({'target':s,'bits':bits,'identity':identity,'qcov':(qe-qs+1)/qlen,'scov':(se-ss+1)/slen})
    return hits


def best_hits(hits, coverage):
    best = {}
    for q, rows in hits.items():
        valid = [h for h in rows if h['identity']>=80 and h['qcov']>=coverage and h['scov']>=coverage]
        if valid:
            score = max(h['bits'] for h in valid)
            best[q] = {h['target'] for h in valid if h['bits']==score}
    return best


def classify(universe, forward, reverse, coverage):
    best, back = best_hits(forward,coverage), best_hits(reverse,coverage)
    result = {}
    for q in universe:
        hits = forward.get(q,[])
        targets = best.get(q,set())
        if not hits:
            status = 'no_significant_hit'
        elif not any(h['identity']>=80 for h in hits):
            status = 'failed_identity'
        elif not targets:
            status = 'failed_coverage'
        elif len(targets)>1:
            status = 'tied_best'
        elif back.get(next(iter(targets))) != {q}:
            status = 'unreciprocated'
        else:
            status = 'reciprocal_best_hit_candidate'
        result[q] = {'gene':q,'status':status,'significant_hits':len(hits),'best_targets':';'.join(sorted(targets))}
    return result


def summarize(own, dabbi, forward_path, reverse_path, out):
    out = Path(out)
    out.mkdir(parents=True,exist_ok=False)
    maps = []
    for root in (own,dabbi):
        with open(Path(root)/'selected.tsv') as f:
            rows=list(csv.DictReader(f,delimiter='\t'))
        mapping={r['gene']:r for r in rows}
        if len(mapping)!=len(rows):
            raise ValueError('duplicate selected gene')
        maps.append(mapping)
    a,b = maps
    lengths = [{g:int(r['length']) for g,r in m.items()} for m in maps]
    forward=read_hits(forward_path,*lengths)
    reverse=read_hits(reverse_path,*lengths[::-1])
    summary, links = [], Counter()
    for coverage in (.5,.7,.9):
        for label,universe,hits,back in [('own',a,forward,reverse),('dabbi',b,reverse,forward)]:
            rows=classify(universe,hits,back,coverage)
            table(out/f'{label}_status_cov{int(coverage*100)}.tsv',['gene','status','significant_hits','best_targets'],rows.values())
            summary.extend({'assembly':label,'coverage':coverage,'status':s,'genes':n} for s,n in sorted(Counter(r['status'] for r in rows.values()).items()))
            if label != 'own':
                continue
            pairs=[]
            for q,r in rows.items():
                if r['status'] != 'reciprocal_best_hit_candidate':
                    continue
                s=r['best_targets']
                h=next(h for h in hits[q] if h['target']==s)
                rh=next(h for h in back[s] if h['target']==q)
                qc,sc=a[q]['chr'],b[s]['chr']
                mapped=bool(re.fullmatch(r'(?:[1-9]|10)[AB]',qc) and re.fullmatch(r'(?:[1-9]|10)[AB]',sc))
                pair={'own_gene':q,'dabbi_gene':s,'own_chr':qc,'dabbi_chr':sc,'same_subgenome':int(qc[-1]==sc[-1]) if mapped else 'NA','same_chr':int(qc==sc) if mapped else 'NA'}
                for prefix,v in [('forward',h),('reverse',rh)]:
                    pair.update({prefix+'_'+k:v[k] for k in ('identity','qcov','scov','bits')})
                pairs.append(pair)
                links[(coverage,qc,sc,pair['same_subgenome'],pair['same_chr'])]+=1
            fields=['own_gene','dabbi_gene','own_chr','dabbi_chr','same_subgenome','same_chr']+[p+'_'+k for p in ('forward','reverse') for k in ('identity','qcov','scov','bits')]
            table(out/f'reciprocal_candidates_cov{int(coverage*100)}.tsv',fields,pairs)
    table(out/'status_summary.tsv',['assembly','coverage','status','genes'],summary)
    table(out/'chromosome_links.tsv',['coverage','own_chr','dabbi_chr','same_subgenome','same_chr','pairs'],(dict(zip(['coverage','own_chr','dabbi_chr','same_subgenome','same_chr','pairs'],(*key,n))) for key,n in sorted(links.items())))
    meta={'inputs':{str(p):fingerprint(p) for p in (Path(own)/'selected.tsv',Path(dabbi)/'selected.tsv',forward_path,reverse_path)},'definition':'Unique maximum bitscore among significant hits (evalue <=1e-5), identity>=80 and both inclusive coordinate-span coverages>=threshold, independently in each direction. Equal reported bitscores retain every target. Reciprocal joins require mutual unique maxima. Coverage main70%, sensitivity50/90%.','status_precedence':'no_significant_hit; failed_identity (no significant identity>=80 hit); failed_coverage (identity-qualified but none meets both coverages); tied_best; unreciprocated (including reverse ties); reciprocal_best_hit_candidate. Missing peptide genes outside search universe are separately reported.','interpretation':'Reciprocal best-hit candidates are not proof of orthology. Unmatched genes are not absent; no PAV claim without genomic and read validation.'}
    (out/'metadata.json').write_text(json.dumps(meta,indent=2)+'\n')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest='command',required=True)
    f=sub.add_parser('freeze')
    for arg in ('gff','peptide','out'):
        f.add_argument('--'+arg,type=Path,required=True)
    f.add_argument('--kind',choices=['own','dabbi'],required=True)
    s=sub.add_parser('summarize')
    for arg in ('own','dabbi','forward','reverse','out'):
        s.add_argument('--'+arg,type=Path,required=True)
    a=p.parse_args()
    if a.command=='freeze':
        freeze(a.gff,a.peptide,a.kind,a.out)
    else:
        summarize(a.own,a.dabbi,a.forward,a.reverse,a.out)

if __name__=='__main__':
    main()
