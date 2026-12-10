#!/usr/bin/env python3
"""Conservative frozen-transcript CDS genomic presence screen, never absence proof."""
import argparse
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path
import re
from urllib.parse import unquote
from gene_correspondence import fasta, fingerprint, table, text_open

CANDIDATE_STATUSES = {'no_significant_hit', 'failed_identity', 'failed_coverage'}


def rows(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter='\t'))


def extract_cds(path, requested):
    found = {}
    for header, seq in fasta(path):
        tid = header.split()[0]
        if tid not in requested:
            continue
        if tid in found or not seq or not re.fullmatch('[ACGTRYSWKMBDHVN]+', seq):
            raise ValueError('duplicate or invalid requested CDS '+tid)
        found[tid] = seq
    return found, sorted(requested-set(found))


def chromosome(seqid):
    value = re.sub(r'^(?:HAP1_)?Teff1H', '', seqid)
    return value if re.fullmatch(r'(?:[1-9]|10)[AB]', value) else 'NA'


def parse_paf(line):
    c = line.rstrip().split('\t')
    if len(c) < 12:
        raise ValueError('invalid PAF')
    qlen, qs, qe = map(int, c[1:4])
    tlen, ts, te = map(int, c[6:9])
    mapq = int(c[11])
    tags = dict((v.split(':', 2)[0], v.split(':', 2)[2]) for v in c[12:])
    cigar = tags['cg']
    ops = re.findall(r'(\d+)([=XIDN])', cigar)
    if ''.join(n+op for n,op in ops) != cigar or not ops:
        raise ValueError('requires explicit eqx CIGAR')
    counts = Counter()
    for n,op in ops:
        if int(n) <= 0: raise ValueError('zero CIGAR operation')
        counts[op] += int(n)
    if not (0 <= qs < qe <= qlen and 0 <= ts < te <= tlen and c[4] in ('+','-') and 0<=mapq<=255):
        raise ValueError('invalid PAF coordinates')
    if counts['=']+counts['X']+counts['I'] != qe-qs or counts['=']+counts['X']+counts['D']+counts['N'] != te-ts:
        raise ValueError('CIGAR and PAF spans disagree')
    identity = counts['=']/sum(counts[op] for op in '=XID')
    qcov = (qe-qs)/qlen
    high = qcov >= .95 and identity >= .95
    return dict(gene=c[0], qlen=qlen, qstart=qs, qend=qe, strand=c[4], target=c[5], target_chr=chromosome(c[5]),
                tstart=ts, tend=te, mapq=mapq, mapping_type=tags.get('tp','unknown'), cigar=cigar,
                identity=identity, qcov=qcov, intron_bp=counts['N'], high_support=int(high),
                high_support_mapq20=int(high and 20 <= mapq < 255))


def mapping_summary(hits):
    # Exact duplicate records do not inflate the number of distinct reported loci.
    key = lambda h:(h['target'], h['tstart'], h['tend'], h['strand'])
    loci = {key(h) for h in hits if h['high_support']}
    confident = {key(h) for h in hits if h['high_support_mapq20']}
    exact = {tuple(sorted(h.items())) for h in hits}
    status = ('multiple_high_support_loci' if len(loci)>1 else 'one_reported_high_support_locus' if loci else
              'other_reported_alignment' if hits else 'no_reported_alignment')
    return dict(status=status, mapping_records=len(hits), duplicate_records=len(hits)-len(exact),
                high_support_loci=len(loci), high_support_mapq20_loci=len(confident),
                secondary_records=sum(h['mapping_type']=='S' for h in hits))


def prepare(selected, status, cds, out):
    selected_rows, status_rows = rows(selected), rows(status)
    mapping = {r['gene']:r for r in selected_rows}
    statuses = {r['gene']:r for r in status_rows}
    if len(mapping)!=len(selected_rows) or len(statuses)!=len(status_rows) or set(mapping)!=set(statuses):
        raise ValueError('nonunique or inconsistent frozen gene universe')
    candidates = [dict(r, protein_status=statuses[g]['status']) for g,r in mapping.items() if statuses[g]['status'] in CANDIDATE_STATUSES]
    requested = {r['transcript'] for r in candidates}
    if len(requested)!=len(candidates): raise ValueError('duplicate selected transcript')
    found, missing = extract_cds(cds, requested)
    out = Path(out); out.mkdir(parents=True, exist_ok=False)
    for r in candidates:
        seq = found.get(r['transcript'])
        r.update(cds_status='available' if seq else 'missing_selected_CDS', cds_length=len(seq) if seq else 0)
    table(out/'candidates.tsv', list(candidates[0]), candidates)
    table(out/'missing_cds.tsv', ['gene','transcript'], ({k:r[k] for k in ('gene','transcript')} for r in candidates if r['transcript'] in missing))
    with (out/'queries.fa').open('x') as f:
        for r in candidates:
            if r['transcript'] in found: f.write('>'+r['gene']+'\n'+found[r['transcript']]+'\n')
    meta = dict(inputs={str(p):fingerprint(p) for p in (selected,status,cds)}, candidates=len(candidates),
                requested_transcripts=len(requested), available_CDS=len(found), missing_CDS=len(missing),
                internal_stop_candidates=sum(int(r['internal_stops'])>0 for r in candidates),
                protein_status_counts=dict(Counter(r['protein_status'] for r in candidates)))
    (out/'preparation.json').write_text(json.dumps(meta, indent=2)+'\n')
    print(json.dumps(meta))


def gene_intervals(gff):
    intervals = defaultdict(list)
    with text_open(gff) as f:
        for line in f:
            if line.startswith('#') or not line.strip(): continue
            c=line.rstrip().split('\t')
            if c[2]!='gene': continue
            attrs=dict(x.split('=',1) for x in c[8].split(';') if '=' in x)
            seqid=c[0]
            if seqid.startswith('Teff1H') or seqid.startswith('un1h'): seqid='HAP1_'+seqid
            intervals[seqid].append((int(c[3])-1,int(c[4]),unquote(attrs['ID']).removeprefix('gene:')))
    return intervals


def summarize(work, paf, gff=None):
    work=Path(work)
    candidates=rows(work/'candidates.tsv'); queries={r['gene']:r for r in candidates}
    intervals=gene_intervals(gff) if gff else {}
    hits=defaultdict(list); all_hits=[]
    with open(paf) as f:
        for line in f:
            h=parse_paf(line)
            if h['gene'] not in queries or h['qlen']!=int(queries[h['gene']]['cds_length']):
                raise ValueError('PAF outside frozen CDS universe')
            qchr=queries[h['gene']]['chr']; tchr=h['target_chr']
            assigned=chromosome(qchr)!='NA' and tchr!='NA'
            h.update(query_chr=qchr, same_chr=int(qchr==tchr) if assigned else 'NA',
                     same_subgenome=int(qchr[-1]==tchr[-1]) if assigned else 'NA')
            h['overlapping_annotated_genes']=';'.join(sorted(g for s,e,g in intervals.get(h['target'],[]) if s<h['tend'] and e>h['tstart'])) if gff else 'not_assessed'
            hits[h['gene']].append(h); all_hits.append(h)
    fields=list(parse_paf('q\t1\t0\t1\t+\t1A\t1\t0\t1\t1\t1\t0\tcg:Z:1='))+['query_chr','same_chr','same_subgenome','overlapping_annotated_genes']
    table(work/'mappings.tsv',fields,all_hits)
    summaries=[]
    for r in candidates:
        summary=mapping_summary(hits[r['gene']])
        if r['cds_status']!='available': summary['status']='missing_selected_CDS'
        summaries.append(dict(r,**summary))
    table(work/'query_summary.tsv',list(summaries[0]),summaries)
    counts=dict(Counter(r['status'] for r in summaries))
    meta=dict(query_status_counts=counts, candidates=len(candidates), mapping_records=len(all_hits),
              high_support_queries=sum(r['high_support_loci']>0 for r in summaries),
              high_support_mapq20_queries=sum(r['high_support_mapq20_loci']>0 for r in summaries),
              inputs={'paf':fingerprint(paf), 'gff':fingerprint(gff) if gff else None},
              interpretation='95% query span coverage and 95% =/(=+X+I+D); intron N excluded. MAPQ20 subset excludes unknown255. All reported secondary alignments retained. Distinct reported loci are exact target/start/end/strand tuples, not proven distinct genes. Gene overlap is span overlap, may include introns and either strand. One reported locus is not unique orthology. Missing CDS, no alignment, and other alignments are not absence or validated PAV/SV. Internal stop flags are annotation quality, never absence evidence.')
    (work/'summary.json').write_text(json.dumps(meta,indent=2)+'\n')
    print(json.dumps(meta))


def main():
    p=argparse.ArgumentParser(); sub=p.add_subparsers(dest='command',required=True)
    a=sub.add_parser('prepare')
    for x in ('selected','status','cds','out'): a.add_argument('--'+x,required=True)
    a=sub.add_parser('summarize')
    for x in ('work','paf'): a.add_argument('--'+x,required=True)
    a.add_argument('--gff')
    a=p.parse_args(); d=vars(a); command=d.pop('command')
    (prepare if command=='prepare' else summarize)(**d)

if __name__=='__main__':main()
