#!/usr/bin/env python3
"""Summarize root SyRI regions and N-gap proximity without validating SVs."""
import argparse
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path
import re
from assembly_stats import fasta_records, fingerprint
from dna_summarize import union_bp

ROOT_TYPES={'SYN','INV','TRANS','INVTR','DUP','INVDP','NOTAL'}
SV_TYPES={'INV','TRANS','INVTR','DUP','INVDP'}


def gap_distance(point, gaps):
    if not gaps:return None
    return min(a-point if point<a else point-(b-1) if point>=b else 0 for a,b in gaps)


def genome(path):
    lengths,gaps={},{}
    for ident,seq in fasta_records(path):
        if ident in lengths:raise ValueError('Duplicate FASTA ID')
        lengths[ident]=len(seq)
        gaps[ident]=[(m.start(),m.end()) for m in re.finditer('N+',seq)]
    return lengths,gaps


def read_regions(path, reference_lengths, query_lengths):
    rows=[];seen=set()
    with open(path) as f:
        for line in f:
            if not line.strip() or line.startswith('#'):continue
            c=line.rstrip().split('\t')
            if len(c)!=12:raise ValueError('Expected 12 SyRI columns')
            if c[8] in seen:raise ValueError('Duplicate SyRI event ID')
            seen.add(c[8])
            if c[9]!='-':continue
            if c[10] not in ROOT_TYPES:raise ValueError('Unknown root type '+c[10])
            row={'event_id':c[8],'type':c[10],'copy_label':c[11]}
            for axis,idx,lengths in [('reference',0,reference_lengths),('query',5,query_lengths)]:
                chrom,start,end=c[idx:idx+3]
                if chrom=='-':
                    if start!='-' or end!='-':raise ValueError('Partial missing coordinates')
                    left=right=None
                else:
                    x,y=sorted([int(start),int(end)]);left,right=x-1,y
                    if chrom not in lengths or not 0<=left<right<=lengths[chrom]:
                        raise ValueError('Out-of-bounds SyRI region')
                row.update({axis+'_chr':chrom,axis+'_start0':left,axis+'_end0':right,
                            axis+'_span_bp':0 if left is None else right-left})
            rows.append(row)
    return rows


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ['syri','reference','query','out']:p.add_argument('--'+key,type=Path,required=True)
    a=p.parse_args();rl,rg=genome(a.reference);ql,qg=genome(a.query)
    rows=read_regions(a.syri,rl,ql)
    for r in rows:
        for axis,gaps in [('reference',rg),('query',qg)]:
            chrom=r[axis+'_chr'];left,right=r[axis+'_start0'],r[axis+'_end0']
            ds=[] if left is None else [gap_distance(x,gaps[chrom]) for x in [left,right-1]]
            ds=[x for x in ds if x is not None]
            r[axis+'_nearest_endpoint_N_bp']=min(ds) if ds else None
            r[axis+'_endpoint_within_1kb_N']=int(bool(ds) and min(ds)<=1000)
    a.out.mkdir(parents=True,exist_ok=False)
    for name,data in [('root_regions.tsv',rows),('structural_candidates.tsv',[r for r in rows if r['type'] in SV_TYPES])]:
        with (a.out/name).open('w') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(data)
    summaries=[]
    for typ in sorted(ROOT_TYPES):
        subset=[r for r in rows if r['type']==typ]
        item={'type':typ,'root_regions':len(subset),'either_endpoint_near_N':sum(r['reference_endpoint_within_1kb_N'] or r['query_endpoint_within_1kb_N'] for r in subset)}
        for axis in ['reference','query']:
            bychr=defaultdict(list)
            for r in subset:
                if r[axis+'_start0'] is not None:bychr[r[axis+'_chr']].append((r[axis+'_start0'],r[axis+'_end0']))
            item[axis+'_span_sum_bp']=sum(r[axis+'_span_bp'] for r in subset)
            item[axis+'_union_bp']=sum(union_bp(v) for v in bychr.values())
        for threshold in [1000,10000,100000]:
            item['max_span_ge_'+str(threshold)]=sum(max(r['reference_span_bp'],r['query_span_bp'])>=threshold for r in subset)
        summaries.append(item)
    with (a.out/'region_summary.tsv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(summaries[0]),delimiter='\t');w.writeheader();w.writerows(summaries)
    meta={'inputs':{k:fingerprint(getattr(a,k)) for k in ['syri','reference','query']},
          'root_counts':dict(Counter(r['type'] for r in rows)),
          'definitions':'Root regions only, no AL child double counting. Coordinates normalized from 1-based inclusive to 0-based half-open. Region span sums and within-type chromosome unions retained separately; categories need not be additive.',
          'candidate_gate':'Computational candidates only. Endpoint distance <=1000bp to an N run is a context flag, not automatic artifact rejection or independent validation.',
          'short_variants':'NOT EVALUATED: upstream run used --nosnp. The raw tool summary SNPs=0 is not a measured absence of SNPs.',
          'not_aligned':'SyRI NOTAL is method-dependent unclassified/unmatched sequence, not proven genotype-specific sequence or deletion.'}
    (a.out/'metadata.json').write_text(json.dumps(meta,indent=2)+'\n')
    print(json.dumps(meta['root_counts'],indent=2))


if __name__=='__main__':main()
