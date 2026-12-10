#!/usr/bin/env python3
"""Sensitivity of root SV candidates to reference/query swapping, not validation."""
import argparse
from collections import defaultdict,Counter
import csv
import json
from pathlib import Path
from dna_syri_summary import read_regions,SV_TYPES
from assembly_stats import fingerprint


def reciprocal_overlap(a,b,c,d):
    if not a<b or not c<d:raise ValueError('Nonpositive interval')
    return max(0,min(b,d)-max(a,c))/max(b-a,d-c)


def normalize_reverse(row):
    out=dict(row)
    for suffix in ['chr','start0','end0','span_bp']:
        out['reference_'+suffix]=row['query_'+suffix]
        out['query_'+suffix]=row['reference_'+suffix]
    out['copy_label']={'copygain':'copyloss','copyloss':'copygain'}.get(row['copy_label'],row['copy_label'])
    return out


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ['forward','reverse','lengths','out']:p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();lengths=defaultdict(dict)
    with a.lengths.open() as f:
        for r in csv.DictReader(f,delimiter='\t'):lengths[r['assembly']][r['chr']]=int(r['length_bp'])
    rl,ql=lengths['Dabbi'],lengths['PI494237_hap1']
    forward=[r for r in read_regions(a.forward,rl,ql) if r['type'] in SV_TYPES]
    reverse=[normalize_reverse(r) for r in read_regions(a.reverse,ql,rl) if r['type'] in SV_TYPES]
    def key(r):return (r['type'],r['copy_label'],r['reference_chr'],r['query_chr'])
    grouped=defaultdict(list)
    for r in reverse:grouped[key(r)].append(r)
    output=[];summary=[]
    for threshold in [.5,.8]:
        for f in forward:
            matches=[];best=0.0
            for r in grouped[key(f)]:
                score=min(reciprocal_overlap(f[x+'_start0'],f[x+'_end0'],r[x+'_start0'],r[x+'_end0'])
                          for x in ['reference','query'])
                best=max(best,score)
                if score>=threshold:matches.append(r['event_id'])
            output.append(dict(forward_id=f['event_id'],type=f['type'],copy_label=f['copy_label'],
                               threshold=threshold,n_reverse_matches=len(matches),
                               reverse_ids=';'.join(sorted(matches)),best_two_axis_reciprocal_overlap=best))
        for typ in sorted(SV_TYPES):
            rows=[r for r in output if r['threshold']==threshold and r['type']==typ]
            summary.append(dict(type=typ,threshold=threshold,forward_candidates=len(rows),
                                with_reverse_match=sum(r['n_reverse_matches']>0 for r in rows),
                                multiple_reverse_matches=sum(r['n_reverse_matches']>1 for r in rows)))
    a.out.mkdir(parents=True,exist_ok=False)
    for name,rows in [('directional_support.tsv',output),('summary.tsv',summary)]:
        with (a.out/name).open('w') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
    meta=dict(inputs={k:fingerprint(getattr(a,k)) for k in ['forward','reverse','lengths']},
              forward_types=dict(Counter(r['type'] for r in forward)),reverse_types=dict(Counter(r['type'] for r in reverse)),
              definition='Normalize reverse genome axes and swap copygain/copyloss. Match same root type, normalized copy label and chromosome pair. Both genome intervals require overlap/max(interval lengths)>=threshold. Retain all matches, no forced one-to-one pairing.',
              interpretation='Reference/query swap sensitivity only, using the same assembly sequences and algorithm. It is not independent read support or proof of biological variation. Short variants were not evaluated.')
    (a.out/'metadata.json').write_text(json.dumps(meta,indent=2)+'\n')
    print(json.dumps(summary,indent=2))

if __name__=='__main__':main()
