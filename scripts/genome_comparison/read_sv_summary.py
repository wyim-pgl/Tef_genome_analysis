#!/usr/bin/env python3
"""Same-reference INV interval agreement only; internal assembly-read support."""
import argparse
import csv
import hashlib
import json
from pathlib import Path


def parse_vcf_line(line):
    c = line.rstrip('\n').split('\t')
    info = dict(x.split('=', 1) if '=' in x else (x, True) for x in c[7].split(';'))
    start = int(c[1]) - 1
    end = int(info['END']) if 'END' in info else None
    typ = info.get('SVTYPE', 'UNKNOWN')
    if typ == 'INV' and (end is None or not 0 <= start < end):
        raise ValueError('INV requires valid POS and inclusive END')
    return dict(chr=c[0], start0=start, end0=end, id=c[2], type=typ,
                filter=c[6], support=int(info.get('SUPPORT', 0)))


def match(start, end, call):
    overlap = max(0, min(end, call['end0']) - max(start, call['start0']))
    score = overlap / max(end-start, call['end0']-call['start0'])
    d1, d2 = abs(start-call['start0']), abs(end-call['end0'])
    return score, max(d1, d2) <= 1000, d1, d2


def eligible(call, stratum, support):
    return call['support'] >= support and ((call['filter'] == 'PASS') == (stratum == 'pass'))


def table(path, rows, fields):
    with path.open('w') as h:
        w = csv.DictWriter(h, fieldnames=fields, delimiter='\t')
        w.writeheader(); w.writerows(rows)


def run(vcf, candidates, direction, out):
    out.mkdir(exist_ok=False)
    with vcf.open() as h:
        calls = [parse_vcf_line(x) for x in h if not x.startswith('#') and x.strip()]
    with candidates.open() as h:
        inv = [r for r in csv.DictReader(h, delimiter='\t') if r['type'] == 'INV']
    with direction.open() as h:
        consistent = {r['forward_id'] for r in csv.DictReader(h, delimiter='\t') if r['type']=='INV' and float(r['threshold'])==.8 and int(r['n_reverse_matches'])>0}
    if len(inv) != 58 or len({r['event_id'] for r in inv}) != 58:
        raise ValueError('Expected 58 distinct frozen SyRI INV candidates')
    pairs=[]; rows=[]
    for r in inv:
        start, end = int(r['reference_start0']), int(r['reference_end0'])
        item=dict(candidate_id=r['event_id'], chr=r['reference_chr'], start0=start, end0=end, direction_consistent80=int(r['event_id'] in consistent))
        same = [c for c in calls if c['type']=='INV' and c['chr']==r['reference_chr'] and c['end0']-c['start0']>=50]
        matches=[]
        for c in same:
            score, near, d1, d2 = match(start,end,c)
            if score>0 or near:
                matches.append((c,score,near))
                pairs.append(dict(candidate_id=r['event_id'],call_id=c['id'],filter=c['filter'],support=c['support'],reciprocal_overlap=score,overlap50=int(score>=.5),overlap80=int(score>=.8),both_endpoints_within_1kb=int(near),start_distance_bp=d1,end_distance_bp=d2))
        for threshold in [.5,.8]:
            for stratum in ['pass','nonpass']:
                for support in [3,5]:
                    key=f'{stratum}_support{support}_overlap{int(threshold*100)}'
                    selected=[c for c,s,n in matches if s>=threshold and eligible(c,stratum,support)]
                    item[key+'_n']=len(selected)
                    item[key+'_ids']=';'.join(c['id'] for c in selected)
        for stratum in ['pass','nonpass']:
            for support in [3,5]:
                item[f'{stratum}_support{support}_endpoint1kb_n']=sum(n and eligible(c,stratum,support) for c,s,n in matches)
        rows.append(item)
    table(out/'all_calls.tsv',calls,['chr','start0','end0','id','type','filter','support'])
    table(out/'candidate_support.tsv',rows,list(rows[0]))
    table(out/'candidate_call_matches.tsv',pairs,['candidate_id','call_id','filter','support','reciprocal_overlap','overlap50','overlap80','both_endpoints_within_1kb','start_distance_bp','end_distance_bp'])
    summary=[]
    for subset in ['all_INV','direction_consistent80']:
        selected=rows if subset=='all_INV' else [r for r in rows if r['direction_consistent80']]
        for key in rows[0]:
            if key.endswith('_n'):
                n=sum(r[key]>0 for r in selected)
                summary.append(dict(subset=subset,criterion=key[:-2],candidates=len(selected),with_match=n,fraction=n/len(selected) if selected else None))
    table(out/'summary.tsv',summary,list(summary[0]))
    meta=dict(inputs={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in [vcf,candidates,direction]},
              coordinate_policy='VCF POS 1-based inclusive => start0=POS-1; inclusive END => end0=END. SyRI normalized half-open reference intervals. Reciprocal overlap=intersection/max(lengths). Both endpoint distances <=1000 is separate, not required for overlap matching.',
              interpretation='Original assembly HiFi reads: internal support, not independent validation, phase accuracy or Dabbi base accuracy. Only INV directly matched. No matched call means unresolved, not false SV. PASS means VCF FILTER exactly PASS; all other FILTER values separate. SUPPORT>=5 is prespecified sensitivity on the same min3 exploratory VCF, not a recall. Genotypes uninterpreted. INV intervals shorter than 50bp excluded from matching. Other SV types retained without correspondence claims.')
    (out/'metadata.json').write_text(json.dumps(meta,indent=2)+'\n')

if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ['vcf','candidates','direction','out']: p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args(); run(a.vcf,a.candidates,a.direction,a.out)
