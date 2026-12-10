#!/usr/bin/env python3
"""Validate saved evidence and write small diagnostic tables only in this directory."""
import csv, hashlib, json
from collections import Counter
from pathlib import Path
p=Path(__file__).resolve().parent
d=json.loads((p/'confirmation.json').read_text()); first=json.loads((p/'discovery.json').read_text())
old=json.loads((p.parent/'agp_reconstruction/nas_audit.json').read_text())
assert len(d['rows'])==len(first['rows'])==2124
assert d['sources']==first['sources']
assert all(v['sha256']==old['sources'][k]['sha256'] for k,v in d['sources'].items())
for a,b in zip(first['rows'],d['rows']):
    assert all(b[k]==v for k,v in a.items())
for roman in ['I','II']:
    local=p.parent/'provenance/small_copied_logs'/('teff_haploid__group '+roman+'__groups.agp')
    remote='/volume1/data/others/John/Teff/teff_haploid/group '+roman+'/groups.agp'
    assert hashlib.sha256(local.read_bytes()).hexdigest()==d['sources'][remote]['sha256']
exceptions=[]; counts=Counter(); bases=Counter()
for r in d['rows']:
    cat=r['category']
    if cat=='gap': assert r['match'] and r['non_N']==0; rule='gap_N'
    else:
        shift=0
        if cat=='cut':
            assert r['cb']==1
            diff=r['cut_end']-r['cut_start']+1-r['length']
            assert diff in (0,1); shift=diff
            rule='suffix_1based_inclusive' if diff==0 else 'suffix_0based_halfopen'
        else: rule='uncut_declared_AGP'
        if r['exact_offsets']!=[shift] or r['opposite_strand_exact_offsets']: exceptions.append(r)
    r['metadata_rule']=rule
    counts[r['hap'],rule]+=1; bases[r['hap'],rule]+=r['length']
assert not exceptions
assert Counter((r['hap'],bool(r['mismatching_parts'])) for r in d['objects'])==Counter({(1,False):508,(1,True):25,(2,False):176,(2,True):25})
def table(name,fields,rows):
    with (p/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fields,delimiter='\t',extrasaction='ignore'); w.writeheader(); w.writerows(rows)
table('components.tsv',['hap','object','line','part','begin','end','component','category','strand','length','cb','ce','cut_start','cut_end','match','metadata_rule','exact_offsets','opposite_strand_exact_offsets','invalid_offsets'],d['rows'])
table('first_differences.tsv',['hap','object','line','component','strand','length','first_diff_relative_1','last_diff_relative_1','first_diff_object','last_diff_object','first_actual','first_expected','last_actual','last_expected'],[r for r in d['rows'] if not r['match']])
table('summary.tsv',['hap','rule','components','bases'],[dict(hap=h,rule=r,components=n,bases=bases[h,r]) for (h,r),n in sorted(counts.items())])
table('exceptions.tsv',['hap','object','line','component','reason'],exceptions)
table('source_hashes.tsv',['path','sha256','bytes','matches_previous_audit'],[dict(path=k,sha256=v['sha256'],bytes=v['bytes'],matches_previous_audit=True) for k,v in d['sources'].items()])
summary=dict(validation='PASS',sources_unchanged_from_previous_audit=True,archived_agps_identical=True,discovery_confirmation_observations_identical=True,components=len(d['rows']),non_gap_components=sum(r['category']!='gap' for r in d['rows']),offsets_tested=list(range(-5,6)),orientations_tested=['declared','opposite'],metadata_rule_exceptions=0,opposite_orientation_matches=0,nonunique_offset_matches=0,discovery_resources=first['resources'],confirmation_resources=d['resources'],baseline_affected_bases=sum(r['length'] for r in d['rows'] if not r['match']),hypothesis_document_sha256=hashlib.sha256((p/'hypothesis_before_confirmation.md').read_bytes()).hexdigest())
(p/'validation.json').write_text(json.dumps(summary,indent=2)+'\n')
files=sorted(x for x in p.iterdir() if x.is_file() and x.name!='artifact_hashes.tsv')
for x in files:
    if x.suffix in ('.md','.py','.tsv','.json'):
        assert '\u2014' not in x.read_text(), x.name
table('artifact_hashes.tsv',['file','sha256','bytes'],[dict(file=x.name,sha256=hashlib.sha256(x.read_bytes()).hexdigest(),bytes=x.stat().st_size) for x in files])
print(json.dumps(summary,indent=2))
print('summary',sorted(counts.items()))
print('cut unique',len({(r['hap'],r['component']) for r in d['rows'] if r['category']=='cut'}))
