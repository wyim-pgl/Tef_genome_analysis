#!/usr/bin/env python3
"""Recheck collected evidence; independently merge inclusive query intervals."""
import csv
import datetime as dt
import hashlib
import importlib.util
import json
from collections import defaultdict
from pathlib import Path
import re

R = Path(__file__).resolve().parent
S = R.parents[2] / 'scripts/genome_comparison'
spec = importlib.util.spec_from_file_location('summary', S/'repeat_summary.py')
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)
manifest = json.loads((R/'frozen_manifest.json').read_text())

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def merge_inclusive(intervals):
    spans = []
    for a,b in sorted(intervals):
        if spans and a <= spans[-1][1]+1:
            spans[-1][1] = max(b,spans[-1][1])
        else:
            spans.append([a,b])
    return sum(b-a+1 for a,b in spans)

results=[]
classes=[]
chromosomes=[]
evidence={}
for i,name in enumerate(['Dabbi.chr.fa','PI494237_hap1.chr.fa']):
    assembly=name[:-len('.chr.fa')]
    d=R/('full_'+name)
    v=json.loads((d/'validated.json').read_text())
    remote=json.loads((d/'remote_evidence.json').read_text())
    assert remote['manifest']==manifest
    assert remote['inputs']=={n:x['sha256'] for n,x in manifest['inputs'].items()}
    for script in ['repeat_run.sbatch','repeat_summary.py']:
        assert remote['scripts'][script]['sha256']==digest(S/script)
    scheduler=(R/'full_accounting_3h_latest.tsv').read_text()
    assert f'6171855_{i}.batch|COMPLETED|0:0|' in scheduler
    assert f'6171855_{i}|COMPLETED|0:0|' in scheduler
    assert (R/f'full_6171855_{i}.slurm.log').read_text().strip()==f'job=6171855 task={i} mode=full complete'
    assert (d/'RepeatMasker.log').read_text().splitlines()[-1]=='done'
    assert v['fasta_sha256']==manifest['inputs'][name]['sha256']
    assert v['rm_out_sha256']==digest(d/(name+'.out'))
    lengths=v['chromosome_lengths']
    assert set(lengths)=={str(n)+s for n in range(1,11) for s in 'AB'}
    assert sum(lengths.values())==manifest['inputs'][name]['bp']==v['denominator_full_chr_bp']
    with (d/(name+'.out')).open() as h:
        rows=list(m.parse_out(h,lengths))
    actual=m.summarize(rows,lengths)
    assert all(v[k]==value for k,value in actual.items())
    assert len(rows)==v['hit_records']
    # Separate implementation does not call the production parser or union function.
    groups=defaultdict(list)
    with (d/(name+'.out')).open() as h:
        for line in h:
            f=line.split()
            if not f or not f[0].isdigit():
                continue
            a,b=int(f[5]),int(f[6])
            assert 1<=a<=b<=lengths[f[4]]
            groups[f[4]].append((a,b))
    assert set(groups)==set(lengths)
    independent={c:merge_inclusive(spans) for c,spans in groups.items()}
    assert sum(independent.values())==v['all_union_bp']
    tbl=(d/(name+'.tbl')).read_text()
    native=int(re.search(r'bases masked:\s+(\d+) bp',tbl)[1])
    assert native==v['all_union_bp']
    assert int(re.search(r'sequences:\s+(\d+)',tbl)[1])==20
    assert int(re.search(r'total length:\s+(\d+)',tbl)[1])==sum(lengths.values())
    cats=v['by_category_union_bp']
    assert int(re.search(r'Total interspersed repeats:\s+(\d+)',tbl)[1])==cats['interspersed']
    assert int(re.search(r'Simple repeats:\s+\d+\s+(\d+)',tbl)[1])+int(re.search(r'Low complexity:\s+\d+\s+(\d+)',tbl)[1])==cats['simple_low_complexity']
    row=dict(assembly=assembly,chromosomes=20,denominator_full_chr_bp=sum(lengths.values()),acgt_bp=v['acgt_bp'],all_union_bp=native,all_percent_full_chr=100*native/sum(lengths.values()))
    for category in ['interspersed','simple_low_complexity','small_RNA','unclassified_candidate','other_repeat']:
        bp=cats.get(category,0)
        row[category+'_union_bp']=bp
        row[category+'_percent_full_chr']=100*bp/sum(lengths.values())
    row.update(hit_records=len(rows),genome_sha256=v['fasta_sha256'],library_sha256=remote['inputs']['PI494237.archival.EDTA.TElib.fa'])
    results.append(row)
    classes.extend(dict(assembly=assembly,classification=c,union_bp=n,percent_full_chr=100*n/sum(lengths.values())) for c,n in v['by_class_union_bp'].items())
    chromosomes.extend(dict(assembly=assembly,chromosome=c,length_bp=lengths[c],union_bp=n) for c,n in independent.items())
    evidence[assembly]=dict(checks='PASS',native_total_matches_independent_union=True,all_20_chromosomes_have_hits=True,hashes={p.name:digest(p) for p in d.iterdir() if p.is_file()},library_and_genomes_match_manifest=True,script_hashes_match_local=True,nonadditive_class_excess_bp=sum(v['by_class_union_bp'].values())-native,nonadditive_category_excess_bp=sum(cats.values())-native)
for filename,rows in [('comparison.tsv',results),('class_unions.tsv',classes),('chromosome_unions.tsv',chromosomes)]:
    with (R/filename).open('w') as h:
        writer=csv.DictWriter(h,fieldnames=list(rows[0]),delimiter='\t')
        writer.writeheader(); writer.writerows(rows)
(R/'final_verification.json').write_text(json.dumps(dict(verified_utc=dt.datetime.now(dt.timezone.utc).isoformat(),results=evidence,scheduler_rule='Extern-only OOM is documented accounting artifact; batch and validated outputs passed. Native class lengths need not equal overlapping class unions.',difference_PI_minus_Dabbi_percentage_points=results[1]['all_percent_full_chr']-results[0]['all_percent_full_chr']),indent=2)+'\n')
print(json.dumps(results,indent=2))
