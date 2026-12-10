#!/usr/bin/env python3
"""Independent raw-PAF arithmetic, collection hashes, and biological sanity checks."""
import csv
import hashlib
import json
from pathlib import Path
import re
from collections import Counter
import sys

root=Path(sys.argv[1])
report={}
for kind, expected in [('own',24719),('dabbi',26847)]:
    work=root/kind
    meta=json.loads((work/'summary.json').read_text())
    prep=json.loads((work/'preparation.json').read_text())
    assert hashlib.sha256((work/'alignments.paf').read_bytes()).hexdigest()==meta['inputs']['paf']['sha256']
    assert (work/'COMPLETE').exists()
    def load(name):
        with (work/name).open() as f:return list(csv.DictReader(f,delimiter='\t'))
    query=load('query_summary.tsv'); mappings=load('mappings.tsv')
    assert len(query)==expected==prep['candidates']
    assert len({r['gene'] for r in query})==expected
    assert sum(Counter(r['status'] for r in query).values())==expected
    assert dict(Counter(r['status'] for r in query))==meta['query_status_counts']
    supported=set(); confident=set(); raw_n=0
    with (work/'alignments.paf').open() as f:
        for line, row in zip(f,mappings):
            raw_n+=1
            c=line.split(); tags={x.split(':',2)[0]:x.split(':',2)[2] for x in c[12:]}
            count=Counter()
            for n,op in re.findall(r'(\d+)([=XIDN])',tags['cg']):count[op]+=int(n)
            identity=count['=']/(count['=']+count['X']+count['I']+count['D'])
            coverage=(int(c[3])-int(c[2]))/int(c[1])
            assert c[0]==row['gene'] and c[4]==row['strand'] and c[5]==row['target']
            assert identity==float(row['identity']) and coverage==float(row['qcov'])
            if coverage>=.95 and identity>=.95:
                supported.add(c[0])
                if 20<=int(c[11])<255:confident.add(c[0])
        assert not f.readline(), 'unparsed raw records'
    with (work/'alignments.paf').open() as f: total_raw=sum(1 for _ in f)
    assert total_raw==raw_n==len(mappings)==meta['mapping_records']
    assert len(supported)==meta['high_support_queries']
    assert len(confident)==meta['high_support_mapq20_queries']
    assert {r['gene'] for r in query if int(r['high_support_loci'])>0}==supported
    assert {r['gene'] for r in query if int(r['high_support_mapq20_loci'])>0}==confident
    assert all(int(r['cds_length'])>0 for r in query) and prep['missing_CDS']==0
    internal=[r for r in query if int(r['internal_stops'])>0]
    assert len(internal)==(104 if kind=='own' else 0)
    high=[r for r in mappings if r['high_support']=='1']
    assigned=[r for r in high if r['same_chr']!='NA']
    assert assigned and any(r['same_chr']=='1' for r in assigned)
    report[kind]=dict(validated=True, candidates=expected, high_support_queries=len(supported),
        high_support_mapq20_queries=len(confident), candidate_internal_stop_flags=len(internal),
        internal_stop_candidates_high_support=sum(r['gene'] in supported for r in internal),
        high_support_mapping_orientation=dict(Counter(r['strand'] for r in high)),
        high_support_assigned_mappings=len(assigned), high_support_same_chr_mappings=sum(r['same_chr']=='1' for r in assigned),
        high_support_same_subgenome_mappings=sum(r['same_subgenome']=='1' for r in assigned),
        high_support_unplaced_mappings=sum(r['target_chr']=='NA' for r in high),
        high_support_annotated_gene_span_overlap=sum(bool(r['overlapping_annotated_genes']) for r in high),
        secondary_records=sum(r['mapping_type']=='S' for r in mappings),
        duplicate_records=sum(int(r['duplicate_records']) for r in query),
        queries_at_secondary_reporting_cap=sum(n>=100 for n in Counter(r['gene'] for r in mappings if r['mapping_type']=='S').values()))
report['limits']='Sanity checks, not marker/functional validation. No gene absence, unique orthology, or validated SV/PAV claims. Secondary reporting finite: -N100 -p0.5; other alignments remain possible.'
with (root/'validation.json').open('x') as f:json.dump(report,f,indent=2);f.write('\n')
print(json.dumps(report,indent=2))
