from pathlib import Path
import json,csv,hashlib
O=Path(__file__).resolve().parent
r=json.loads((O/'result.json').read_text());cfg=json.loads((O/'config.json').read_text())
assert r['status']=='complete' and r['total_query_records']<=cfg['cap_records'] and r['elapsed_seconds']<cfg['cap_seconds']
assert r['total_query_records']==sum(q['records'] for q in r['queries'])
assert all(q['status']=='complete' for q in r['queries'])
assert [s['sample'] for s in r['samples']]==cfg['samples']
keys=['novel_fragments','also_retained_same_gene','only_novel_relative_same_gene','other_gene_overlap','other_gene_same_strand','other_gene_opposite_strand','all_NH1','any_NH_gt1','any_NH_missing','any_secondary','any_supplementary','any_qcfail','any_duplicate_flag','missing_mapped_mate','unmapped_mate_unretrieved','unpaired','NH1_primary_complete_pair_novel','NH1_primary_complete_pair_only_novel']
rows=[];summ=[];junctions=[];flags=[];coverage=[]
for s in r['samples']:
    assert s['status']=='complete' and set(s['gene_counts'])==set(cfg['targets'])
    assert s['input_metadata']==s['input_metadata_after']
    assert s['missing_mapped_mate_qnames']==s['unmapped_mate_qnames']==s['unpaired_qnames']==0
    assert sum(s['NH_record_counts'].values())==sum(s['raw_flag_counts'].values())==s['retrieved_distinct_alignments']
    assert sum(s['MAPQ_record_counts'].values())==s['retrieved_distinct_alignments']
    expected={(ch,a,b) for ch,xs in cfg['queries'].items() for a,b in xs}
    actual={tuple(t) for q in r['queries'] if q['sample']==s['sample'] and q['phase']=='novel' for t in q['intervals']}
    assert expected==actual
    totals=dict(sample=s['sample'],genes_queried=127,genes_with_novel=0,genes_with_only_novel=0,novel_qnames=s['novel_qnames'],query_records=s['total_query_records'])
    totals.update({k:0 for k in keys})
    for g,v in s['gene_counts'].items():
        row=dict(sample=s['sample'],gene=g,status='complete',**{k:v.get(k,0) for k in keys});rows.append(row)
        assert row['novel_fragments']==row['also_retained_same_gene']+row['only_novel_relative_same_gene']
        assert row['all_NH1']+row['any_NH_gt1']==row['novel_fragments'] # no missing NH in this observed pilot
        assert row['NH1_primary_complete_pair_only_novel']<=row['NH1_primary_complete_pair_novel']<=row['novel_fragments']
        assert row['other_gene_overlap']<=row['other_gene_same_strand']+row['other_gene_opposite_strand']
        for k in keys:totals[k]+=row[k]
        totals['genes_with_novel']+=row['novel_fragments']>0
        totals['genes_with_only_novel']+=row['only_novel_relative_same_gene']>0
        coverage.append(dict(sample=s['sample'],gene=g,seqid=cfg['targets'][g]['seqid'],all_novel_intervals_queried=True,mapped_mates_resolved=True,status='novel_bases_observed' if row['novel_fragments'] else 'no_novel_base_overlap_observed'))
    summ.append(totals)
    for category,name in [('raw_flag_counts','SAM_flag'),('NH_record_counts','NH'),('MAPQ_record_counts','MAPQ')]:
        flags.extend(dict(sample=s['sample'],category=name,value=k,distinct_retrieved_alignment_records=v) for k,v in s[category].items())
    for key,count in s['junction_coordinate_fragment_counts'].items():junctions.append(dict(sample=s['sample'],junction_1based_inclusive=key,selected_fragment_QNAME_count=count,strand_scope='coordinate_only'))
def write(name,rs):
    with open(O/name,'w') as f:
        w=csv.DictWriter(f,fieldnames=list(rs[0]),delimiter='\t');w.writeheader();w.writerows(rs)
write('gene_fragment_counts.tsv',rows);write('sample_summary.tsv',summ);write('coverage.tsv',coverage);write('alignment_categories.tsv',flags)
if junctions:write('junction_coordinate_support.tsv',junctions)
verification=dict(status='PASS',genes=127,samples=3,gene_sample_rows=len(rows),predeclared_interval_count=len(expected),regional_records=r['total_query_records'],all_mapped_mates_resolved=True,no_unmapped_mates=True,remote_BAM_and_BAI_stat_unchanged=True,all_queries_complete=True,elapsed_seconds=r['elapsed_seconds'],notes='Aggregation invariants and complete query coverage checked locally; no BAM replay or independent read-level audit. Eight synthetic tests ran before extraction.')
(O/'verification.json').write_text(json.dumps(verification,indent=2)+'\n')
print(json.dumps(verification,indent=2))
