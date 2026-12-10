"""Descriptive summaries, never model fitting or fragment recounting."""
import csv,gzip,json,collections
from splice import O,P,table,write_table

def main():
 mapping=table(O/'junction_mapping.tsv');events=table(O/'events.tsv')
 keys={r['junction'] for r in mapping}
 roles={role:{r['junction'] for r in mapping if r['role']==role} for role in ['CDS','exon']}
 manifest=json.loads((O/'remote_manifest.json').read_text())
 samples={r['sample']:r for r in manifest['files'] if r['kind']=='SJ.out.tab'}
 raw=json.loads((O/'target_records.json').read_text());observed={};unexpected=[]
 for r in raw:
  sj=r['sj'];j=':'.join(map(str,sj[:4]));k=(r['sample'],j)
  assert k not in observed;observed[k]=sj
  if j not in keys:unexpected.append(dict(sample=r['sample'],seqid=sj[0],start=sj[1],end=sj[2],strand=sj[3],motif=sj[4],annotated=sj[5],unique=sj[6],multi=sj[7],max_overhang=sj[8]))
 write_table(O/'unexpected_strand_records.tsv',unexpected,['sample','seqid','start','end','strand','motif','annotated','unique','multi','max_overhang'])
 def count(s,j):
  if samples[s]['status']!='available':return None
  return observed.get((s,j),[None]*6+[0,0,0])[6]
 fields=['sample','genotype','time','condition','rep','junction','seqid','start','end','strand','status','motif','annotated','unique','multi','max_overhang']
 rectangular=0
 with gzip.open(O/'junction_sample_counts.tsv.gz','wt',newline='') as f:
  w=csv.DictWriter(f,fieldnames=fields,delimiter='\t');w.writeheader()
  for s,meta in samples.items():
   for j in sorted(keys):
    seq,a,b,strand=j.split(':');sj=observed.get((s,j));available=meta['status']=='available'
    row={x:meta[x] for x in fields[:5]};row.update(junction=j,seqid=seq,start=a,end=b,strand=strand,status='reported' if sj else 'not_reported' if available else 'file_missing',motif=sj[4] if sj else '',annotated=sj[5] if sj else '',unique=sj[6] if sj else 0 if available else '',multi=sj[7] if sj else 0 if available else '',max_overhang=sj[8] if sj else '')
    w.writerow(row);rectangular+=1
 groups=collections.defaultdict(list)
 for s,r in samples.items():groups[(r['genotype'],r['time'],r['condition'])].append(s)
 group_rows=[];sample_rows=[];genotype_rows=[]
 for role,js in roles.items():
  for threshold in [1,3,5]:
   for s,meta in samples.items():
    sample_rows.append(dict(sample=s,genotype=meta['genotype'],time=meta['time'],condition=meta['condition'],role=role,threshold=threshold,available=meta['status']=='available',target_junctions=len(js),positive_junctions=sum((count(s,j) or 0)>=threshold for j in js) if meta['status']=='available' else ''))
   for (g,t,c),ss in groups.items():
    available=[s for s in ss if samples[s]['status']=='available']
    ns=[sum((count(s,j) or 0)>=threshold for s in available) for j in js]
    group_rows.append(dict(genotype=g,time=t,condition=c,role=role,threshold=threshold,expected_samples=len(ss),available_samples=len(available),target_junctions=len(js),positive_sample_junctions=sum(ns),junctions_any_sample=sum(n>=1 for n in ns),junctions_at_least_two_labelled_reps=sum(n>=2 for n in ns)))
   for g in ['P37','D','P55']:
    ss=[s for s,r in samples.items() if r['genotype']==g and r['status']=='available']
    pos={j for j in js if any((count(s,j) or 0)>=threshold for s in ss)}
    genotype_rows.append(dict(genotype=g,role=role,threshold=threshold,available_samples=len(ss),target_junctions=len(js),junctions_any_sample=len(pos),genes_any_sample=len({r['gene'] for r in mapping if r['role']==role and r['junction'] in pos})))
 write_table(O/'sample_summary.tsv',sample_rows);write_table(O/'group_summary.tsv',group_rows);write_table(O/'genotype_summary.tsv',genotype_rows)
 event_js=collections.defaultdict(lambda:collections.defaultdict(set))
 gene_js=collections.defaultdict(lambda:collections.defaultdict(set))
 for r in mapping:
  event_js[r['event']][r['role']].add(r['junction']);gene_js[r['gene']][r['role']].add(r['junction'])
 event_rows=[]
 for ev in events:
  for g in ['P37','D','P55']:
   ss=[s for s,r in samples.items() if r['genotype']==g and r['status']=='available']
   for threshold in [1,3,5]:
    cds=any((count(s,j) or 0)>=threshold for s in ss for j in event_js[ev['event']]['CDS'])
    exon=any((count(s,j) or 0)>=threshold for s in ss for j in event_js[ev['event']]['exon'])
    state=('both' if cds and exon else 'CDS_only' if cds else 'exon_only' if exon else 'neither_reported') if ev['relation']=='partial_boundary_shift' else ('CDS_splicing_reported' if cds else 'CDS_not_reported_retention_unassessable')
    event_rows.append(dict(event=ev['event'],gene=ev['gene'],genotype=g,threshold=threshold,relation=ev['relation'],state=state))
 write_table(O/'event_support.tsv',event_rows)
 impact=P/'rna_annotation_impact'
 write_table(O/'other_gene_flags.tsv',table(impact/'other_gene_overlaps.tsv'))
 de=collections.defaultdict(set);heb=collections.defaultdict(set);trip=collections.defaultdict(set)
 for r in table(impact/'DE_exposed_ids.tsv'):
  if r['DE']=='True':de[r['gene']].add(r['genotype']+':'+r['time'])
 for r in table(impact/'HEB_exposed_results.tsv'):
  if r['p_field'] in ('padj_T2','padj_T3') and r['tested']=='True' and float(r['p_value'])<0.05:
   for g in r['pair'].split('|'):heb[g].add(r['result']+':'+r['time']+':'+r['pair'])
 for r in table(impact/'triplet_exposed_ids.tsv'):
  if r['all3_DE']=='True':
   for g in [r['teffA'],r['teffB']]:trip[g].add(':'.join(r[x] for x in ['genotype','time','ecurv','teffA','teffB']))
 priorities=[]
 for r in table(impact/'gene_exposure.tsv'):
  g=r['gene'];row=dict(r)
  row.update(DE_main=';'.join(sorted(de[g])),HEB_significant=';'.join(sorted(heb[g])),triplet_all3_DE=';'.join(sorted(trip[g])))
  key=bool(de[g] or heb[g] or trip[g]);row['key_result']=key
  for genotype in ['P37','D','P55']:
   ss=[s for s,m in samples.items() if m['genotype']==genotype and m['status']=='available']
   for role in ['CDS','exon']:
    row[genotype+'_'+role+'_junctions_unique_ge3']=sum(any((count(s,j) or 0)>=3 for s in ss) for j in gene_js[g][role])
  supported=row['P37_CDS_junctions_unique_ge3']+row['P37_exon_junctions_unique_ge3']>0
  row['priority']='1_P37_supported_key_novel' if key and supported and int(r['novel_gene_union_bp'])>0 else '2_other_key_result' if key else '3_other_affected'
  row['both_paths_same_event_P37_ge3']=any(e['gene']==g and e['genotype']=='P37' and e['threshold']==3 and e['state']=='both' for e in event_rows)
  priorities.append(row)
 priorities.sort(key=lambda r:(r['priority'],not r['both_paths_same_event_P37_ge3'],not bool(r['other_overlapping_genes']),r['gene']))
 write_table(O/'gene_priorities.tsv',priorities)
 ann=collections.Counter()
 for (s,j),sj in observed.items():
  if j in keys:
   for role,js in roles.items():
    if j in js:ann[(role,sj[5],sj[4])]+=1
 write_table(O/'annotation_motif_summary.tsv',[dict(role=k[0],annotated=k[1],motif=k[2],reported_sample_junctions=v) for k,v in sorted(ann.items())])
 summary=dict(expected_samples=len(samples),available_samples=sum(r['status']=='available' for r in samples.values()),missing_files=[r['path'] for r in manifest['files'] if r['status']!='available'],target_junctions=len(keys),role_junctions={k:len(v) for k,v in roles.items()},shared_role_junctions=len(roles['CDS']&roles['exon']),rectangular_rows=rectangular,extracted_records=len(raw),unexpected_strand_records=len(unexpected),transcripts=len({r['transcript'] for r in mapping}),genes=len(gene_js),events_by_relation=dict(collections.Counter(r['relation'] for r in events)),priorities=dict(collections.Counter(r['priority'] for r in priorities)),P37_ge3_event_states=dict(collections.Counter(r['state'] for r in event_rows if r['genotype']=='P37' and r['threshold']==3)))
 (O/'summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))

if __name__=='__main__':main()
