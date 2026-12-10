"""Independent checks of interval paths, joins, coverage, exact counts and summaries."""
import collections,csv,gzip,hashlib,json,re
from splice import O,P,table,intervals,write_table

def main():
 manifest=json.loads((O/'remote_manifest.json').read_text());sjfiles=[r for r in manifest['files'] if r['kind']=='SJ.out.tab']
 assert len(sjfiles)==72 and len({r['sample'] for r in sjfiles})==72
 assert all(r['status']=='available' and r['size']>0 and len(r['sha256'])==64 for r in manifest['files'])
 assert all(all(x.startswith('HAP1_') for x in r['seqids']) for r in sjfiles)
 meta={r['sample']:r for r in sjfiles}
 assert len({(r['genotype'],r['time'],r['condition']) for r in sjfiles})==24
 assert set(collections.Counter((r['genotype'],r['time'],r['condition']) for r in sjfiles).values())=={3}
 mapping=table(O/'junction_mapping.tsv');keys={r['junction'] for r in mapping}
 original={r['transcript']:r for r in table(P/'transcript_structure_followup/affected_transcripts.tsv') if r['assembly']=='PI494237_hap1'}
 # Direct actual-GTF binding, not merely trust earlier matching flag.
 gtf=P/'rna_annotation_impact/inputs/ref__HAP1.gtf'
 actual=collections.defaultdict(lambda:collections.defaultdict(set))
 with open(gtf) as f:
  for line in f:
   if line.startswith('#'):continue
   v=line.rstrip().split('\t')
   if len(v)!=9 or v[2] not in ('exon','CDS'):continue
   tx=re.search(r'transcript_id "([^"]+)"',v[8])
   if tx and tx.group(1) in original:actual[tx.group(1)][v[2]].update(range(int(v[3]),int(v[4])+1))
 for tx,r in original.items():
  for typ,col in [('exon','exon_intervals'),('CDS','CDS_intervals')]:
   expected={b for a,z in intervals(r[col]) for b in range(a,z+1)}
   assert expected==actual[tx][typ],(tx,typ)
 for r in mapping:
  a,b=int(r['start']),int(r['end']);typ='CDS' if r['role']=='CDS' else 'exon';bases=actual[r['transcript']][typ]
  assert not set(range(a,b+1))&bases and a-1 in bases and b+1 in bases
  assert int(r['strand'])==(1 if original[r['transcript']]['strand']=='+' else 2)
 for r in table(O/'events.tsv'):
  if r['relation']=='fully_exon_covered_CDS_intron':
   a,b=map(int,r['CDS_intron'].split('-'));assert set(range(a,b+1))<=actual[r['transcript']]['exon'] and not r['exon_introns']
 raw=json.loads((O/'target_records.json').read_text())
 observed={(r['sample'],':'.join(map(str,r['sj'][:4]))):r['sj'] for r in raw}
 assert len(observed)==len(raw)
 with gzip.open(O/'junction_sample_counts.tsv.gz','rt') as f:rows=list(csv.DictReader(f,delimiter='\t'))
 assert len(rows)==len(keys)*72 and len({(r['sample'],r['junction']) for r in rows})==len(rows)
 positives=collections.Counter();reported=0
 for r in rows:
  k=(r['sample'],r['junction']);assert r['junction'] in keys and r['sample'] in meta
  assert r['condition']==('well-watered' if r['sample'].split('_')[0].endswith('C') else 'drought')
  if k in observed:
   v=observed[k];assert [int(r[x]) for x in ['motif','annotated','unique','multi','max_overhang']]==v[4:];reported+=1
  else:assert r['status']=='not_reported' and r['unique']=='0' and r['multi']=='0'
  for threshold in (1,3,5):
   if int(r['unique'])>=threshold:positives[(r['sample'],r['junction'],threshold)]=1
 roles={role:{r['junction'] for r in mapping if r['role']==role} for role in ['CDS','exon']}
 for r in table(O/'group_summary.tsv'):
  ss=[s for s,m in meta.items() if all(str(m[x])==r[x] for x in ['genotype','time','condition'])];js=roles[r['role']];t=int(r['threshold'])
  ns=[sum(positives[s,j,t] for s in ss) for j in js]
  assert int(r['positive_sample_junctions'])==sum(ns)
  assert int(r['junctions_any_sample'])==sum(n>0 for n in ns)
  assert int(r['junctions_at_least_two_labelled_reps'])==sum(n>=2 for n in ns)
 priorities={r['gene']:r for r in table(O/'gene_priorities.tsv')}
 expected=collections.defaultdict(set)
 for r in table(P/'rna_annotation_impact/HEB_exposed_results.tsv'):
  if r['result'] in ('P37','D','P55') and r['tested']=='True' and float(r['p_value'])<0.05:
   for g in r['pair'].split('|'):
    if g in priorities:expected[g].add(r['result']+':'+r['time']+':'+r['pair'])
 for g,r in priorities.items():assert set(filter(None,r['HEB_significant'].split(';')))==expected[g]
 assert len(priorities)==981 and len(original)==1059
 logs=json.loads((O/'log_evidence.json').read_text())
 assert len({r['sample'] for r in logs if r['text']=='ALL DONE!'})==72
 assert {r['text'] for r in logs if r['text'].startswith('STAR version=')}=={'STAR version=2.7.10b'}
 out=dict(status='PASS',synthetic_tests=7,actual_GTF_transcripts_checked=len(original),junction_sample_rows=len(rows),reported_expected_strand_rows=reported,other_strand_rows=len(raw)-reported,group_summary_rows_checked=len(table(O/'group_summary.tsv')),HEB_genes_with_main_significance=sum(bool(v) for v in expected.values()),biological_scope_check='P37 reference accession foregrounded; C is well-watered; no marker/enrichment/count result regenerated',actual_GTF_sha256=hashlib.sha256(gtf.read_bytes()).hexdigest())
 (O/'verification.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))

if __name__=='__main__':main()
