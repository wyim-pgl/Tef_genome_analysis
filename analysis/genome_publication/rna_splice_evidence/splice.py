"""Target intron derivation. Standard library only; imports have no side effects."""
from pathlib import Path
import csv, json, hashlib
O=Path(__file__).resolve().parent
P=O.parent

def table(path):
 with open(path,newline='') as f:return list(csv.DictReader(f,delimiter='\t'))

def write_table(path, rows, fields=None):
 rows=list(rows)
 if fields is None:fields=list(rows[0])
 with open(path,'w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=fields,delimiter='\t');w.writeheader();w.writerows(rows)

def intervals(s):return [tuple(map(int,x.split('-'))) for x in s.split(',') if x]

def introns(segments):
 merged=[]
 for a,b in sorted(segments):
  if not 1<=a<=b:raise ValueError('Invalid inclusive interval')
  if merged and a<=merged[-1][1]+1:merged[-1]=(merged[-1][0],max(b,merged[-1][1]))
  else:merged.append((a,b))
 return [(left[1]+1,right[0]-1) for left,right in zip(merged,merged[1:])]

def overlap(a,b):return max(a[0],b[0])<=min(a[1],b[1])

def discrepancies(cds,exons,extra):
 ei=introns(exons);out=[]
 for ci in introns(cds):
  if not any(overlap(ci,x) for x in extra):continue
  equivalent=[e for e in ei if overlap(ci,e)]
  if ci in equivalent:raise ValueError('Affected intron unexpectedly identical')
  if not equivalent and not any(a<=ci[0] and b>=ci[1] for a,b in exons):raise ValueError('No equivalent gap, but intron not fully exon-covered')
  out.append((ci,'partial_boundary_shift' if equivalent else 'fully_exon_covered_CDS_intron',equivalent))
 return out

def target_key(seqid,interval,strand):
 if strand not in ['+','-']:raise ValueError('Unknown annotation strand')
 return (seqid,*interval,1 if strand=='+' else 2)

def parse_sj(line):
 f=line.strip().split('\t')
 if len(f)!=9:raise ValueError('SJ requires nine columns')
 r=(f[0],*map(int,f[1:]))
 if not (1<=r[1]<=r[2] and r[3] in (0,1,2) and r[4] in range(7) and r[5] in (0,1) and min(r[6:])>=0):raise ValueError('Invalid SJ values')
 return r

def prepare():
 sources=[P/'transcript_structure_followup/affected_transcripts.tsv']
 sources += [P/'rna_annotation_impact'/x for x in ['affected_transcripts_actual.tsv','gene_exposure.tsv','DE_exposed_ids.tsv','HEB_exposed_results.tsv','triplet_exposed_ids.tsv','other_gene_overlaps.tsv']]
 sources.append(P/'rna_annotation_impact/inputs/ref__HAP1.gtf')
 hashes=[dict(path=str(p),bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in sources]
 (O/'local_input_hashes.json').write_text(json.dumps(hashes,indent=2)+'\n')
 actual={r['transcript']:r for r in table(sources[1])}
 mapping=[];events=[];seen=set()
 for r in table(sources[0]):
  if r['transcript'] not in actual:continue
  a=actual[r['transcript']];seen.add(r['transcript'])
  assert a['seqid']=='HAP1_'+r['seqid'] and a['gene']==r['gene'] and a['strand']==r['strand'] and a['actual_exon_match']=='True'
  ds=discrepancies(intervals(r['CDS_intervals']),intervals(r['exon_intervals']),intervals(a['extra_intervals']))
  assert len(ds)==int(r['CDS_intron_fully_retained_count'])+int(r['CDS_intron_boundary_extended_count'])
  for ci,kind,ei in ds:
   event=f"{r['transcript']}:{ci[0]}-{ci[1]}"
   events.append(dict(event=event,gene=r['gene'],transcript=r['transcript'],seqid=a['seqid'],strand=r['strand'],relation=kind,CDS_intron=f'{ci[0]}-{ci[1]}',exon_introns=','.join(f'{x}-{y}' for x,y in ei)))
   for role,ints in [('CDS', [ci]),('exon',ei)]:
    for pair in ints:
     key=target_key(a['seqid'],pair,r['strand'])
     mapping.append(dict(junction=':'.join(map(str,key)),seqid=key[0],start=key[1],end=key[2],strand=key[3],role=role,event=event,gene=r['gene'],transcript=r['transcript'],relation=kind))
 assert seen==set(actual)
 write_table(O/'events.tsv',events);write_table(O/'junction_mapping.tsv',mapping)
 keys=sorted({(r['seqid'],r['start'],r['end'],r['strand']) for r in mapping})
 (O/'targets.json').write_text(json.dumps(keys)+'\n')
 print('transcripts',len(seen),'events',len(events),'unique junctions',len(keys))

if __name__=='__main__':prepare()
