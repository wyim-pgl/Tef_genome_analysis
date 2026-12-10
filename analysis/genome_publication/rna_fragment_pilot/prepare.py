from pathlib import Path
import csv,re,json,hashlib
from collections import defaultdict
from core import merge,subtract
O=Path(__file__).resolve().parent;P=O.parent
sources=[P/'rna_splice_evidence/gene_priorities.tsv',P/'rna_annotation_impact/gene_exposure.tsv',P/'rna_annotation_impact/inputs/ref__HAP1.gtf',P/'rna_splice_evidence/junction_mapping.tsv']
def table(p):return list(csv.DictReader(open(p),delimiter='\t'))
def fmt(xs):return ','.join('%d-%d'%(a+1,b) for a,b in xs)
selected=[r for r in table(sources[0]) if r['priority']=='1_P37_supported_key_novel'];assert len(selected)==127
ex=defaultdict(list);meta={}
for line in open(sources[2]):
    if line.startswith('#'):continue
    v=line.rstrip().split('\t')
    if len(v)!=9 or v[2]!='exon':continue
    g=re.search(r'gene_id "([^"]+)"',v[8]).group(1)
    ex[g].append((int(v[3])-1,int(v[4])));meta[g]=(v[0],v[6])
exposure={r['gene']:r for r in table(sources[1])};targets={};rows=[]
for r in selected:
    g=r['gene'];a=exposure[g];assert all(a[k]==r[k] for k in a)
    novel=[(int(x.split('-')[0])-1,int(x.split('-')[1])) for x in r['novel_intervals'].split(',') if x]
    full=merge(ex[g]);retained=subtract(full,novel)
    assert sum(b-a for a,b in novel)==int(r['novel_gene_union_bp']) and not subtract(novel,full)
    targets[g]=dict(seqid=meta[g][0],strand=meta[g][1],novel=novel,retained=retained)
    rows.append(dict(gene=g,seqid=meta[g][0],strand=meta[g][1],novel_intervals_1based=fmt(novel),retained_gene_exon_union_1based=fmt(retained),actual_gene_exon_union_1based=fmt(full)))
with open(O/'predeclared_genes.tsv','w') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
queries=defaultdict(list)
for t in targets.values():queries[t['seqid']]+=t['novel']
queries={ch:merge(xs) for ch,xs in queries.items()}
config=dict(samples=['P37_2_Rep2','D_0_Rep1','P55C_3_Rep3'],targets=targets,queries=queries,gtf_sha256=hashlib.sha256(sources[2].read_bytes()).hexdigest(),cap_records=2000000,cap_seconds=1800,cap_bytes=4*1024**3,cpus=2,junctions=[r for r in table(sources[3]) if r['gene'] in targets])
(O/'config.json').write_text(json.dumps(config,indent=2)+'\n')
(O/'input_metadata.json').write_text(json.dumps([dict(path=str(p),bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in sources],indent=2)+'\n')
with open(O/'query_intervals.tsv','w') as f:
    f.write('seqid\tstart_1based\tend_inclusive\n')
    for ch,xs in sorted(queries.items()):
        for a,b in xs:f.write('%s\t%d\t%d\n'%(ch,a+1,b))
print('predeclared',len(targets),'genes',sum(map(len,queries.values())),'intervals',sum(b-a for xs in queries.values() for a,b in xs),'bp')
