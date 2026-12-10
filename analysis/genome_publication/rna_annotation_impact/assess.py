"""Structural exposure only; stdlib; all intervals 1-based inclusive."""
from pathlib import Path
from collections import defaultdict
import csv,re,json,hashlib,math
O=Path(__file__).resolve().parent; I=O/'inputs'; ROOT=O.parents[2]
def rows(p,sep=','): return list(csv.DictReader(open(p),delimiter=sep))
def table(name,data):
    if not data: return
    with open(O/name,'w') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]),delimiter='\t');w.writeheader();w.writerows(data)
def merge(xs):
    out=[]
    for a,b in sorted(xs):
        if out and a<=out[-1][1]+1: out[-1]=(out[-1][0],max(b,out[-1][1]))
        else: out.append((a,b))
    return out
def sub(xs,ys):
    out=[]
    for a,b in merge(xs):
        for c,d in merge(ys):
            if d<a: continue
            if c>b: break
            if c>a: out.append((a,c-1))
            a=max(a,d+1)
            if a>b: break
        if a<=b: out.append((a,b))
    return out
def inter(xs,ys): return sub(xs,sub(xs,ys))
def bp(xs): return sum(b-a+1 for a,b in merge(xs))
def fmt(xs): return ','.join('%s-%s'%x for x in merge(xs))
def parse(s): return [tuple(map(int,x.split('-'))) for x in s.split(',') if x]
def finite(v):
    try:return math.isfinite(float(v))
    except (ValueError,TypeError):return False
assert sub([(1,10)],[(3,4),(8,12)])==[(1,2),(5,7)]
assert inter([(1,10)],[(3,4),(8,12)])==[(3,4),(8,10)]
manifest=json.loads((O/'input_manifest.json').read_text())
remotehash={x.split()[1]:x.split()[0] for x in (I/'remote_hashes.txt').read_text().splitlines()}
for x in manifest: assert x['sha256']==remotehash[x['remote']]==hashlib.sha256((O/x['local']).read_bytes()).hexdigest()
affected_path=ROOT/'analysis/genome_publication/transcript_structure_followup/affected_transcripts.tsv'
affected=rows(affected_path,'\t'); affected=[r for r in affected if r['assembly']=='PI494237_hap1']; bad={r['transcript']:r for r in affected}
ex=defaultdict(list); cds=defaultdict(list); meta={}; genes=defaultdict(list); exon_rows=0
for line in open(I/'ref__HAP1.gtf'):
    if line.startswith('#'):continue
    c=line.rstrip().split('\t')
    if c[2] not in ['exon','CDS']:continue
    a=dict(re.findall(r'(\w+) "([^"]*)"',c[8]));t=a['transcript_id'];g=a['gene_id'];m=(g,c[0],c[6])
    assert t not in meta or meta[t]==m
    meta[t]=m
    (ex if c[2]=='exon' else cds)[t].append((int(c[3]),int(c[4])))
    exon_rows+=c[2]=='exon'
for t,(g,ch,s) in meta.items():genes[g].append(t)
# Verify complete exon/CDS equivalence to supplied GFF, including clean isoforms.
gff=ROOT/'box_data/Reference  Genome/teff.gff3'; gx=defaultdict(list);gc=defaultdict(list)
for line in open(gff):
    if line.startswith('#'):continue
    c=line.rstrip().split('\t')
    if len(c)!=9 or not c[0].startswith(('Teff1','un1h')) or c[2] not in ['exon','CDS']:continue
    a=dict(v.split('=',1) for v in c[8].split(';') if '=' in v)
    for t in a['Parent'].split(','):
        assert meta[t][1:]==('HAP1_'+c[0],c[6])
        (gx if c[2]=='exon' else gc)[t].append((int(c[3]),int(c[4])))
assert set(gx)==set(ex) and set(gc)==set(cds)
mismatch=[dict(transcript=t,gff_exons=str(sorted(gx[t])),gtf_exons=str(sorted(ex[t])),gff_CDS=str(sorted(gc[t])),gtf_CDS=str(sorted(cds[t]))) for t in ex if sorted(gx[t])!=sorted(ex[t]) or sorted(gc[t])!=sorted(cds[t])]
table('GFF_GTF_coordinate_differences.tsv',mismatch)
assert all(merge(gx[t])==merge(ex[t]) for t in ex), 'exon coverage changed'
assert all(merge(gc[t])==merge(cds[t]) for t in ex), 'CDS union changed'
print('GFF GTF differing record paths',len(mismatch))
clean=set()
for t in ex:
    envelope=[(min(a for a,b in cds[t]),max(b for a,b in cds[t]))]
    extra=sub(inter(ex[t],envelope),cds[t]);missing=sub(cds[t],ex[t])
    assert not missing
    if not extra:clean.add(t)
    else:assert t in bad and extra==merge(parse(bad[t]['extra_exonic_intervals']))
assert set(ex)-clean==set(bad)
extras=defaultdict(list);txrows=[]
for t,r in bad.items():
    g,ch,s=meta[t];assert g==r['gene'] and ch=='HAP1_'+r['seqid'] and s==r['strand']
    assert merge(ex[t])==merge(parse(r['exon_intervals']))
    z=parse(r['extra_exonic_intervals']);assert not sub(z,ex[t]);extras[g]+=z
    txrows.append(dict(transcript=t,gene=g,seqid=ch,strand=s,extra_intervals=fmt(z),extra_bp=bp(z),actual_exon_match=True))
gunion={g:merge([x for t in ts for x in ex[t]]) for g,ts in genes.items()}
bychr=defaultdict(list)
for g,ts in genes.items():bychr[meta[ts[0]][1]].append(g)
grows=[];overlaps=[];newset=set();novel={}
for g,z in sorted(extras.items()):
    z=merge(z);ts=genes[g];ch=meta[ts[0]][1]
    cleanex=merge([x for t in ts if t in clean for x in ex[t]])
    notclean=sub(z,cleanex)
    # Diagnostic coordinate subtraction only, not a proposed biological repair.
    retained=merge([x for t in ts for x in sub(ex[t],parse(bad[t]['extra_exonic_intervals']) if t in bad else [])])
    new=sub(gunion[g],retained);novel[g]=new
    if new:newset.add(g)
    other=[]
    for h in bychr[ch]:
        if h==g:continue
        ov=inter(z,gunion[h])
        if ov:
            other.append(h);overlaps.append(dict(gene=g,other_gene=h,seqid=ch,overlap_intervals=fmt(ov),overlap_bp=bp(ov),novel_overlap_bp=bp(inter(new,gunion[h])),same_strand=meta[ts[0]][2]==meta[genes[h][0]][2]))
    grows.append(dict(gene=g,seqid=ch,affected_transcripts=';'.join(t for t in ts if t in bad),clean_transcripts=';'.join(t for t in ts if t in clean),extra_union_bp=bp(z),covered_by_clean_bp=bp(inter(z,cleanex)),not_covered_by_clean_bp=bp(notclean),novel_gene_union_bp=bp(new),extra_intervals=fmt(z),novel_intervals=fmt(new),other_overlapping_genes=';'.join(other)))
E=set(extras)
counts=rows(I/'hap1_quant__teff_hap1_counts_s0.tsv','\t');print('count columns',list(counts[0])[:8]); key=list(counts[0])[0];C={r[key] for r in counts};assert len(C)==len(counts) and C==set(genes)
DE={g:rows(I/('de_simple__DE_simple_'+g+'.csv')) for g in ['D','P37','P55']}
stats=[];detail=[]
for g,rr in DE.items():
    assert len({r['gene'] for r in rr})==len(rr) and {r['gene'] for r in rr}<=C
    for t in ['T2','T3']:
        tested={r['gene'] for r in rr if finite(r['padj_'+t])}
        hit={r['gene'] for r in rr if finite(r['padj_'+t]) and float(r['padj_'+t])<.05 and abs(float(r['lfc_'+t]))>=1}
        stats.append(dict(genotype=g,time=t,rows=len(rr),tested_padj=len(tested),DE=len(hit),exposed_tested=len(E&tested),exposed_DE=len(E&hit),novel_tested=len(newset&tested),novel_DE=len(newset&hit)))
        for r in rr:
            if r['gene'] in E:detail.append(dict(genotype=g,time=t,gene=r['gene'],tested=r['gene'] in tested,DE=r['gene'] in hit,lfc=r['lfc_'+t],padj=r['padj_'+t],novel_union=r['gene'] in newset))
pairs=[line.strip().split('\t') for line in open(I/'jcvi_AB__AB_homoeolog_pairs.tsv')]; assert all(len(p)==2 for p in pairs)
assert len({a for a,b in pairs})==len(pairs)==len({b for a,b in pairs})
P={'|'.join(p):p for p in pairs};assert all(set(p)<=C for p in pairs)
pairrows=[dict(pair=p,A=a,B=b,A_exposed=a in E,B_exposed=b in E,A_novel=a in newset,B_novel=b in newset) for p,(a,b) in P.items() if a in E or b in E]
ps=[];pd=[]
for label,file in [('P2','heb_v3__P2_HEB_bias_corrected.csv')]+[(g,'heb_p3_did__P3_simple_'+g+'.csv') for g in DE]:
    rr=rows(I/file);assert len({r['pair'] for r in rr})==len(rr) and {r['pair'] for r in rr}<=set(P)
    for t in (['pooled'] if label=='P2' else ['T2','T3']):
        fld='p_vs_sim' if label=='P2' else 'padj_'+t
        for scope in (['all','clean'] if label=='P2' else ['all']):
            ss=[r for r in rr if scope=='all' or r['clean']=='TRUE'];tested=[r for r in ss if finite(r[fld])]
            exposed=lambda r:any(x in E for x in P[r['pair']])
            ps.append(dict(result=label,time=t,scope=scope,rows=len(ss),tested=len(tested),exposed_rows=sum(exposed(r) for r in ss),exposed_tested=sum(exposed(r) for r in tested),significant_padj=sum(float(r[fld])<.05 for r in tested) if label!='P2' else 'not_in_file',exposed_significant_padj=sum(exposed(r) and float(r[fld])<.05 for r in tested) if label!='P2' else 'not_in_file'))
            for r in ss:
                if exposed(r):pd.append(dict(result=label,time=t,scope=scope,pair=r['pair'],tested=finite(r[fld]),p_field=fld,p_value=r[fld],A_exposed=P[r['pair']][0] in E,B_exposed=P[r['pair']][1] in E))
tr=rows(I/'mcscan_ecurv__triplets.tsv','\t');assert all(set([r['teffA'],r['teffB']])<=C for r in tr)
assert len({tuple(r.values()) for r in tr})==len(tr)
curpath=ROOT/'analysis/ecurv/DE_simple_Ecurvula.csv';cur={r['gene']:r for r in rows(curpath)}
trout=[];trstats=[]
for g,rr in DE.items():
    dd={r['gene']:r for r in rr}
    for t in ['T2','T3']:
        n=ne=ns=nse=0
        for r in tr:
            abc=[cur.get(r['ecurv']),dd.get(r['teffA']),dd.get(r['teffB'])]
            tested=all(x and finite(x['padj_'+t]) and finite(x['lfc_'+t]) for x in abc)
            exposed=r['teffA'] in E or r['teffB'] in E
            joint=tested and all(float(x['padj_'+t])<.05 and abs(float(x['lfc_'+t]))>=1 for x in abc)
            n+=tested;ne+=tested and exposed;ns+=joint;nse+=joint and exposed
            if exposed:trout.append(dict(genotype=g,time=t,**r,A_exposed=r['teffA'] in E,B_exposed=r['teffB'] in E,all3_tested=tested,all3_DE=joint))
        trstats.append(dict(genotype=g,time=t,structural_triplets=len(tr),all3_tested=n,exposed_all3_tested=ne,all3_DE=ns,exposed_all3_DE=nse))
for name,data in [('affected_transcripts_actual.tsv',txrows),('gene_exposure.tsv',grows),('other_gene_overlaps.tsv',overlaps),('DE_summary.tsv',stats),('DE_exposed_ids.tsv',detail),('HEB_pair_exposure.tsv',pairrows),('HEB_summary.tsv',ps),('HEB_exposed_results.tsv',pd),('triplet_summary.tsv',trstats),('triplet_exposed_ids.tsv',trout)]:table(name,data)
summary=dict(exon_rows=exon_rows,transcripts=len(ex),genes=len(genes),affected_transcripts=len(bad),affected_genes=len(E),extra_gene_summed_union_bp=sum(r['extra_union_bp'] for r in grows),fully_clean_covered_genes=sum(r['not_covered_by_clean_bp']==0 for r in grows),partly_clean_covered_genes=sum(0<r['covered_by_clean_bp']<r['extra_union_bp'] for r in grows),novel_gene_union_genes=len(newset),novel_gene_summed_bp=sum(r['novel_gene_union_bp'] for r in grows),other_gene_overlap_records=len(overlaps),other_genes=len({r['other_gene'] for r in overlaps}),affected_pairs=len(pairrows),all_pairs=len(P),pairs_both_exposed=sum(r['A_exposed'] and r['B_exposed'] for r in pairrows),all_triplets=len(tr),exposed_triplets=sum(r['teffA'] in E or r['teffB'] in E for r in tr),triplet_column_unique={k:len({r[k] for r in tr}) for k in tr[0]},GFF_GTF_exon_union_all_hap1_exact=True,GFF_GTF_CDS_union_all_hap1_exact=True,exon_or_CDS_record_segmentation_differences=len(mismatch),count_gene_universe_exact=True)
(O/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
local=[affected_path,gff,curpath,ROOT/'analysis/genome_publication/transcript_structure_followup/parent_verification.json']
(O/'local_input_hashes.json').write_text(json.dumps([dict(path=str(p),size=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in local],indent=2)+'\n')
print(json.dumps(summary,indent=2))
