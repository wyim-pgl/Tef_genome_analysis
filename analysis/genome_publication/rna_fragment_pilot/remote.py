"""Executed from stdin after core.py and CONFIG, writes nothing remotely."""
import os,sys,json,time,signal,resource,subprocess,hashlib,struct
from pathlib import Path
from collections import Counter,defaultdict
resource.setrlimit(resource.RLIMIT_AS,(CONFIG['cap_bytes'],CONFIG['cap_bytes']))
START=time.monotonic();TOTAL=0;ACTIVE=None
OUT={'samples':[],'status':'running','queries':[],'parameters':{k:CONFIG[k] for k in ['cap_records','cap_seconds','cap_bytes','cpus']},'job_id':os.environ.get('SLURM_JOB_ID')}
def alarm(*args):raise RuntimeError('wall_time_cap_reached')
signal.signal(signal.SIGALRM,alarm);signal.alarm(CONFIG['cap_seconds']-10)
BASE=Path.home()/'scratch/data/Teff';SAM='/data/gpfs/assoc/pgl/bin/conda/conda_envs/wasp/bin/samtools'
def check():
    if TOTAL>=CONFIG['cap_records']:raise RuntimeError('record_cap_reached')
    if time.monotonic()-START>=CONFIG['cap_seconds']-10:raise RuntimeError('wall_time_cap_reached')
def stat(p):
    s=p.stat();return dict(path=str(p),bytes=s.st_size,mtime_ns=s.st_mtime_ns,inode=s.st_ino)
def header(p):return subprocess.check_output([SAM,'view','--no-PG','-H',str(p)],universal_newlines=True)
def sq(h):return [tuple(v.split(':',1)[1] for v in line.split('\t')[1:] if v.startswith(('SN:','LN:'))) for line in h.splitlines() if line.startswith('@SQ\t')]
def fetch(bam,regions,sample,phase):
    global TOTAL,ACTIVE
    flat=[(ch,a,b) for ch,xs in sorted(regions.items()) for a,b in merge(xs)]
    for k in range(0,len(flat),200):
        check();part=flat[k:k+200];q=dict(sample=sample,phase=phase,intervals=part,coordinates='0-based half-open',records=0,status='running');OUT['queries'].append(q)
        cmd=[SAM,'view','--no-PG','-M',str(bam)]+['%s:%d-%d'%(ch,a+1,b) for ch,a,b in part]
        ACTIVE=subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE,universal_newlines=True)
        try:
            for line in ACTIVE.stdout:
                check();TOTAL+=1;q['records']+=1
                yield parse_sam(line)
            err=ACTIVE.stderr.read();rc=ACTIVE.wait()
            if rc:raise RuntimeError('samtools regional query failure: '+err[:500])
            q['status']='complete'
        finally:
            if ACTIVE.poll() is None:ACTIVE.kill();ACTIVE.wait()
            ACTIVE=None
try:
    OUT['samtools_version']=subprocess.check_output([SAM,'--version'],universal_newlines=True).splitlines()[:2]
    gtf=BASE/'ref/HAP1.gtf';OUT['gtf_metadata']=stat(gtf)
    OUT['gtf_sha256']=hashlib.sha256(gtf.read_bytes()).hexdigest();assert OUT['gtf_sha256']==CONFIG['gtf_sha256']
    # All actual GTF gene exons, both strands; fixed bins only speed interval lookup.
    bins=defaultdict(list);ex=defaultdict(list);meta={}
    for line in open(gtf):
        if line.startswith('#'):continue
        v=line.rstrip().split('\t')
        if len(v)!=9 or v[2]!='exon':continue
        g=re.search(r'gene_id "([^"]+)"',v[8]).group(1);meta[g]=(v[0],v[6]);ex[g].append((int(v[3])-1,int(v[4])))
    for g,xs in ex.items():
        ch,strand=meta[g]
        for a,b in merge(xs):
            for i in range(a//100000,(b-1)//100000+1):bins[ch,i].append((a,b,g,strand))
    OUT['all_gtf_genes']=len(ex)
    for g,t in CONFIG['targets'].items():
        assert merge(ex[g])==merge(t['retained']+t['novel'])
        assert not overlap(t['retained'],t['novel'])
    del ex
    fai=BASE/'ref/HAP1.fa.fai';fai_sq=[tuple(line.split('\t')[:2]) for line in open(fai)]
    OUT['fai_metadata']=stat(fai);OUT['fai_sha256']=hashlib.sha256(fai.read_bytes()).hexdigest()
    for sample in CONFIG['samples']:
        check();ss=time.monotonic();before=TOTAL
        s=dict(sample=sample,status='metadata',genes_predeclared=127);OUT['samples'].append(s)
        bam=BASE/'het_test'/(sample+'.srt.bam');bai=Path(str(bam)+'.bai');original=BASE/'hap1_quant/bam'/(sample+'.bam')
        s['input_metadata']=[stat(p) for p in [bam,bai,original]]
        assert bai.stat().st_size>8
        with open(bai,'rb') as f:magic=f.read(4);nref=struct.unpack('<i',f.read(4))[0]
        assert magic==b'BAI\x01'
        h=header(bam);oh=header(original);s['sorted_header']=h;s['canonical_header']=oh
        assert sq(h)==sq(oh)==fai_sq and nref==len(fai_sq)
        assert 'SO:coordinate' in h.splitlines()[0]
        assert any('samtools sort ' in line and str(original) in line for line in h.splitlines() if line.startswith('@PG'))
        assert [x for x in oh.splitlines() if x.startswith('@PG\t') and 'PN:STAR\t' in x]==[x for x in h.splitlines() if x.startswith('@PG\t') and 'PN:STAR\t' in x]
        s['reference_identity']='SQ names/order/lengths match canonical header and FAI; BAI reference count matches; no sequence or BAM byte equivalence claim'
        s['bai_n_ref']=nref;s['bai_sha256']=hashlib.sha256(bai.read_bytes()).hexdigest()
        targets=CONFIG['targets'];bychr=defaultdict(list)
        for g,t in targets.items():bychr[t['seqid']].append(g)
        records=defaultdict(set);initial_flags=Counter();initial_records=0
        s['status']='novel_queries'
        for q,r in fetch(bam,CONFIG['queries'],sample,'novel'):
            initial_records+=1;initial_flags[str(r[0])]+=1
            # Retain only QNAMEs with actual aligned bases on a predeclared novel interval.
            if any(overlap(r[9],targets[g]['novel']) for g in bychr[r[1]]):records[q].add(r)
        s['initial_records']=initial_records;s['initial_raw_flag_counts']=dict(initial_flags);s['novel_qnames']=len(records)
        requests=defaultdict(list)
        for rs in records.values():
            for r in rs:
                if r[0]&1 and not r[0]&8 and not mate_found(r,rs):
                    assert r[4]!='*' and r[5]>=0
                    requests[r[4]].append((r[5],r[5]+1))
        s['status']='mate_queries';mate_records=0
        for q,r in fetch(bam,requests,sample,'mapped_mate_positions'):
            mate_records+=1
            if q in records:records[q].add(r)
        missing=0;unmapped=0;unpaired=0;retrieved=0;flags=Counter();nh=Counter();mapqs=Counter()
        categories=defaultdict(Counter);rows={g:Counter() for g in targets};junction=Counter()
        jkeys={(r['seqid'],int(r['start'])-1,int(r['end'])) for r in CONFIG['junctions']}
        for rs in records.values():
            missing_here=any(r[0]&1 and not r[0]&8 and not mate_found(r,rs) for r in rs)
            unmapped_here=any(r[0]&8 for r in rs);unpaired_here=any(not r[0]&1 for r in rs)
            missing+=missing_here;unmapped+=unmapped_here;unpaired+=unpaired_here
            retrieved+=len(rs)
            for r in rs:flags[str(r[0])]+=1;nh[r[7]]+=1;mapqs[str(r[6])]+=1
            for ch,a,b in {(r[1],a,b) for r in rs for a,b in r[10]} & jkeys:junction['%s:%d-%d'%(ch,a+1,b)]+=1
            union=union_records(rs)
            clean=[r for r in rs if not r[0]&(4|256|512|1024|2048) and r[7]=='1']
            clean_union=union_records(clean)
            complete_clean=bool(clean) and not missing_here and not unmapped_here and not unpaired_here and all(mate_found(r,clean) for r in clean)
            for g,t in targets.items():
                blocks=union.get(t['seqid'],[])
                if not overlap(blocks,t['novel']):continue
                c=rows[g];c['novel_fragments']+=1
                retained=overlap(blocks,t['retained']);c['also_retained_same_gene']+=retained;c['only_novel_relative_same_gene']+=not retained
                c['missing_mapped_mate']+=missing_here;c['unmapped_mate_unretrieved']+=unmapped_here;c['unpaired']+=unpaired_here
                other=set()
                for ch,bs in union.items():
                    for a,b in bs:
                        for i in range(a//100000,(b-1)//100000+1):
                            for x,y,h,st in bins[ch,i]:
                                if h!=g and a<y and x<b:other.add((h,st))
                c['other_gene_overlap']+=bool(other)
                c['other_gene_same_strand']+=any(st==t['strand'] for h,st in other)
                c['other_gene_opposite_strand']+=any(st!=t['strand'] for h,st in other)
                for label,bit in [('secondary',256),('supplementary',2048),('qcfail',512),('duplicate_flag',1024)]:c['any_'+label]+=any(r[0]&bit for r in rs)
                c['any_NH_gt1']+=any(r[7]!='missing' and int(r[7])>1 for r in rs)
                c['any_NH_missing']+=any(r[7]=='missing' for r in rs)
                c['all_NH1']+=all(r[7]=='1' for r in rs)
                if complete_clean and overlap(clean_union.get(t['seqid'],[]),t['novel']):
                    c['NH1_primary_complete_pair_novel']+=1
                    c['NH1_primary_complete_pair_only_novel']+=not overlap(clean_union.get(t['seqid'],[]),t['retained'])
        s.update(gene_counts={g:dict(v) for g,v in rows.items()},retrieved_distinct_alignments=retrieved,raw_flag_counts=dict(flags),NH_record_counts=dict(nh),MAPQ_record_counts=dict(mapqs),missing_mapped_mate_qnames=missing,unmapped_mate_qnames=unmapped,unpaired_qnames=unpaired,mate_query_records=mate_records,junction_coordinate_fragment_counts=dict(junction),total_query_records=TOTAL-before,elapsed_seconds=time.monotonic()-ss)
        s['input_metadata_after']=[stat(p) for p in [bam,bai,original]];assert s['input_metadata_after']==s['input_metadata']
        s['status']='complete' if not (missing or unmapped or unpaired) else 'stopped_incomplete_mates'
        if s['status']!='complete':OUT['status']='stopped_incomplete_mates';break
    else:OUT['status']='complete'
except Exception as exc:
    OUT['status']='stopped_error_or_cap';OUT['error']=str(exc);OUT['error_type']=type(exc).__name__
finally:
    if ACTIVE is not None and ACTIVE.poll() is None:ACTIVE.kill();ACTIVE.wait()
    OUT['total_query_records']=TOTAL;OUT['elapsed_seconds']=time.monotonic()-START
    OUT['maxrss_KiB']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    OUT['child_maxrss_KiB']=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    print(json.dumps(OUT,separators=(',',':')),flush=True)
