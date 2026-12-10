#!/usr/bin/env python3
"""Read-only component evidence. No sequence files or source writes."""
import sys, json, hashlib, re, resource, signal, time
from pathlib import Path
from collections import defaultdict
resource.setrlimit(resource.RLIMIT_AS, (8*1024**3, 8*1024**3))
resource.setrlimit(resource.RLIMIT_CPU, (3500,3500))
signal.alarm(3600)
started=time.monotonic()
root=Path('/volume1/data/others/John/Teff')
meta={}
comp=bytes.maketrans(b'ACGTRYSWKMBDHVN',b'TGCAYRSWMKVHDBN')
def rc(s): return s.translate(comp)[::-1]
def fasta(path):
    before=path.stat(); h=hashlib.sha256(); name=None; chunks=[]; seen=set()
    with path.open('rb') as f:
        for line in f:
            h.update(line)
            if line.startswith(b'>'):
                if name is not None: yield name,b''.join(chunks)
                name=line[1:].split()[0].decode(); chunks=[]
                assert name not in seen; seen.add(name)
            else: chunks.append(line.strip().upper())
    if name is not None: yield name,b''.join(chunks)
    after=path.stat(); assert (before.st_size,before.st_mtime_ns)==(after.st_size,after.st_mtime_ns)
    meta[str(path)]=dict(sha256=h.hexdigest(),bytes=before.st_size,mtime_ns=before.st_mtime_ns,records=len(seen))
def first(a,b):
    lo=0; hi=len(a)
    while lo<hi:
        mid=(lo+hi+1)//2
        if a[:mid]==b[:mid]: lo=mid
        else: hi=mid-1
    return lo
rows=[]; objects=[]
for hap,roman in [(1,'I'),(2,'II')]:
    raw=dict(fasta(root/'assembly/teff_hifiasm'/('teff.bp.hap%d.p_ctg.gfa.fasta'%hap)))
    ap=root/'teff_haploid'/('group '+roman)/'groups.agp'
    data=ap.read_bytes(); meta[str(ap)]=dict(sha256=hashlib.sha256(data).hexdigest(),bytes=len(data))
    agp=defaultdict(list)
    for line_no,line in enumerate(data.decode().splitlines(),1):
        if not line or line.startswith('#'): continue
        f=line.split(); assert len(f)==9
        agp[f[0]].append((line_no,f))
    seen=set()
    for name,seq in fasta(ap.parent/('groups%d.asm.fasta'%hap)):
        seen.add(name); end=0; mismatch=0
        for line_no,f in agp[name]:
            ob,oe,part=int(f[1]),int(f[2]),int(f[3]); assert ob==end+1; end=oe
            actual=seq[ob-1:oe]; n=oe-ob+1; assert len(actual)==n
            r=dict(hap=hap,object=name,line=line_no,part=part,begin=ob,end=oe,component=f[5],length=n)
            if f[4] in ('N','U'):
                assert int(f[5])==n
                r.update(category='gap',match=actual==b'N'*n,non_N=n-actual.count(b'N'))
            else:
                cb,ce=int(f[6]),int(f[7]); strand=f[8]; assert ce-cb+1==n and strand in ('+','-')
                ident=f[5]; cut=ident not in raw
                if cut:
                    m=re.fullmatch(r'(.+)_(\d+)_(\d+)',ident); assert m and m[1] in raw
                    source=raw[m[1]]; start=int(m[2])-1+cb-1
                    r.update(raw_id=m[1],cut_start=int(m[2]),cut_end=int(m[3]))
                else: source=raw[ident]; start=cb-1; r['raw_id']=ident
                assert 0<=start and start+n<=len(source)
                expected=source[start:start+n]; expected=rc(expected) if strand=='-' else expected
                r.update(category='cut' if cut else 'uncut',strand=strand,cb=cb,ce=ce,raw_start_0=start,match=actual==expected)
                if not r['match']:
                    i=first(actual,expected); j=n-1-first(actual[::-1],expected[::-1])
                    r.update(first_diff_object=ob+i,last_diff_object=ob+j,first_diff_relative_1=i+1,last_diff_relative_1=j+1,first_actual=actual[max(0,i-8):i+25].decode(),first_expected=expected[max(0,i-8):i+25].decode(),last_actual=actual[max(0,j-8):min(n,j+25)].decode(),last_expected=expected[max(0,j-8):min(n,j+25)].decode())
                    # Observations, not correction: exact 64-base anchor positions near three expected raw coordinates.
                    forward=rc(actual) if strand=='-' else actual
                    anchors=[]
                    for pos in sorted(set([0,max(0,n//2-32),max(0,n-64)])):
                        anchor=forward[pos:pos+64]; center=start+pos; left=max(0,center-100); right=min(len(source),center+100+len(anchor))
                        window=source[left:right]; found=[]; k=window.find(anchor)
                        while k>=0:
                            found.append(left+k-center); k=window.find(anchor,k+1)
                        anchors.append(dict(position_forward_0=pos,offsets=found))
                    r['anchor_observations']=anchors
                if '--offsets' in sys.argv:
                    # Predeclared exhaustive search after discovery pass: every component, both orientations, -5..+5 bp.
                    forward=rc(actual) if strand=='-' else actual
                    matches=[]; opposite=[]; invalid=[]
                    for d in range(-5,6):
                        s=start+d
                        if s<0 or s+n>len(source): invalid.append(d); continue
                        candidate=source[s:s+n]
                        if candidate==forward: matches.append(d)
                        if candidate==rc(forward): opposite.append(d)
                    r.update(exact_offsets=matches,opposite_strand_exact_offsets=opposite,invalid_offsets=invalid)
            mismatch+=not r['match']; rows.append(r)
        assert end==len(seq)
        objects.append(dict(hap=hap,object=name,length=len(seq),mismatching_parts=mismatch))
    assert seen==set(agp)
    del raw
json.dump(dict(mode='offset_confirmation' if '--offsets' in sys.argv else 'first_difference_discovery',sources=meta,rows=rows,objects=objects,resources=dict(elapsed_seconds=time.monotonic()-started,maxrss_kb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,processes=1,address_space_limit_bytes=8*1024**3,wall_limit_seconds=3600)),sys.stdout,indent=2)
print()
