"""Half-open intervals and sequence-free SAM summaries, no dependencies."""
import re
from collections import defaultdict

def merge(xs):
    out=[]
    for a,b in sorted(xs):
        if out and a<=out[-1][1]:out[-1]=(out[-1][0],max(b,out[-1][1]))
        else:out.append((a,b))
    return out

def subtract(xs,ys):
    out=[]
    for a,b in merge(xs):
        for c,d in merge(ys):
            if d<=a:continue
            if c>=b:break
            if c>a:out.append((a,c))
            a=max(a,d)
            if a>=b:break
        if a<b:out.append((a,b))
    return out

def overlap(xs,ys):
    return any(a<d and c<b for a,b in xs for c,d in ys)

def cigar_blocks(start,cigar):
    blocks=[];junctions=[];deletions=[];pos=start
    parts=re.findall(r'(\d+)([MIDNSHP=X])',cigar)
    assert ''.join(n+op for n,op in parts)==cigar
    for n,op in parts:
        n=int(n)
        if op in 'M=X':blocks.append((pos,pos+n));pos+=n
        elif op=='N':junctions.append((pos,pos+n));pos+=n
        elif op=='D':deletions.append((pos,pos+n));pos+=n
    return merge(blocks),junctions,deletions

def parse_sam(line):
    v=line.rstrip().split('\t');flag=int(v[1]);pos=int(v[3])-1
    tags={x[:2]:x[5:] for x in v[11:]}
    blocks,junctions,deletions=cigar_blocks(pos,v[5]) if v[5]!='*' and not flag&4 else ([],[],[])
    return v[0],(flag,v[2],pos,v[5],v[2] if v[6]=='=' else v[6],int(v[7])-1,int(v[4]),tags.get('NH','missing'),tags.get('HI','missing'),tuple(blocks),tuple(junctions),tuple(deletions))

def union_records(records):
    bychr=defaultdict(list)
    for r in records:bychr[r[1]].extend(r[9])
    return {ch:merge(xs) for ch,xs in bychr.items()}

def mate_found(r,records):
    return any(s[1]==r[4] and s[2]==r[5] and bool(s[0]&64)!=bool(r[0]&64) and bool(s[0]&128)!=bool(r[0]&128) and s[4]==r[1] and s[5]==r[2] and (r[8]=='missing' or s[8]=='missing' or r[8]==s[8]) for s in records)
