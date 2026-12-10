#!/usr/bin/env python3
"""Bounded primary-reference Hi-C pilot; no phase or assembly-validity inference."""
import argparse
from collections import Counter, defaultdict
import gzip
import hashlib
import itertools
import json
from pathlib import Path
import re
import sys

SEED = 'PI494237-hic-pilot-v1'
THRESHOLD = (2**64)//100
BIN = 500000


def digest(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1024*1024), b''): h.update(chunk)
    return {'path': str(path), 'bytes': Path(path).stat().st_size, 'sha256': h.hexdigest()}


def read_name(header):
    name = header.strip().split()[0].lstrip('@')
    return re.sub(r'/[12]$', '', name)


def selected(name):
    value = hashlib.sha256((SEED+'\0'+read_name(name)).encode()).digest()
    return int.from_bytes(value[:8], 'big') < THRESHOLD


def records(f):
    while True:
        header = f.readline()
        if not header: return
        seq, plus, qual = f.readline(), f.readline(), f.readline()
        if not header.startswith('@') or not plus.startswith('+') or not seq.strip() or len(seq.rstrip()) != len(qual.rstrip()):
            raise ValueError('Invalid/truncated FASTQ record')
        yield (header, seq, plus, qual)


def paired_records(a, b):
    for x,y in itertools.zip_longest(records(a),records(b)):
        if x is None or y is None or read_name(x[0]) != read_name(y[0]):
            raise ValueError('Mate count/name mismatch')
        yield x,y


def sample(r1, r2, out):
    out.mkdir(parents=True, exist_ok=False)
    total = kept = 0
    with gzip.open(r1,'rt') as a, gzip.open(r2,'rt') as b, (out/'R1.fq').open('w') as x, (out/'R2.fq').open('w') as y:
        for p,q in paired_records(a,b):
            total += 1
            if selected(p[0]):
                kept += 1
                x.writelines(p); y.writelines(q)
    result = dict(seed=SEED,hash='SHA256(seed + NUL + normalized read name), first 8 bytes unsigned big endian',
                  threshold=THRESHOLD, denominator=2**64, nominal_probability='1/100 (integer threshold floor)',
                  input_pairs=total,input_reads=2*total,selected_pairs=kept,selected_reads=2*kept,
                  realized_fraction=kept/total if total else None,inputs=[digest(r1),digest(r2)],
                  outputs=[digest(out/'R1.fq'),digest(out/'R2.fq')],integrity='Complete gzip/FASTQ traversal and every mate name/length checked')
    (out/'sampling.json').write_text(json.dumps(result,indent=2)+'\n')


def endpoint(fields):
    flag, pos, cigar = int(fields[1]), int(fields[3])-1, fields[5]
    ops = re.findall(r'(\d+)([MIDNSHP=X])',cigar)
    if ''.join(n+op for n,op in ops) != cigar or not ops or any(int(n)==0 for n,_ in ops):
        raise ValueError('Invalid CIGAR')
    span = sum(int(n) for n,op in ops if op in 'MDN=X')
    if pos < 0 or span == 0: raise ValueError('Invalid mapped position/span')
    return fields[2], pos+span-1 if flag & 16 else pos, '-' if flag & 16 else '+'


def pair(lines):
    primary = [s.split('\t') for s in lines if not int(s.split('\t')[1]) & (256|2048)]
    flags = [int(f[1]) for f in primary]
    if len(primary)!=2 or not all(f & 1 for f in flags) or sorted(f & (64|128) for f in flags)!=[64,128]:
        return 'invalid_primary_pair',None
    if any(f & 4 for f in flags):return 'unmapped',None
    mq = [int(f[4]) for f in primary]
    if any(q==255 for q in mq):return 'unknown_mapq',None
    if any(q<30 for q in mq):return 'low_mapq',None
    if any(f & 512 for f in flags):return 'qc_fail',None
    return 'accepted',tuple(sorted(endpoint(f) for f in primary))


def bin_index(pos):return pos//BIN


def reference(path):
    lengths = {}; name = None
    with open(path) as f:
        for line in f:
            if line.startswith('>'):
                name=line[1:].split()[0]
                if name in lengths:raise ValueError('Duplicate reference ID')
                lengths[name]=0
            elif line.strip():
                if name is None:raise ValueError('Sequence before FASTA header')
                lengths[name]+=len(line.strip())
    return lengths


def contacts(lines, fasta, out, expected_chromosomes=20):
    lengths=reference(fasta)
    labels={n:re.sub(r'^HAP1_', '', n) for n in lengths}
    chroms=[n for n in lengths if re.fullmatch(r'(?:Teff)?1H(?:[1-9]|10)[AB]',labels[n])]
    chroms.sort(key=lambda n:(int(labels[n].split('1H')[1][:-1]),labels[n][-1]))
    if len(chroms)!=expected_chromosomes:raise ValueError('Unexpected chromosome count')
    out.mkdir(parents=True,exist_ok=False)
    bins=[]; offsets={}
    for n in chroms:
        offsets[n]=len(bins)
        for start in range(0,lengths[n],BIN):bins.append((n,start,min(start+BIN,lengths[n])))
    with (out/'bins.tsv').open('w') as f:
        f.write('bin\tseqid\tlabel\tstart0\tend0\n')
        for i,(n,s,e) in enumerate(bins):f.write(f'{i}\t{n}\t{labels[n]}\t{s}\t{e}\n')
    with (out/'reference_labels.tsv').open('w') as f:
        f.write('seqid\tlabel\tlength\tmatrix_included\n')
        for n,l in lengths.items():f.write(f'{n}\t{labels[n]}\t{l}\t{int(n in offsets)}\n')
    counts=Counter(); matrix=Counter(); long_matrix=Counter(); per=defaultdict(Counter); seen=set(); sq={}
    def alignments():
        for line in lines:
            line=line.rstrip('\n')
            if line.startswith('@SQ\t'):
                tags=dict(x.split(':',1) for x in line.split('\t')[1:]);sq[tags['SN']]=int(tags['LN'])
            elif line and not line.startswith('@'):yield line
    for name,group in itertools.groupby(alignments(),key=lambda s:s.split('\t',1)[0]):
        group=list(group);counts['input_pairs']+=1
        counts['alignment_records']+=len(group)
        for s in group:
            flag=int(s.split('\t')[1])
            counts['secondary_records']+=bool(flag & 256)
            counts['supplementary_records']+=bool(flag & 2048)
        reason,key=pair(group);counts[reason+'_pairs']+=1
        if reason!='accepted':continue
        counts['mapped_mapq30_pairs']+=1
        for n,p,strand in key:
            if n not in lengths or not 0<=p<lengths[n]:raise ValueError('Endpoint outside reference')
        if key in seen:counts['duplicate_pairs']+=1;continue
        seen.add(key);counts['unique_pairs']+=1
        (a,p,sa),(b,q,sb)=key
        if a not in offsets or b not in offsets:counts['unplaced_pairs']+=1;continue
        counts['matrix_pairs']+=1
        i,j=sorted((offsets[a]+bin_index(p),offsets[b]+bin_index(q)));matrix[i,j]+=1
        if a==b:
            counts['cis_pairs']+=1;per[a]['cis_pairs']+=1
            if abs(p-q)>=20000:
                counts['long_cis_pairs']+=1;per[a]['long_cis_pairs']+=1;long_matrix[i,j]+=1
            else:counts['short_cis_pairs']+=1;per[a]['short_cis_pairs']+=1
        else:
            counts['trans_pairs']+=1;per[a]['trans_endpoints']+=1;per[b]['trans_endpoints']+=1
    if sq!=lengths:raise ValueError('SAM sequence dictionary differs from full reference')
    counts['rejected_pairs']=counts['input_pairs']-counts['accepted_pairs']
    for k in ['input_pairs','accepted_pairs','duplicate_pairs','unplaced_pairs','cis_pairs','trans_pairs','long_cis_pairs','short_cis_pairs','unique_pairs','matrix_pairs','unmapped_pairs','low_mapq_pairs','unknown_mapq_pairs','invalid_primary_pair_pairs','qc_fail_pairs']:counts[k]+=0
    if counts['unique_pairs'] != counts['unplaced_pairs']+counts['matrix_pairs']:raise AssertionError('Pair accounting')
    for filename,m in [('contacts_500kb.tsv',matrix),('long_cis_500kb.tsv',long_matrix)]:
        with (out/filename).open('w') as f:
            f.write('bin1\tbin2\tpairs\n')
            for (i,j),v in sorted(m.items()):f.write(f'{i}\t{j}\t{v}\n')
    with (out/'chromosome_diagnostics.tsv').open('w') as f:
        f.write('seqid\tlabel\tcis_pairs\tlong_cis_pairs\tshort_cis_pairs\ttrans_endpoints\toccupied_bins\ttotal_bins\n')
        occupied={b for ij in matrix for b in ij}
        for n in chroms:
            b=[i for i,(ch,_,_) in enumerate(bins) if ch==n]
            f.write('\t'.join(map(str,[n,labels[n],per[n]['cis_pairs'],per[n]['long_cis_pairs'],per[n]['short_cis_pairs'],per[n]['trans_endpoints'],sum(i in occupied for i in b),len(b)]))+'\n')
    result=dict(counts=dict(counts),reference=digest(fasta),bin_width=BIN,chromosomes=chroms,
        policy='Query-name-sorted SAM; exactly one primary paired read1 and read2. Secondary/supplementary records counted then ignored; a primary with supplementary alignments may pass. Both primary MAPQ >=30; MAPQ255 unknown rejected; QC-fail rejected. No proper-pair requirement or insert-size filter. Mapped aligned 5prime positions are zero-based: POS-1 forward, POS-1+reference CIGAR span-1 reverse; clipping not extrapolated. Exact unordered (seqid,position,strand) duplicate proxy, not read-name dedup; sampling changes duplicate rate. Input duplicate SAM flag ignored; coordinates recomputed. Unplaced mapping retained but omitted from matrix after dedup. Upper triangle stores each pair once; plot mirrors off-diagonal only. Long cis >=20000 bp.',
        limitations='1% name-hash pilot of processed trimmed reads, project-metadata identity only. Unbalanced counts/log1p, not ICE-balanced, phase validation or assembly validation. Sparse/low-count bins require visual review; no automatic upsampling.')
    (out/'qc.json').write_text(json.dumps(result,indent=2)+'\n')
    return result


def plot(out):
    import numpy as np
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    bins=[line.split('\t') for line in (out/'bins.tsv').read_text().splitlines()[1:]]
    for source in ['contacts_500kb','long_cis_500kb']:
        matrix=np.zeros((len(bins),len(bins)),dtype=np.int64)
        for line in (out/(source+'.tsv')).read_text().splitlines()[1:]:
            i,j,v=map(int,line.split());matrix[i,j]=v
            if i!=j:matrix[j,i]=v
        fig,ax=plt.subplots(figsize=(11,10))
        im=ax.imshow(np.log1p(matrix),origin='lower',cmap='magma',interpolation='nearest')
        ticks=[];labels=[]
        for label,group in itertools.groupby(enumerate(bins),key=lambda x:x[1][2]):
            indices=[i for i,_ in group];ticks.append((indices[0]+indices[-1])/2);labels.append(label)
            ax.axhline(indices[0]-.5,color='grey',linewidth=.3);ax.axvline(indices[0]-.5,color='grey',linewidth=.3)
        ax.set_xticks(ticks,labels,rotation=90,fontsize=7);ax.set_yticks(ticks,labels,fontsize=7)
        ax.set_title('1% name-hash pilot: '+source+'\nUnbalanced log1p counts; not phase validation')
        fig.colorbar(im,ax=ax,label='log(1 + pair count)');fig.tight_layout();fig.savefig(out/(source+'.png'),dpi=180);plt.close(fig)


def main():
    p=argparse.ArgumentParser(description=__doc__); sub=p.add_subparsers(dest='command',required=True)
    s=sub.add_parser('sample');s.add_argument('r1',type=Path);s.add_argument('r2',type=Path);s.add_argument('out',type=Path)
    c=sub.add_parser('contacts');c.add_argument('fasta',type=Path);c.add_argument('out',type=Path)
    z=sub.add_parser('plot');z.add_argument('out',type=Path)
    a=p.parse_args()
    if a.command=='sample':sample(a.r1,a.r2,a.out)
    elif a.command=='contacts':contacts(sys.stdin,a.fasta,a.out)
    else:plot(a.out)

if __name__=='__main__':main()
