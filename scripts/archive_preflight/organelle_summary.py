#!/usr/bin/env python3
"""Summarise minimap2 PAF (query = assembly, target = organelle refs) per assembly sequence.

Hits kept: alignment block >= MIN_ALN bp and identity (matches/block) >= MIN_ID.
Per query sequence: union bp covered by plastid hits, by mitochondrial hits (any mt ref),
by either, fraction of length, and max hit identity.
Class: ORGANELLE_WHOLE if union covers >= 0.8 of the sequence; ORGANELLE_PARTIAL if >= 0.2;
else INSERTION (NUPT/NUMT-like) if any hit; chromosomes are never called whole.
Usage: organelle_summary.py <paf> <fasta_checks.tsv> <plastid_acc> <out.tsv> <hits_out.tsv>
"""
import sys
from collections import defaultdict
MIN_ALN, MIN_ID = 500, 0.90

def union(iv):
    tot, cur_s, cur_e = 0, None, None
    for s, e in sorted(iv):
        if cur_e is None or s > cur_e:
            if cur_e is not None:
                tot += cur_e - cur_s
            cur_s, cur_e = s, e
        else:
            cur_e = max(cur_e, e)
    return tot + ((cur_e - cur_s) if cur_e is not None else 0)

paf, checks, cp_acc, out, hits_out = sys.argv[1:6]
lens = {}
with open(checks) as fh:
    next(fh)
    for line in fh:
        f = line.split("\t"); lens[f[0]] = int(f[1])
cp, mt, both, maxid = defaultdict(list), defaultdict(list), defaultdict(list), defaultdict(float)
with open(paf) as fh, open(hits_out, "w") as ho:
    ho.write("query\tqstart\tqend\ttarget\ttstart\ttend\tidentity\tblock\n")
    for line in fh:
        f = line.rstrip("\n").split("\t")
        q, qs, qe, t = f[0], int(f[2]), int(f[3]), f[5]
        match, block = int(f[9]), int(f[10])
        ident = match / block
        if block < MIN_ALN or ident < MIN_ID:
            continue
        ho.write(f"{q}\t{qs}\t{qe}\t{t}\t{f[7]}\t{f[8]}\t{ident:.4f}\t{block}\n")
        (cp if t.startswith(cp_acc) else mt)[q].append((qs, qe))
        both[q].append((qs, qe)); maxid[q] = max(maxid[q], ident)
with open(out, "w") as o:
    o.write("seqid\tlength\tplastid_bp\tmito_bp\torganelle_bp\torganelle_frac\tmax_identity\tclass\n")
    for q in sorted(both, key=lambda x: -union(both[x]) / lens[x]):
        u = union(both[q]); fr = u / lens[q]
        chrom = not q.startswith("un")
        cls = ("INSERTION" if chrom or fr < 0.2 else
               "ORGANELLE_WHOLE" if fr >= 0.8 else "ORGANELLE_PARTIAL")
        o.write(f"{q}\t{lens[q]}\t{union(cp[q])}\t{union(mt[q])}\t{u}\t{fr:.3f}\t{maxid[q]:.4f}\t{cls}\n")
