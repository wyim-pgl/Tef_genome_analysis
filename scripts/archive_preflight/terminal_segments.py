#!/usr/bin/env python3
"""For every gap-delimited segment of each chromosome (split at N runs >= 10), report the
organelle-covered fraction (union of filtered hits). Prints segments with >= 50% organelle cover.
Usage: terminal_segments.py <hits.tsv> <fasta> <out.tsv>"""
import re, sys
hits_f, fa, out = sys.argv[1:4]
segs, name, buf = {}, None, []
def flush():
    if name and not name.startswith("un"):
        s = "".join(buf).upper(); L = len(s); pos = 0; sl = []
        for m in re.finditer(r"N{10,}", s):
            sl.append((pos, m.start())); pos = m.end()
        sl.append((pos, L)); segs[name] = (L, sl)
with open(fa) as fh:
    for line in fh:
        if line.startswith(">"):
            flush(); name = line[1:].split()[0]; buf = []
        elif not name.startswith("un"):
            buf.append(line.strip())
flush()
iv = {}
with open(hits_f) as fh:
    next(fh)
    for line in fh:
        f = line.split("\t")
        if not f[0].startswith("un"):
            iv.setdefault(f[0], []).append((int(f[1]), int(f[2]), f[3]))
def cover(ivs, s, e):
    cl = sorted((max(a, s), min(b, e)) for a, b, _ in ivs if a < e and b > s)
    tot, cs, ce = 0, None, None
    for a, b in cl:
        if ce is None or a > ce:
            tot += (ce - cs) if ce is not None else 0; cs, ce = a, b
        else:
            ce = max(ce, b)
    return tot + ((ce - cs) if ce is not None else 0)
with open(out, "w") as o:
    o.write("seqid\tseg_index\tn_segs\tstart\tend\tseg_len\torganelle_bp\tfrac\tcp_bp\tmt_bp\tposition\n")
    for q, (L, sl) in sorted(segs.items()):
        for i, (s, e) in enumerate(sl):
            ivs = iv.get(q, [])
            c = cover(ivs, s, e)
            if e - s == 0 or c / (e - s) < 0.5:
                continue
            cp = cover([x for x in ivs if x[2].startswith("NC_029413")], s, e)
            mt = cover([x for x in ivs if not x[2].startswith("NC_029413")], s, e)
            pos = "terminal" if i in (0, len(sl) - 1) else "internal"
            o.write(f"{q}\t{i}\t{len(sl)}\t{s}\t{e}\t{e-s}\t{c}\t{c/(e-s):.3f}\t{cp}\t{mt}\t{pos}\n")
