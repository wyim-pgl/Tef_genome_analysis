#!/usr/bin/env python3
"""Merge organelle hits on chromosomes into regions (hits within MERGE bp) and annotate
distance to the nearest assembly gap (N run >= 10) and to the sequence end.
Usage: insertion_regions.py <hits.tsv> <fasta> <out.tsv>"""
import re, sys
MERGE = 10000
hits_f, fa, out = sys.argv[1:4]
gaps, lens, name, buf = {}, {}, None, []
def flush():
    if name and not name.startswith("un"):
        s = "".join(buf).upper(); lens[name] = len(s)
        gaps[name] = [(m.start(), m.end()) for m in re.finditer(r"N{10,}", s)]
with open(fa) as fh:
    for line in fh:
        if line.startswith(">"):
            flush(); name = line[1:].split()[0]; buf = []
        elif not name.startswith("un"):
            buf.append(line.strip())
flush()
hits = {}
with open(hits_f) as fh:
    next(fh)
    for line in fh:
        f = line.split("\t")
        if f[0].startswith("un"):
            continue
        hits.setdefault(f[0], []).append((int(f[1]), int(f[2]), "cp" if f[3].startswith("NC_029413") else "mt", float(f[6])))
with open(out, "w") as o:
    o.write("seqid\tstart\tend\tspan\tcp_bp\tmt_bp\tmax_id\tn_hits\tnearest_gap_bp\tdist_to_end_bp\n")
    for q, hs in sorted(hits.items()):
        hs.sort(); regs = []
        for h in hs:
            if regs and h[0] <= regs[-1]["e"] + MERGE:
                r = regs[-1]; r["e"] = max(r["e"], h[1]); r["h"].append(h)
            else:
                regs.append({"s": h[0], "e": h[1], "h": [h]})
        for r in regs:
            cp = sum(e - s for s, e, t, _ in r["h"] if t == "cp")
            mt = sum(e - s for s, e, t, _ in r["h"] if t == "mt")
            span = r["e"] - r["s"]
            if span < 5000:
                continue
            g = min((0 if gs < r["e"] and ge > r["s"] else min(abs(gs - r["e"]), abs(r["s"] - ge))
                     for gs, ge in gaps.get(q, [])), default=-1)
            o.write(f"{q}\t{r['s']}\t{r['e']}\t{span}\t{cp}\t{mt}\t{max(x[3] for x in r['h']):.4f}\t"
                    f"{len(r['h'])}\t{g}\t{min(r['s'], lens[q] - r['e'])}\n")
