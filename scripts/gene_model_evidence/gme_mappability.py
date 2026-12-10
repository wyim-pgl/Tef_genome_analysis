#!/usr/bin/env python3
"""Copy-specific mappability from simulated reads.

Usage: samtools view -F 4 -f 64 sim.bam | gme_mappability.py <models.tsv> <sim_1.fq> <AB_pairs.tsv> <out.tsv>
self_unique  = fraction of simulated pairs whose read 1 aligns with NH=1 inside the source gene span.
partner_leak = fraction of pairs with any read-1 alignment (primary or secondary) inside the homoeolog span.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from gme_lib import wgsim_source  # noqa: E402


def inside(span, rname, pos):
    return span is not None and rname == span[0] and span[1] <= pos <= span[2]


def main():
    models, fq, abp, out = sys.argv[1:5]
    span = {}
    with open(models) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            r = dict(zip(hdr, line.rstrip("\n").split("\t")))
            span[r["gene"]] = (r["seqid"], int(r["gene_start"]), int(r["gene_end"]))
    partner = {}
    with open(abp) as fh:
        for line in fh:
            a, b = line.split()[:2]
            partner[a], partner[b] = b, a
    sim = {}
    with open(fq) as fh:
        for i, line in enumerate(fh):
            if i % 4 == 0:
                g = wgsim_source(line[1:].strip())
                sim[g] = sim.get(g, 0) + 1
    unknown = set(sim) - span.keys()
    if unknown:
        sys.exit(f"simulated sources not in models: {sorted(unknown)[:5]}")
    selfu, leak = {}, {}

    def flush(q, recs):
        g = wgsim_source(q)
        prim = [r for r in recs if not r[1] & 256]
        if prim and prim[0][3] == 1 and inside(span[g], prim[0][2][0], prim[0][2][1]):
            selfu[g] = selfu.get(g, 0) + 1
        p = partner.get(g)
        if p and any(inside(span.get(p), r[2][0], r[2][1]) for r in recs):
            leak[g] = leak.get(g, 0) + 1

    cur, recs = None, []
    for line in sys.stdin:
        f = line.rstrip("\n").split("\t")
        nh = next((int(t[5:]) for t in f[11:] if t.startswith("NH:i:")), 0)
        rec = (f[0], int(f[1]), (f[2], int(f[3])), nh)
        if f[0] != cur:
            if cur is not None:
                flush(cur, recs)
            cur, recs = f[0], []
        recs.append(rec)
    if cur is not None:
        flush(cur, recs)
    with open(out, "w") as o:
        o.write("gene\tsim_pairs\tself_unique\tpartner\tpartner_leak\n")
        for g in sorted(span):
            n = sim.get(g, 0)
            su = f"{selfu.get(g, 0) / n:.4f}" if n else "NA"
            pl = f"{leak.get(g, 0) / n:.4f}" if n and g in partner else "NA"
            o.write(f"{g}\t{n}\t{su}\t{partner.get(g, '')}\t{pl}\n")


if __name__ == "__main__":
    main()
