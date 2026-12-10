#!/usr/bin/env python3
"""Test whether non-organellar unplaced contigs are 45S rDNA: blastn rice 17S/18S rRNA
(X00755.1) against them; report copies (hit >= 1000 bp) and median spacing (tandem unit).
Usage: rdna_test.py <hap> <workdir> <18S.fa>   writes <hap>.rDNA_contigs.tsv"""
import subprocess, sys
from collections import Counter
h, W, q = sys.argv[1:4]
prof = {l.split("\t")[0]: l.rstrip("\n").split("\t") for l in list(open(f"{W}/{h}.unplaced_profile.tsv"))[1:]}
ids = {k for k, p in prof.items() if p[6] == "NONE"}
sub = f"{W}/{h}.unplaced_nonorg.fa"
with open(sub, "w") as out:
    keep = False
    for l in open(f"{W}/{h}.fa"):
        if l[0] == ">":
            keep = l[1:].split()[0] in ids
        if keep:
            out.write(l)
res = subprocess.run(["blastn", "-query", q, "-subject", sub, "-evalue", "1e-50",
                      "-outfmt", "6 sseqid pident length sstart send"], capture_output=True, text=True, check=True)
hits = {}
for l in res.stdout.splitlines():
    f = l.split("\t")
    if int(f[2]) >= 1000:
        hits.setdefault(f[0], []).append(min(int(f[3]), int(f[4])))
c, bp, spac = Counter(), Counter(), []
with open(f"{W}/{h}.rDNA_contigs.tsv", "w") as o:
    o.write("seqid\tlength\tgc\tdepth_mq0\tn_18S_copies\tmedian_spacing\n")
    for k in sorted(ids):
        p = prof[k]; hs = sorted(hits.get(k, [])); sp = sorted(b - a for a, b in zip(hs, hs[1:]))
        med = sp[len(sp) // 2] if sp else 0; spac += sp
        key = ("GC>=0.52" if float(p[2]) >= 0.52 else "GC<0.52", "18S+" if hs else "18S-")
        c[key] += 1; bp[key] += int(p[1])
        o.write(f"{k}\t{p[1]}\t{p[2]}\t{p[3]}\t{len(hs)}\t{med}\n")
spac.sort()
print(h, {f"{a}/{b}": (c[(a, b)], bp[(a, b)]) for a, b in c}, "median_18S_spacing",
      spac[len(spac) // 2] if spac else None, "n_spacings", len(spac))
