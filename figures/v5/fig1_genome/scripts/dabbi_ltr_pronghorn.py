#!/usr/bin/env python3
"""Per-chromosome ACGT bp and merged LTR-RT bp (RepeatMasker .out of the LAI pipeline) for Dabbi (db.fa)."""
import sys
from collections import defaultdict
d = sys.argv[1]
idmap = {l.split("\t")[0]: l.split("\t")[1] for l in open(f"{d}/inputs/db.idmap.tsv") if not l.startswith("short_id")}
iv = defaultdict(list)
for line in open(f"{d}/lai/db/db.fa.out"):
    f = line.split()
    if len(f) < 11 or not f[0].isdigit():
        continue
    iv[f[4]].append((int(f[5]) - 1, int(f[6])))
acgt, name, buf = {}, None, []
def done():
    if name:
        s = "".join(buf).upper()
        acgt[name] = sum(s.count(c) for c in "ACGT")
for line in open(f"{d}/inputs/db.fa"):
    if line.startswith(">"):
        done(); name, buf = line[1:].split()[0], []
    else:
        buf.append(line.strip())
done()
print("short_id\tchrom\tacgt_bp\tltr_bp")
for k in sorted(acgt):
    tot, ce = 0, -1
    cs = None
    for s, e in sorted(iv.get(k, [])):
        if s > ce:
            if cs is not None: tot += ce - cs
            cs, ce = s, e
        else:
            ce = max(ce, e)
    if cs is not None: tot += ce - cs
    print(f"{k}\t{idmap.get(k, k)}\t{acgt[k]}\t{tot}")
