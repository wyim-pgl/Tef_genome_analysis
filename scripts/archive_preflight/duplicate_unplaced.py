#!/usr/bin/env python3
"""Group unplaced sequences (hap1 + hap2) that are identical up to reverse complement.
Usage: duplicate_unplaced.py <workdir>   writes <workdir>/unplaced_duplicate_groups.tsv"""
import hashlib, sys
from collections import Counter
W = sys.argv[1]
comp = str.maketrans("ACGTN", "TGCAN")
def recs(p):
    n, b = None, []
    for l in open(p):
        if l[0] == ">":
            if n: yield n, "".join(b)
            n, b = l[1:].split()[0], []
        else:
            b.append(l.strip().upper())
    if n: yield n, "".join(b)
cls = {}
for h in ("hap1", "hap2"):
    for l in list(open(f"{W}/{h}.organelle_by_seq.tsv"))[1:]:
        f = l.rstrip().split("\t"); cls[f[0]] = f[7]
groups = {}
for h in ("hap1", "hap2"):
    for n, s in recs(f"{W}/{h}.fa"):
        if n.startswith("un"):
            a = hashlib.md5(s.encode()).hexdigest()
            r = hashlib.md5(s.translate(comp)[::-1].encode()).hexdigest()
            groups.setdefault(min(a, r), []).append(n)
c = Counter()
with open(f"{W}/unplaced_duplicate_groups.tsv", "w") as o:
    o.write("members\tclasses\n")
    for v in groups.values():
        if len(v) > 1:
            kind = "within" if len(v) > len({x[:3] for x in v}) else "cross"
            classes = ",".join(cls.get(x, "NONE") for x in v)
            c[(kind, ",".join(sorted(set(classes.split(",")))))] += 1
            o.write(",".join(v) + "\t" + classes + "\n")
for k, v in sorted(c.items()):
    print(*k, v)
