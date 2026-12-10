#!/usr/bin/env python3
import re, collections, os
p = os.path.expanduser("~/scratch/data/Teff/batch/run_ids.tsv")
rows = [l.rstrip("\n").split("\t") for l in open(p)][1:]
rec = []
for s, inst, run, fc, lane in rows:
    m = re.match(r"^(D|P37|P55)(C?)_([0-3])_Rep([123])$", s)
    if not m: continue
    rec.append(dict(sample=s, unit=f"{fc}:{lane}", geno=m.group(1),
                    cond="control" if m.group(2) else "drought",
                    tp="T"+m.group(3), rep=m.group(4)))
print("samples parsed:", len(rec))

def table(rowkey, colkey):
    rk = sorted({r[rowkey] for r in rec}); ck = sorted({r[colkey] for r in rec})
    c = collections.Counter((r[rowkey], r[colkey]) for r in rec)
    w = max(len(x) for x in rk) + 2
    print(f"\n{'':<{w}}" + "".join(f"{x:>10}" for x in ck) + f"{'total':>10}")
    for a in rk:
        tot = sum(c[(a, b)] for b in ck)
        print(f"{a:<{w}}" + "".join(f"{c[(a,b)]:>10}" for b in ck) + f"{tot:>10}")

print("\n=== sequencing unit (flowcell:lane) x TIMEPOINT ===")
table("unit", "tp")
print("\n=== sequencing unit x CONDITION ===")
table("unit", "cond")
print("\n=== sequencing unit x GENOTYPE ===")
table("unit", "geno")

# identifiability: is unit a function of timepoint?
byunit = collections.defaultdict(set)
for r in rec: byunit[r["unit"]].add(r["tp"])
pure = sum(1 for u, t in byunit.items() if len(t) == 1)
print(f"\nunits spanning exactly one timepoint: {pure}/{len(byunit)}")
bytp = collections.defaultdict(set)
for r in rec: bytp[r["tp"]].add(r["unit"])
for t in sorted(bytp): print(f"  {t}: {len(bytp[t])} unit(s) -> {sorted(bytp[t])}")
