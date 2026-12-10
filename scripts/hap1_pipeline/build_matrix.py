#!/usr/bin/env python3
"""Pick the strandedness setting from evidence, then build the gene x sample matrix."""
import os, sys, glob, collections

Q = os.path.expanduser("~/scratch/data/Teff/hap1_quant")
samples = [l.strip() for l in open(f"{Q}/samples.txt") if l.strip()]

def summary(path):
    d = {}
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if len(f) >= 2 and f[0] != "Status":
            d[f[0]] = int(f[1])
    return d

# ---- strandedness evidence -------------------------------------------------
rates = collections.defaultdict(list)
for s in samples:
    for st in (0, 1, 2):
        p = f"{Q}/counts/{s}.s{st}.txt.summary"
        if not os.path.exists(p):
            continue
        d = summary(p)
        tot = sum(d.values())
        if tot:
            rates[st].append(d.get("Assigned", 0) / tot)

print("=== strandedness evidence (mean Assigned fraction over %d samples) ===" % len(samples))
mean = {}
for st in (0, 1, 2):
    if rates[st]:
        mean[st] = sum(rates[st]) / len(rates[st])
        print(f"  -s {st}: {mean[st]*100:6.2f}%   (n={len(rates[st])})")

if 1 in mean and 2 in mean:
    hi, lo = max(mean[1], mean[2]), min(mean[1], mean[2])
    ratio = hi / lo if lo > 0 else float("inf")
    print(f"\n  s1/s2 ratio = {ratio:.2f}")
    if ratio < 1.5:
        pick = 0
        verdict = "UNSTRANDED (s1 and s2 within 1.5x) -> using -s 0"
    else:
        pick = 1 if mean[1] > mean[2] else 2
        verdict = f"STRANDED (s{pick} dominates by {ratio:.1f}x) -> using -s {pick}"
    print(f"  VERDICT: {verdict}")
else:
    pick = 0
    print("  VERDICT: insufficient evidence -> defaulting to -s 0")

# ---- build the matrix ------------------------------------------------------
matrix, genes, used, missing = {}, None, [], []
for s in samples:
    p = f"{Q}/counts/{s}.s{pick}.txt"
    if not os.path.exists(p):
        missing.append(s); continue
    g, c = [], []
    with open(p) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[0] == "Geneid":
                continue
            g.append(f[0]); c.append(f[-1])
    if genes is None:
        genes = g
    elif g != genes:
        sys.exit(f"FATAL: gene order differs in {s}")
    matrix[s] = c; used.append(s)

out = f"{Q}/teff_hap1_counts_s{pick}.tsv"
with open(out, "w") as fh:
    fh.write("gene_id\t" + "\t".join(used) + "\n")
    for i, gid in enumerate(genes):
        fh.write(gid + "\t" + "\t".join(matrix[s][i] for s in used) + "\n")

print(f"\n=== matrix ===")
print(f"  {out}")
print(f"  genes   : {len(genes)}")
print(f"  samples : {len(used)}" + (f"   MISSING: {missing}" if missing else ""))
tot = {s: sum(int(x) for x in matrix[s]) for s in used}
vals = sorted(tot.values())
print(f"  library size  min {vals[0]:,}  median {vals[len(vals)//2]:,}  max {vals[-1]:,}")
nz = sum(1 for i in range(len(genes)) if any(int(matrix[s][i]) > 0 for s in used))
print(f"  genes with any count: {nz:,} / {len(genes):,}")
