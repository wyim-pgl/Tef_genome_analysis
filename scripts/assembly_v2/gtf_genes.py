import re, sys
h = sys.argv[1]
pat = re.compile(r"gene_id \"([^\"]+)\"")
seen = {}
for where, f in (("genome", "hap%s/lift/HAP%s.v2.gtf" % (h, h)),
                 ("organelle_removed", "hap%s/lift/HAP%s.v2.gtf.organelle_removed" % (h, h)),
                 ("withheld", "hap%s/lift/HAP%s.v2.gtf.failed" % (h, h))):
    for l in open(f):
        m = pat.search(l)
        if m:
            seen.setdefault(m.group(1), where)
v1 = set()
for l in open("/data/gpfs/home/wyim/scratch/data/Teff/ref/HAP%s.gtf" % h):
    m = pat.search(l)
    if m:
        v1.add(m.group(1))
with open("hap%s/gtf_genes.tsv" % h, "w") as out:
    out.write("gene_id\twhere\n")
    for g in sorted(v1):
        out.write("%s\t%s\n" % (g, seen.get(g, "MISSING")))
print(h, len(v1), len(seen), sum(1 for g in v1 if g not in seen))
