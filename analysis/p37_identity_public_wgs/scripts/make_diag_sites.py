"""Build RNA-diagnostic SNV sites from refbias_genomewide pooled-RNA site tables.

Usage: make_diag_sites.py AGG_DIR OUT_TSV OUT_POS
AGG_DIR/<G>.<region>.sites.tsv.gz: chrom pos ref alt dp alt_n genes (exonic, DP>=10, AF>=0.2).
A genotype absent at a site had AF < 0.2 or DP < 10 there.
Classes (each site may be in several):
  P55_hom  : P55 AF>=0.9, P37 not listed (P37 AF<0.2 or DP<10)
  D_hom    : D   AF>=0.9, P37 not listed
  P55_only : P55_hom and D not listed
  D_only   : D_hom and P55 not listed
  P37_hom  : P37 AF>=0.9 (reference errors / shared artefacts in the reference plant's own RNA)
"""
import glob
import gzip
import os
import sys


def load(agg, g):
    d = {}
    for p in sorted(glob.glob(os.path.join(agg, f"{g}.*.sites.tsv.gz"))):
        with gzip.open(p, "rt") as fh:
            for line in fh:
                c, pos, ref, alt, dp, an = line.split("\t")[:6]
                d[(c, int(pos))] = (ref, alt, int(dp), int(an) / int(dp))
    return d


def main():
    agg, out_tsv, out_pos = sys.argv[1:4]
    G = {g: load(agg, g) for g in ("D", "P37", "P55")}
    rows = []
    keys = set(G["D"]) | set(G["P55"]) | set(G["P37"])
    for k in keys:
        cls = []
        d, p, q = G["D"].get(k), G["P55"].get(k), G["P37"].get(k)
        if p and p[3] >= 0.9 and q is None:
            cls.append("P55_hom")
            if d is None:
                cls.append("P55_only")
        if d and d[3] >= 0.9 and q is None:
            cls.append("D_hom")
            if p is None:
                cls.append("D_only")
        if q and q[3] >= 0.9:
            cls.append("P37_hom")
        if not cls:
            continue
        src = p if (p and ("P55_hom" in cls)) else (d if (d and "D_hom" in cls) else q)
        rows.append((k[0], k[1], src[0], src[1], ",".join(cls)))
    rows.sort()
    with open(out_tsv, "w") as fh:
        fh.write("chrom\tpos\tref\trna_alt\tclasses\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
    with open(out_pos, "w") as fh:
        for r in rows:
            fh.write(f"{r[0]}\t{r[1]}\n")
    from collections import Counter
    c = Counter(x for r in rows for x in r[4].split(","))
    print(dict(c), file=sys.stderr)


if __name__ == "__main__":
    main()
