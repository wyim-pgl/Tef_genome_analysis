"""Summarise per-region counts, pairwise discordance and RNA-diagnostic genotypes.

Usage: summarize.py WORKDIR OUTDIR
Writes OUTDIR/{rates.tsv, pairwise.tsv, diag_concordance.tsv}.
Binomial (Wilson) 95 % CIs on rates; they ignore site correlation and are a lower bound on uncertainty.
"""
import glob
import gzip
import math
import os
import sys
from collections import defaultdict


def wilson(k, n, z=1.96):
    if n == 0:
        return (float("nan"),) * 2
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h


def main():
    w, out = sys.argv[1:3]
    labels = {}
    with open(os.path.join(w, "runs.tsv")) as fh:
        next(fh)
        for line in fh:
            f = line.split("\t")
            labels[f[0]] = f[1]
    cnt = defaultdict(lambda: defaultdict(int))
    sources = [(p, "hap1_") for p in glob.glob(os.path.join(w, "cnt", "*.counts.tsv"))]
    sources += [(p, "dabbi_") for p in glob.glob(os.path.join(w, "dcnt", "*.counts.tsv"))]
    for p, pre in sources:
        unplaced = os.path.basename(p).startswith("unplaced.")
        with open(p) as fh:
            hdr = next(fh).rstrip("\n").split("\t")
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if pre == "dabbi_" and f[0] == "exon":
                    continue
                scopes = [pre + f[0]]
                if pre == "hap1_" and f[0] == "genome" and not unplaced:
                    scopes.append("hap1_chr")
                if pre == "dabbi_":
                    scopes = ["dabbi_chr"]
                for s in scopes:
                    for k, v in zip(hdr[2:], f[2:]):
                        cnt[(s, f[1])][k] += int(v)
    with open(os.path.join(out, "rates.tsv"), "w") as fh:
        fh.write("scope\trun\taccession\tcallable2_Mb\thomalt\thomalt_per_kb\thomalt_ci95\t"
                 "callable4_Mb\tmixed\tmixed_per_kb\n")
        for (scope, run), t in sorted(cnt.items(), key=lambda x: (x[0][0], list(labels).index(x[0][1]))):
            lo, hi = wilson(t["homalt"], t["callable2"])
            fh.write(f"{scope}\t{run}\t{labels[run]}\t{t['callable2']/1e6:.2f}\t{t['homalt']}\t"
                     f"{1000*t['homalt']/t['callable2']:.3f}\t{1000*lo:.3f}-{1000*hi:.3f}\t"
                     f"{t['callable4']/1e6:.2f}\t{t['mixed']}\t{1000*t['mixed']/max(t['callable4'],1):.3f}\n")
    pr = defaultdict(lambda: [0, 0])
    for p in glob.glob(os.path.join(w, "cnt", "*.pairs.tsv")):
        with open(p) as fh:
            next(fh)
            for line in fh:
                s, a, b, n, d = line.rstrip("\n").split("\t")
                pr[(s, a, b)][0] += int(n)
                pr[(s, a, b)][1] += int(d)
    with open(os.path.join(out, "pairwise.tsv"), "w") as fh:
        fh.write("scope\ta\tb\tboth_hom_Mb\tdiscordant\tdisc_per_kb\n")
        for (s, a, b), (n, d) in sorted(pr.items()):
            fh.write(f"{s}\t{labels[a]}\t{labels[b]}\t{n/1e6:.2f}\t{d}\t{1000*d/max(n,1):.3f}\n")
    # RNA-diagnostic sites
    diag = {}
    with open(os.path.join(w, "diag", "diag_sites.tsv")) as fh:
        next(fh)
        for line in fh:
            c, pos, ref, alt, cls = line.rstrip("\n").split("\t")
            diag[(c, int(pos))] = (ref, alt, cls.split(","))
    runs = list(labels)
    # genome-wide hap1-vs-Dabbi diagnostic SNVs (analysis/genotype_identity_dabbi sites_genome.tsv)
    dsite = {}
    with open(os.path.join(w, "diag", "dabbi_sites_genome.tsv")) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            dsite[(f[1], int(f[2]))] = (f[3].upper(), f[8].upper())
    dt = defaultdict(lambda: [0, 0, 0, 0, 0, 0])  # >=1 read: n, dabbi_only, hap1_only ; >=2 reads: n, dabbi, hap1
    with gzip.open(os.path.join(w, "diag", "dabbi_diag_wgs_ad.tsv.gz"), "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            k = (f[0], int(f[1]))
            if k not in dsite:
                continue
            h, dab = dsite[k]
            if f[2].upper() != h:
                continue
            alts = f[3].split(",")
            for i, run in enumerate(runs):
                ad = f[4 + i]
                if ad in (".", ""):
                    continue
                c = [int(x) for x in ad.split(",")]
                r = c[0]
                a = c[alts.index(dab) + 1] if dab in alts and alts.index(dab) + 1 < len(c) else 0
                if r + a == 0:
                    continue
                t = dt[run]
                t[0] += 1
                t[1] += int(a > 0 and r == 0)
                t[2] += int(r > 0 and a == 0)
                if r + a >= 2 and (r == 0 or a == 0):
                    t[3] += 1
                    t[4] += int(a > 0)
                    t[5] += int(r > 0)
    with open(os.path.join(out, "dabbi_diag_genomewide.tsv"), "w") as fh:
        fh.write("run\taccession\tsites_ge1read\tdabbi_only\thap1_only\tfrac_dabbi_like\t"
                 "sites_ge2_hom\tdabbi_hom\thap1_hom\tfrac_dabbi_hom\tci95\n")
        for run in runs:
            n, a, r, n2, a2, r2 = dt[run]
            lo, hi = wilson(a2, n2)
            fh.write(f"{run}\t{labels[run]}\t{n}\t{a}\t{r}\t{a/max(a+r,1):.3f}\t{n2}\t{a2}\t{r2}\t"
                     f"{a2/max(n2,1):.3f}\t{lo:.3f}-{hi:.3f}\n")
    # per class, per run: sites with >=1 informative read; reads carrying RNA alt vs ref
    tab = defaultdict(lambda: [0, 0, 0, 0])  # sites_cov, sites_alt_only, sites_ref_only, sites_mixed
    with gzip.open(os.path.join(w, "diag", "diag_wgs_ad.tsv.gz"), "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            k = (f[0], int(f[1]))
            if k not in diag:
                continue
            ref, ralt, classes = diag[k]
            alts = f[3].split(",")
            for i, run in enumerate(runs):
                ad = f[4 + i]
                if ad in (".", ""):
                    continue
                c = [int(x) for x in ad.split(",")]
                r = c[0]
                a = c[alts.index(ralt) + 1] if ralt in alts and alts.index(ralt) + 1 < len(c) else 0
                if r + a == 0:
                    continue
                for cl in classes:
                    t = tab[(cl, run)]
                    t[0] += 1
                    if a and not r:
                        t[1] += 1
                    elif r and not a:
                        t[2] += 1
                    else:
                        t[3] += 1
    with open(os.path.join(out, "diag_concordance.tsv"), "w") as fh:
        fh.write("class\trun\taccession\tsites_covered\talt_only\tref_only\tmixed\tfrac_alt_only\tci95\n")
        for cl in ("P55_hom", "P55_only", "D_hom", "D_only", "P37_hom"):
            for run in runs:
                n, a, r, m = tab[(cl, run)]
                lo, hi = wilson(a, n)
                fh.write(f"{cl}\t{run}\t{labels[run]}\t{n}\t{a}\t{r}\t{m}\t{a/max(n,1):.3f}\t{lo:.3f}-{hi:.3f}\n")


if __name__ == "__main__":
    main()
