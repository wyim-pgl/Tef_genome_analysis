#!/usr/bin/env python3
"""Post-hoc calibration of the EIAR comparison (README "Deviations").

(1) Same-accession RNA-vs-DNA baseline: pooled P37 RNA genotypes vs the P37 HiFi genotypes at panel sites
    (p37.named.vcf.gz query), using the same 1 - IBS metric as eiar_compare.py.
(2) At the assembly diagnostic sites that are also panel sites: genotypes of P37 HiFi, EIAR Dabbi-T-1 (teff_201)
    and the pooled RNA of each group, cross-tabulated as Dabbi allele / hap1 allele.
Inputs: --work (eiar/<g>/panel_ad.tsv, eiar/panel_gt.tsv.gz, sites/sites.tsv), --p37-gt (bcftools query
CHROM POS REF ALT GT of p37.named.vcf.gz). Writes --out/eiar_calibration.tsv and eiar_diag_crosstab.tsv.
"""
import argparse
import collections
import gzip
import os

MIN_DP = 10
GROUPS = ["D", "P37", "P55", "P37C_1_Rep3"]


def dose(gt):
    a = gt.replace("|", "/").split("/")
    return None if any(x not in ("0", "1") for x in a) else sum(int(x) for x in a)


def rna(path):
    out = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[4] in (".", ""):
                continue
            c = dict(zip([f[2].upper()] + f[3].upper().split(","), [0 if x == "." else int(x) for x in f[4].split(",")]))
            out[(f[0], int(f[1]))] = c
    return out


def rna_dose(c, ref, alt):
    if c is None:
        return None
    nr, na = c.get(ref, 0), c.get(alt, 0)
    if nr + na < MIN_DP:
        return None
    af = na / (nr + na)
    return 0 if af < 0.2 else (2 if af > 0.8 else 1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", required=True)
    ap.add_argument("--p37-gt", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    calls = {g: rna(os.path.join(a.work, "eiar", g, "panel_ad.tsv")) for g in GROUPS}
    hifi = {}
    with open(a.p37_gt) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            d = dose(f[4])
            if d is not None:
                hifi[(f[0], int(f[1]))] = (f[2], f[3], d)
    diag = set()
    with open(os.path.join(a.work, "sites", "sites.tsv")) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            r = dict(zip(hdr, line.rstrip("\n").split("\t")))
            diag.add((r["dabbi_contig"], int(r["dabbi_pos"])))
    # (1) every group vs P37 HiFi
    cal = {g: [0, 0] for g in GROUPS}
    for key, (ref, alt, d) in hifi.items():
        for g in GROUPS:
            rd = rna_dose(calls[g].get(key), ref, alt)
            if rd is not None:
                cal[g][0] += 1
                cal[g][1] += abs(rd - d)
    # (2) diagnostic sites in the panel
    tab = collections.Counter()
    with gzip.open(os.path.join(a.work, "eiar", "panel_gt.tsv.gz"), "rt") as fh:
        header = fh.readline().lstrip("#").rstrip("\n").split("\t")
        samples = [h.split("]")[-1].split(":")[0] for h in header[4:]]
        di = samples.index("teff_201_cleaned.bam")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            key = (f[0], int(f[1]))
            if key not in diag:
                continue
            lab = lambda d: {0: "Dabbi", 1: "het", 2: "hap1", None: "."}[d]
            t201 = lab(dose(f[4 + di]))
            h = lab(hifi[key][2]) if key in hifi else "."
            for g in GROUPS:
                tab[(g, h, t201, lab(rna_dose(calls[g].get(key), f[2], f[3])))] += 1
    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, "eiar_calibration.tsv"), "w") as fo:
        fo.write("rna_group\tvs\tn_shared\tdist_1_minus_IBS\n")
        for g in GROUPS:
            n, s = cal[g]
            fo.write(f"{g}\tP37_HiFi\t{n}\t{s / (2 * n) if n else float('nan'):.4f}\n")
    with open(os.path.join(a.out, "eiar_diag_crosstab.tsv"), "w") as fo:
        fo.write("rna_group\tP37_HiFi\tteff_201_DabbiT1\trna\tn_sites\n")
        for k in sorted(tab):
            fo.write("\t".join(k) + f"\t{tab[k]}\n")
    print(open(os.path.join(a.out, "eiar_calibration.tsv")).read())


if __name__ == "__main__":
    main()
