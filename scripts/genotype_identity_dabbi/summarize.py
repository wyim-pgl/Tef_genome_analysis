#!/usr/bin/env python3
"""Per-library Dabbi vs hap1 allele match at the diagnostic sites (PREREGISTRATION.md).

Inputs (workdir layout of scripts/genotype_identity_dabbi/0*.sbatch):
  sites/sites.tsv, geno/star_ad.tsv (+ samples.txt order), sym/<S>/{hap1,dabbi}.ad.tsv
Outputs in --out: per_library.tsv, per_genotype.tsv, per_site_pooled.tsv, d_by_subgenome.tsv, verdict.txt
"""
import argparse
import os
import statistics as st
from collections import defaultdict

COMP = str.maketrans("ACGT", "TGCA")
MIN_DP = 10
HI, LO = 0.8, 0.2
EXCLUDED = "P37C_1_Rep3"


def genotype(sample):
    return {"D": "D", "DC": "D", "P37": "P37", "P37C": "P37", "P55": "P55", "P55C": "P55"}[sample.split("_")[0]]


def load_sites(path):
    sites = []
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            sites.append(dict(zip(hdr, line.rstrip("\n").split("\t"))))
    return sites


def parse_ad(path, samples=None):
    """Return {(chrom, pos): [ (alleles, [ad per allele]) per sample ]}."""
    out = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            alleles = [f[2].upper()] + f[3].upper().split(",")
            per = []
            for ad in f[4:]:
                per.append([0] * len(alleles) if ad in (".", "") else [int(x) if x != "." else 0 for x in ad.split(",")])
            out[(f[0], int(f[1]))] = (alleles, per)
    return out


def count(alleles, ad, h_allele, b_allele):
    c = dict(zip(alleles, ad))
    return c.get(h_allele, 0), c.get(b_allele, 0), sum(ad) - c.get(h_allele, 0) - c.get(b_allele, 0)


def lib_stats(hb):
    """hb: list of (H, B) per site -> dict of summary statistics."""
    inf = [(h, b) for h, b in hb if h + b >= MIN_DP]
    n = len(inf)
    if n == 0:
        return dict(n_inf=0, f_B=float("nan"), f_H=float("nan"), f_int=float("nan"), read_B=float("nan"))
    fB = sum(1 for h, b in inf if b / (h + b) >= HI) / n
    fH = sum(1 for h, b in inf if b / (h + b) <= LO) / n
    sb, sh = sum(b for _, b in inf), sum(h for h, _ in inf)
    return dict(n_inf=n, f_B=fB, f_H=fH, f_int=1 - fB - fH, read_B=sb / (sb + sh))


def classify(fb_median, fb_min, d_mis, p37_mis):
    if fb_median >= 0.95 and fb_min >= 0.90 and d_mis <= max(0.05, 2 * p37_mis):
        return "supported"
    if fb_median >= 0.95:
        return "supported_by_median_only"
    if fb_median >= 0.80:
        return "closely_related_not_same"
    return "not_supported"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", required=True)
    ap.add_argument("--samples", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    samples = [s.strip() for s in open(a.samples) if s.strip()]
    sites = load_sites(os.path.join(a.work, "sites/sites.tsv"))

    # per mapping: per sample list of (H, B) aligned with sites (None when no record)
    data = {}
    star = parse_ad(os.path.join(a.work, "geno/star_ad.tsv"))
    data["star_hap1"] = {s: [] for s in samples}
    for site in sites:
        rec = star.get((site["hap1_contig"], int(site["hap1_pos"])))
        for i, s in enumerate(samples):
            if rec is None:
                data["star_hap1"][s].append((0, 0, 0))
            else:
                data["star_hap1"][s].append(count(rec[0], rec[1][i], site["hap1_allele"], site["dabbi_allele_hap1_strand"]))
    for ref in ("hap1", "dabbi"):
        key = f"sym_{ref}"
        data[key] = {}
        for s in samples:
            p = os.path.join(a.work, "sym", s, f"{ref}.ad.tsv")
            if not os.path.exists(p):
                continue
            ad = parse_ad(p)
            rows = []
            for site in sites:
                if ref == "hap1":
                    rec = ad.get((site["chrom"], int(site["hap1_pos"])))
                    h, b = site["hap1_allele"], site["dabbi_allele_hap1_strand"]
                else:
                    rec = ad.get((site["dabbi_contig"], int(site["dabbi_pos"])))
                    h = site["hap1_allele"] if site["strand"] == "+" else site["hap1_allele"].translate(COMP)
                    b = site["dabbi_allele_dabbi_strand"]
                rows.append((0, 0, 0) if rec is None else count(rec[0], rec[1][0], h, b))
            data[key][s] = rows

    # pooled per site per group (for sensitivity filter and per-site table)
    groups = defaultdict(list)
    for s in samples:
        groups[EXCLUDED if s == EXCLUDED else genotype(s)].append(s)
    pooled = []
    for j, site in enumerate(sites):
        row = dict(site)
        for g in ("D", "P37", "P55", EXCLUDED):
            h = sum(data["star_hap1"][s][j][0] for s in groups[g])
            b = sum(data["star_hap1"][s][j][1] for s in groups[g])
            o = sum(data["star_hap1"][s][j][2] for s in groups[g])
            row[f"{g}_H"], row[f"{g}_B"], row[f"{g}_other"] = h, b, o
            row[f"{g}_fracB"] = round(b / (h + b), 4) if h + b >= MIN_DP else ""
        inter = [row[f"{g}_fracB"] for g in ("D", "P37", "P55")]
        row["intermediate_all3"] = int(all(x != "" and LO < x < HI for x in inter))
        pooled.append(row)
    keep_sens = [r["intermediate_all3"] == 0 for r in pooled]
    cols = list(sites[0].keys()) + [f"{g}_{k}" for g in ("D", "P37", "P55", EXCLUDED) for k in ("H", "B", "other", "fracB")] + ["intermediate_all3"]
    with open(os.path.join(a.out, "per_site_pooled.tsv"), "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in pooled:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")

    per_lib = []
    for mapping, d in data.items():
        for s, rows in d.items():
            for subset, mask in (("all", [True] * len(sites)), ("no_intermediate_all3", keep_sens)):
                hb = [(h, b) for (h, b, _), m in zip(rows, mask) if m]
                other = sum(o for (_, _, o), m in zip(rows, mask) if m)
                tot = sum(h + b for h, b in hb) + other
                stt = lib_stats(hb)
                per_lib.append(dict(sample=s, group=EXCLUDED if s == EXCLUDED else genotype(s), mapping=mapping, sites=subset,
                                    other_allele_read_frac=round(other / tot, 5) if tot else "", **stt))
    pcols = ["sample", "group", "mapping", "sites", "n_inf", "f_B", "f_H", "f_int", "read_B", "other_allele_read_frac"]
    with open(os.path.join(a.out, "per_library.tsv"), "w") as fh:
        fh.write("\t".join(pcols) + "\n")
        for r in per_lib:
            fh.write("\t".join(str(round(r[c], 4)) if isinstance(r[c], float) else str(r[c]) for c in pcols) + "\n")

    summ, verdict = [], []
    for mapping in data:
        for subset in ("all", "no_intermediate_all3"):
            rs = [r for r in per_lib if r["mapping"] == mapping and r["sites"] == subset]
            if not rs:
                continue
            byg = {}
            for g in ("D", "P37", "P55", EXCLUDED):
                gr = [r for r in rs if r["group"] == g and r["n_inf"] > 0]
                if not gr:
                    continue
                vals = {k: [r[k] for r in gr] for k in ("f_B", "f_H", "f_int", "read_B", "n_inf")}
                byg[g] = {k: (st.median(v), min(v), max(v)) for k, v in vals.items()}
                summ.append(dict(mapping=mapping, sites=subset, group=g, n_lib=len(gr),
                                 **{f"{k}_{t}": round(byg[g][k][i], 4) for k in vals for i, t in enumerate(("median", "min", "max"))}))
            if "D" in byg and "P37" in byg:
                p37_ok = byg["P37"]["f_H"][0] >= 0.95
                cls = classify(byg["D"]["f_B"][0], byg["D"]["f_B"][1], 1 - byg["D"]["f_B"][0], 1 - byg["P37"]["f_H"][0])
                p55 = byg.get("P55")
                p55_neither = p55 is not None and p55["f_B"][0] < 0.95 and p55["f_H"][0] < 0.95
                verdict.append(f"{mapping}\t{subset}\tP37_control_pass={p37_ok}\tD_class={cls}\tP55_neither={p55_neither}\t"
                               f"D_fB_median={byg['D']['f_B'][0]:.4f}\tD_fB_min={byg['D']['f_B'][1]:.4f}\t"
                               f"P37_fH_median={byg['P37']['f_H'][0]:.4f}")
    scols = list(summ[0].keys())
    with open(os.path.join(a.out, "per_genotype.tsv"), "w") as fh:
        fh.write("\t".join(scols) + "\n")
        for r in summ:
            fh.write("\t".join(str(r[c]) for c in scols) + "\n")

    # D per subgenome and per chromosome (STAR, pooled across D libraries, site-level on pooled reads)
    with open(os.path.join(a.out, "d_by_subgenome.tsv"), "w") as fh:
        fh.write("unit\tn_sites_inf\tD_sites_fracB_ge0.8\tD_sites_fracB_le0.2\tP37_sites_fracB_le0.2\tP55_sites_fracB_ge0.8\n")
        units = defaultdict(list)
        for r in pooled:
            units["subgenome_" + r["chrom"][-1]].append(r)
            units["chr_" + r["chrom"]].append(r)
        for u in sorted(units):
            rs = [r for r in units[u] if r["D_fracB"] != ""]
            if not rs:
                continue
            p37 = [r for r in units[u] if r["P37_fracB"] != ""]
            p55 = [r for r in units[u] if r["P55_fracB"] != ""]
            fh.write(f"{u}\t{len(rs)}\t{sum(r['D_fracB'] >= HI for r in rs) / len(rs):.4f}\t{sum(r['D_fracB'] <= LO for r in rs) / len(rs):.4f}\t"
                     f"{(sum(r['P37_fracB'] <= LO for r in p37) / len(p37)) if p37 else float('nan'):.4f}\t"
                     f"{(sum(r['P55_fracB'] >= HI for r in p55) / len(p55)) if p55 else float('nan'):.4f}\n")
    with open(os.path.join(a.out, "verdict.txt"), "w") as fh:
        fh.write("\n".join(verdict) + "\n")
    print("\n".join(verdict))


if __name__ == "__main__":
    main()
