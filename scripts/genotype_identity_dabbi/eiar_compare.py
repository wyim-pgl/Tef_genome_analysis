#!/usr/bin/env python3
"""Compare pooled RNA genotypes of each tef group with the 220 EIAR panel samples (Dabbi coordinates).

Inputs: eiar/<group>/panel_ad.tsv (bcftools query CHROM POS REF ALT AD), a panel GT matrix
(bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n', header = sample names), and sites/sites.tsv.
Outputs (in --out): eiar_nearest.tsv (all panel samples ranked per group), eiar_summary.tsv,
eiar_diag_overlap.tsv (panel genotypes of Dabbi-T-1 = teff_201 at the assembly diagnostic sites).
"""
import argparse
import gzip
import os
import statistics as st

MIN_DP = 10
DABBI = "teff_201_cleaned.bam"
COMP = str.maketrans("ACGT", "TGCA")


def rna_dosage(path):
    out = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            out[(f[0], int(f[1]))] = (f[2].upper(), f[3].upper().split(","), f[4])
    return out


def gt_dose(gt):
    if gt in ("./.", ".", ".|."):
        return None
    a = gt.replace("|", "/").split("/")
    if any(x not in ("0", "1") for x in a):
        return None
    return sum(int(x) for x in a)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", required=True)
    ap.add_argument("--panel-gt", required=True, help="gzipped bcftools query GT matrix with #header")
    ap.add_argument("--groups", nargs="+", default=["D", "P37", "P55", "P37C_1_Rep3"])
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    calls = {}
    for g in a.groups:
        raw = rna_dosage(os.path.join(a.work, "eiar", g, "panel_ad.tsv"))
        calls[g] = raw
    diag = {}
    with open(os.path.join(a.work, "sites", "sites.tsv")) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            r = dict(zip(hdr, line.rstrip("\n").split("\t")))
            hap_d = r["hap1_allele"] if r["strand"] == "+" else r["hap1_allele"].translate(COMP)
            diag[(r["dabbi_contig"], int(r["dabbi_pos"]))] = (r["dabbi_allele_dabbi_strand"], hap_d)

    stats = {g: {} for g in a.groups}  # sample -> [n, diff]
    gdose_n = {g: 0 for g in a.groups}
    diag_rows = []
    with gzip.open(a.panel_gt, "rt") as fh:
        header = fh.readline().lstrip("#").rstrip("\n").split("\t")
        samples = [h.split("]")[-1].split(":")[0] for h in header[4:]]
        for g in a.groups:
            stats[g] = {s: [0, 0] for s in samples}
        di = samples.index(DABBI)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            key = (f[0], int(f[1]))
            ref, alt = f[2].upper(), f[3].upper()
            doses = None
            if key in diag:
                d = gt_dose(f[4 + di])
                diag_rows.append((f[0], f[1], ref, alt, diag[key][0], diag[key][1], f[4 + di], d))
            for g in a.groups:
                rec = calls[g].get(key)
                if rec is None or rec[0] != ref:
                    continue
                alleles = [rec[0]] + rec[1]
                ad = [0 if x == "." else int(x) for x in rec[2].split(",")] if rec[2] not in (".", "") else []
                c = dict(zip(alleles, ad))
                nr, na = c.get(ref, 0), c.get(alt, 0)
                if nr + na < MIN_DP:
                    continue
                af = na / (nr + na)
                gd = 0 if af < 0.2 else (2 if af > 0.8 else 1)
                gdose_n[g] += 1
                if doses is None:
                    doses = [gt_dose(x) for x in f[4:]]
                for s, d in zip(samples, doses):
                    if d is None:
                        continue
                    st_ = stats[g][s]
                    st_[0] += 1
                    st_[1] += abs(gd - d)
    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, "eiar_nearest.tsv"), "w") as fo, open(os.path.join(a.out, "eiar_summary.tsv"), "w") as fs:
        fo.write("group\trank\tpanel_sample\tn_shared\tdist_1_minus_IBS\n")
        fs.write("group\trna_called_sites\tnearest\tnearest_dist\tsecond\tsecond_dist\tdabbi_T1_rank\tdabbi_T1_dist\tpanel_median_dist\n")
        for g in a.groups:
            ranked = sorted(((v[1] / (2 * v[0]), s, v[0]) for s, v in stats[g].items() if v[0] >= 200))
            for i, (dist, s, n) in enumerate(ranked, 1):
                fo.write(f"{g}\t{i}\t{s}\t{n}\t{dist:.4f}\n")
            rank = next((i for i, (_, s, _) in enumerate(ranked, 1) if s == DABBI), None)
            dd = next((d for d, s, _ in ranked if s == DABBI), float("nan"))
            fs.write(f"{g}\t{gdose_n[g]}\t{ranked[0][1]}\t{ranked[0][0]:.4f}\t{ranked[1][1]}\t{ranked[1][0]:.4f}\t{rank}\t{dd:.4f}\t"
                     f"{st.median(d for d, _, _ in ranked):.4f}\n")
    with open(os.path.join(a.out, "eiar_diag_overlap.tsv"), "w") as fh:
        fh.write("dabbi_contig\tdabbi_pos\tpanel_ref\tpanel_alt\tdabbi_allele\thap1_allele_dabbi_strand\tteff_201_GT\tteff_201_alt_dose\n")
        for r in diag_rows:
            fh.write("\t".join(map(str, r)) + "\n")
    print(open(os.path.join(a.out, "eiar_summary.tsv")).read())
    ok = [r for r in diag_rows if r[2] == r[4] and r[3] == r[5]]
    print("diag sites in panel:", len(diag_rows), "allele-consistent:", len(ok),
          "teff_201 dose counts:", {k: sum(1 for r in ok if r[7] == k) for k in (0, 1, 2, None)})


if __name__ == "__main__":
    main()
