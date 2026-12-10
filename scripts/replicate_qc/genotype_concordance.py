#!/usr/bin/env python3
"""Genotype identity of the 72 tef libraries from SNVs in the top-2,000 expressed genes.

Usage: bcftools view -v snps -m2 -M2 calls.vcf.gz | genotype_concordance.py OUTDIR
Writes OUTDIR/genotype_concordance_matrix.tsv, genotype_pair_summary.tsv,
genotype_per_library.tsv, genotype_rare_sharing.tsv, genotype_report.txt.

Site filter: QUAL >= 30, DP >= 10 in >= 60 of 72 libraries, and not 'het everywhere'
(> 50 % of called libraries het in every line = homoeolog / paralog mismapping or editing).
"""
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rqc  # noqa: E402

FLAG = ["P55_3_Rep3", "P37_3_Rep1"]
LINES = ["D", "P37", "P55"]
out_lines = []


def say(s=""):
    out_lines.append(str(s))
    print(s)


def main(outdir):
    out = Path(outdir); out.mkdir(parents=True, exist_ok=True)
    samples, sites, gts, afs = rqc.parse_vcf_ad(sys.stdin, min_dp=10, min_qual=30.0)
    names = [Path(s).stem for s in samples]
    line = np.array([rqc.parse_sample(n)["genotype"] for n in names])
    G = np.array([[np.nan if x is None else x for x in r] for r in gts], dtype=float)
    AF = np.array(afs, dtype=float)
    say(f"biallelic SNV records QUAL >= 30: {len(sites):,}")
    called = (~np.isnan(G)).sum(axis=1)
    keep = called >= 60
    het_all = np.ones(len(G), dtype=bool)
    for ln in LINES:
        cl = G[:, line == ln]
        n = (~np.isnan(cl)).sum(axis=1)
        het_all &= ((cl == 1).sum(axis=1) > 0.5 * np.maximum(n, 1))
    keep &= ~het_all
    say(f"called (DP >= 10) in >= 60 libraries: {int((called >= 60).sum()):,}; "
        f"removed 'het in every line': {int(((called >= 60) & het_all).sum()):,}; kept {int(keep.sum()):,}")
    G, AF = G[keep], AF[keep]
    gl = [[None if np.isnan(x) else int(x) for x in r] for r in G]
    n, c = rqc.pairwise_concordance(gl, min_sites=50)
    cm = pd.DataFrame(c, index=names, columns=names).round(4)
    cm.to_csv(out / "genotype_concordance_matrix.tsv", sep="\t")
    pd.DataFrame(n, index=names, columns=names).to_csv(out / "genotype_shared_sites.tsv", sep="\t")
    # pair summary by line
    rows = []
    for a, b in [(x, y) for x in LINES for y in LINES if x <= y]:
        v = [cm.iloc[i, j] for i in range(len(names)) for j in range(len(names))
             if i < j and {line[i], line[j]} == {a, b} and (a != b or line[i] == a)
             and names[i] not in FLAG and names[j] not in FLAG]
        rows.append(dict(pair=f"{a}-{b}", n_pairs=len(v), min=np.nanmin(v), median=np.nanmedian(v), max=np.nanmax(v)))
    ps = pd.DataFrame(rows).round(4)
    ps.to_csv(out / "genotype_pair_summary.tsv", sep="\t", index=False)
    say("\npairwise concordance at variable sites (70 reference libraries: P55_3_Rep3 and P37_3_Rep1 excluded; P37C_1_Rep3 retained under original label):\n" + ps.to_string(index=False))
    # per library: concordance with each line, LOO line consensus match, alt burden, contamination
    per = []
    for i, s in enumerate(names):
        r = dict(sample=s, label_line=line[i])
        for ln in LINES:
            mates = [j for j in range(len(names)) if line[j] == ln and j != i and names[j] not in FLAG]
            r[f"conc_{ln}_median"] = round(float(np.nanmedian(cm.iloc[i, mates])), 4)
        cons = {ln: rqc.consensus(gl, [j for j in range(len(names)) if line[j] == ln and j != i
                                       and names[j] not in FLAG], min_called=6, min_agree=0.9) for ln in LINES}
        dm = rqc.diagnostic_match(gl, i, cons)
        for ln in LINES:
            r[f"diag_n"] = dm[ln][0]
            r[f"diag_match_{ln}"] = round(dm[ln][1], 4)
        r["best_line"] = max(LINES, key=lambda ln: dm[ln][1])
        gi = G[:, i]
        r["called_sites"] = int((~np.isnan(gi)).sum())
        r["nonref_frac"] = round(float(np.nanmean(gi > 0)), 4)
        r["het_frac"] = round(float(np.nanmean(gi == 1)), 4)
        # foreign-allele fraction at sites where the labelled line is hom and both other lines are
        # hom for the other allele (LOO consensus): reads carrying the foreign allele / depth
        own = np.array([np.nan if x is None else x for x in cons[line[i]]])
        oth = [np.array([np.nan if x is None else x for x in cons[ln]]) for ln in LINES if ln != line[i]]
        diag = (own != 1) & ~np.isnan(own) & np.all([(o != 1) & (o == 2 - own) for o in oth], axis=0)
        af = AF[:, i]
        foreign = np.where(own == 0, af, 1 - af)[diag & ~np.isnan(af)]
        r["foreign_sites"] = int(len(foreign))
        r["foreign_allele_frac_mean"] = round(float(np.mean(foreign)), 4) if len(foreign) else np.nan
        per.append(r)
    pl = pd.DataFrame(per).set_index("sample")
    # mixture decomposition on allele fractions: line reference = mean AF of the libraries whose
    # LOO consensus matches their label (self excluded), at sites where the three lines differ
    good = pl.best_line == pl.label_line
    for i, s in enumerate(names):
        refs = np.column_stack([np.nanmean(AF[:, [j for j in range(len(names)) if line[j] == ln and j != i
                                                  and good.iloc[j]]], axis=1) for ln in LINES])
        informative = (np.nanmax(refs, axis=1) - np.nanmin(refs, axis=1)) >= 0.8
        w, tot, rms, ns = rqc.mixture_weights(AF[informative, i], refs[informative])
        for ln, x in zip(LINES, w):
            pl.loc[s, f"mix_{ln}"] = round(float(x), 4)
        pl.loc[s, "mix_weight_sum"] = round(tot, 3)
        pl.loc[s, "mix_rms"] = round(rms, 4)
        pl.loc[s, "mix_sites"] = ns
    pl.to_csv(out / "genotype_per_library.tsv", sep="\t")
    ok = (pl.best_line == pl.label_line)
    say(f"\nLOO line-consensus best match == label: {int(ok.sum())} / {len(pl)}; mismatches: "
        f"{list(pl.index[~ok])}")
    say("per-line medians: " + pl.groupby("label_line")[["nonref_frac", "het_frac", "foreign_allele_frac_mean"]]
        .median().round(4).to_string())
    say("\nflagged libraries vs their line-mates:")
    cols = ["label_line", "conc_D_median", "conc_P37_median", "conc_P55_median", "diag_n", "diag_match_D",
            "diag_match_P37", "diag_match_P55", "nonref_frac", "het_frac", "foreign_sites", "foreign_allele_frac_mean", "mix_D", "mix_P37",
            "mix_P55", "mix_rms"]
    say(pl.loc[[s for s in pl.index if pl.loc[s, "label_line"] in ("P37", "P55")
                and rqc.parse_sample(s)["time"] in ("T2", "T3")], cols].to_string())
    say("\nmixture decomposition (NNLS on line allele fractions), all 72: max off-label weight "
        + ", ".join(f"{s} {1 - pl.loc[s, 'mix_' + pl.loc[s, 'label_line']]:.3f}"
                    for s in (1 - pl.apply(lambda x: x['mix_' + x['label_line']], axis=1)).sort_values(ascending=False).index[:5])
        + f"; median rms {pl.mix_rms.median():.4f}")
    bad = pl.index[~good]
    say("label-mismatched libraries: " + "; ".join(
        f"{s}: diag D/P37/P55 {pl.loc[s, 'diag_match_D']}/{pl.loc[s, 'diag_match_P37']}/{pl.loc[s, 'diag_match_P55']}, "
        f"mix D/P37/P55 {pl.loc[s, 'mix_D']}/{pl.loc[s, 'mix_P37']}/{pl.loc[s, 'mix_P55']} rms {pl.loc[s, 'mix_rms']}, "
        f"het {pl.loc[s, 'het_frac']}, nonref {pl.loc[s, 'nonref_frac']}" for s in bad))
    say(f"\nforeign-allele fraction, all 72: median {pl.foreign_allele_frac_mean.median():.4f}, "
        f"max {pl.foreign_allele_frac_mean.max():.4f} ({pl.foreign_allele_frac_mean.idxmax()})")
    # within-line rare-variant sharing (plant / pot fingerprint): genotypes carried by <= 3 libraries of the line
    rs = []
    for ln in LINES:
        idx = [j for j in range(len(names)) if line[j] == ln]
        sub = G[:, idx]
        cnt = {}
        for k in (1, 2):
            carriers = (sub == k) if k == 2 else (sub >= 1)
            ref_major = np.nanmean(sub == 0, axis=1) >= 0.5
            m = carriers & ref_major[:, None]
            nc = m.sum(axis=1)
            rare = (nc >= 2) & (nc <= 3)
            for a, b in combinations(range(len(idx)), 2):
                cnt[(a, b)] = cnt.get((a, b), 0) + int((m[rare, a] & m[rare, b]).sum())
        for (a, b), v in cnt.items():
            rs.append(dict(line=ln, a=names[idx[a]], b=names[idx[b]], shared_rare=v))
    rsd = pd.DataFrame(rs)
    rsd.to_csv(out / "genotype_rare_sharing.tsv", sep="\t", index=False)
    say("\nrare non-reference genotypes (2-3 carriers within the line) shared by library pairs; top pairs per line:")
    for ln in LINES:
        t = rsd[rsd.line == ln].sort_values("shared_rare", ascending=False)
        say(f"  {ln}: median {t.shared_rare.median():.0f}; top " +
            ", ".join(f"{x.a}~{x.b} {x.shared_rare}" for x in t.head(6).itertuples()))
        for s in FLAG:
            if rqc.parse_sample(s)["genotype"] == ln:
                u = t[(t.a == s) | (t.b == s)].head(4)
                say(f"    {s}: " + ", ".join(f"{x.a if x.b == s else x.b} {x.shared_rare}" for x in u.itertuples()))
    (out / "genotype_report.txt").write_text("\n".join(out_lines) + "\n")


if __name__ == "__main__":
    main(sys.argv[1])
