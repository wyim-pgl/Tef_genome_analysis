#!/usr/bin/env python3
"""Gene coordinates, orthogroups, Pfam families and tandem arrays for own hap1, Dabbi and curvula.

Run on pronghorn (paths relative to ~/scratch/data/Teff). PLAN.md Q3 definitions:
  arrays_og10  = same orthogroup, consecutive members <= 10 gene positions apart (family_reconcile rule)
  arrays_og50k = same orthogroup, consecutive members <= 50 kb apart (p55_focus collapse)
  family arrays: same rules with the Pfam family as key.
Outputs (in OUT): genes.tsv.gz, families.tsv.gz, report.txt
"""
import gzip
import os
import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import p37cur_lib as L  # noqa: E402

T = Path(os.path.expanduser("~/scratch/data/Teff"))
OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else T / "p37_curvula_genes_20261027" / "tandem"
OUT.mkdir(parents=True, exist_ok=True)
OGF = T / "gene_families_20261003/of_out/Results_teff10/Orthogroups/Orthogroups.tsv"
GMAP = T / "gene_families_20261003/gene_map.tsv"
HAP1 = T / "ref/HAP1.bed"
DABBI = T / "ab_label/Eragrostis_tef.Salk_teff_dabbi_3.0.63.chr.gff3.gz"
ECURV = T / "ref_ecurv/Eragrostis_curvula.CERZOS_E.curvula1.0.63.gtf.gz"
HMM = T / "p37_curvula_genes_20261027/hmm_out"

FAMILY = {  # Pfam NAME -> family (PLAN.md Q2)
    "Dehydrin": "dehydrin", "LEA_2": "LEA", "LEA_3a": "LEA", "LEA_1": "LEA", "LEA_4": "LEA",
    "LEA_5": "LEA", "SMP": "LEA", "HSP20": "HSP20", "HSP70": "HSP70", "HSP90": "HSP90",
    "DnaJ": "DnaJ", "HSF_DNA-bind": "HSF", "PP2C": "PP2C", "MIP": "aquaporin_MIP",
    "Glyco_transf_8": "GT8_GolS", "Raffinose_syn": "raffinose_synthase", "RPE65": "NCED_CCD",
    "Polyketide_cyc2": "PYR_PYL", "Glyco_transf_20": "TPS", "Trehalose_PPase": "TPP",
    "FAE1_CUT1_RppA": "KCS", "CER1-like_C": "CER1_CER3", "NAM": "NAC", "WRKY": "WRKY",
    "AP2": "AP2_ERF", "bZIP_1": "bZIP",
}
log = open(OUT / "report.txt", "w")


def say(*a):
    print(*a)
    print(*a, file=log)


# ---- coordinates
hap1 = pd.read_csv(HAP1, sep="\t", header=None, names=["chrom", "start", "end", "gene", "score", "strand"])
hap1["genome"] = "own"
rows = []
with gzip.open(DABBI, "rt") as fh:
    for line in fh:
        f = line.split("\t")
        if len(f) > 8 and f[2] == "gene":
            m = re.search(r"gene_id=([^;\n]+)", f[8])
            rows.append((f[0], int(f[3]), int(f[4]), m.group(1)))
dab = pd.DataFrame(rows, columns=["chrom", "start", "end", "gene"])
dab["genome"] = "dabbi"
rows = []
with gzip.open(ECURV, "rt") as fh:
    for line in fh:
        f = line.split("\t")
        if len(f) > 8 and f[2] == "gene":
            m = re.search(r'gene_id "([^"]+)"', f[8])
            rows.append((f[0], int(f[3]), int(f[4]), m.group(1)))
ecu = pd.DataFrame(rows, columns=["chrom", "start", "end", "gene"])
ecu["genome"] = "curvula"
genes = pd.concat([hap1[["genome", "gene", "chrom", "start", "end"]], dab, ecu], ignore_index=True)
genes["sub"] = ""
genes.loc[genes.genome == "own", "sub"] = genes.loc[genes.genome == "own", "chrom"].str[-1]
genes.loc[genes.genome == "dabbi", "sub"] = genes.loc[genes.genome == "dabbi", "chrom"].str[-1]
say("genes with coordinates:", genes.groupby("genome").size().to_dict())

# ---- orthogroups
with open(OGF) as fh:
    og = L.parse_orthogroups(fh, sets={"EtefOwnA", "EtefOwnB", "EtefDabbiA", "EtefDabbiB", "ecu"})
gmap = pd.read_csv(GMAP, sep="\t")
tx2g = dict(zip(gmap["transcript"], gmap["gene"]))
og["gene"] = og["gene"].map(lambda x: tx2g.get(x, x))
og["genome"] = og["set"].map({"EtefOwnA": "own", "EtefOwnB": "own", "EtefDabbiA": "dabbi",
                              "EtefDabbiB": "dabbi", "ecu": "curvula"})
og = og.drop_duplicates(["genome", "gene"])
genes = genes.merge(og[["genome", "gene", "og"]], on=["genome", "gene"], how="left")
say("genes with coordinates and an orthogroup:", genes.dropna(subset=["og"]).groupby("genome").size().to_dict())
say("orthogroup genes without coordinates:",
    og.merge(genes[["genome", "gene"]], how="left", indicator=True).query("_merge=='left_only'")
    .groupby("genome").size().to_dict())

# ---- tandem arrays on orthogroup key
genes["arr_og10"] = ""
genes["arr_og50k"] = ""
for gn, sub in genes.dropna(subset=["og"]).groupby("genome"):
    s = sub.rename(columns={"og": "key"})
    allg = genes[genes.genome == gn][["gene", "chrom", "start"]]
    genes.loc[s.index, "arr_og10"] = gn + ":" + L.call_arrays(s, max_gene_gap=10, all_genes=allg).replace("", pd.NA).fillna("")
    genes.loc[s.index, "arr_og50k"] = gn + ":" + L.call_arrays(s, max_gene_gap=None, max_bp_gap=50_000).replace("", pd.NA).fillna("")
for c in ("arr_og10", "arr_og50k"):
    genes.loc[genes[c].str.endswith(":"), c] = ""
for gn, sub in genes.groupby("genome"):
    n_og = sub["og"].notna().sum()
    for c in ("arr_og10", "arr_og50k"):
        inarr = (sub[c] != "").sum()
        say(f"{gn} {c}: genes in arrays {inarr} / {n_og} OG genes ({100*inarr/max(n_og,1):.1f} %), arrays {sub.loc[sub[c]!='', c].nunique()}")

# ---- Pfam families
fam_rows = []
for sp, gn in (("EtefOwnA", "own"), ("EtefOwnB", "own"), ("EtefDabbiA", "dabbi"), ("EtefDabbiB", "dabbi"), ("ecu", "curvula")):
    p = HMM / f"{sp}.domtbl"
    for line in open(p):
        if line.startswith("#"):
            continue
        f = line.split()
        fam_rows.append((gn, tx2g.get(f[0], f[0]), f[3]))
hits = pd.DataFrame(fam_rows, columns=["genome", "gene", "pfam"]).drop_duplicates()
fam = hits.assign(family=hits["pfam"].map(FAMILY)).dropna(subset=["family"])
# P5CS = AA_kinase + Aldedh in the same protein
both = hits.groupby(["genome", "gene"])["pfam"].agg(set)
p5 = both[both.map(lambda s: {"AA_kinase", "Aldedh"} <= s)].reset_index()[["genome", "gene"]]
p5["pfam"] = "AA_kinase+Aldedh"
p5["family"] = "P5CS"
fam = pd.concat([fam, p5], ignore_index=True)
fam_sub = fam.copy()
fam_sub["subfamily"] = fam_sub["pfam"]
fam = fam.drop_duplicates(["genome", "gene", "family"])
fam = fam.merge(genes[["genome", "gene", "chrom", "start", "end", "sub"]], on=["genome", "gene"], how="left")
say("family genes without coordinates:", fam["chrom"].isna().groupby(fam["genome"]).sum().to_dict())
fam["arr_fam10"] = ""
fam["arr_fam50k"] = ""
for gn, sub in fam.dropna(subset=["chrom"]).groupby("genome"):
    s = sub.rename(columns={"family": "key"})
    allg = genes[genes.genome == gn][["gene", "chrom", "start"]]
    fam.loc[s.index, "arr_fam10"] = L.call_arrays(s, max_gene_gap=10, all_genes=allg).fillna("")
    fam.loc[s.index, "arr_fam50k"] = L.call_arrays(s, max_gene_gap=None, max_bp_gap=50_000).fillna("")
fam_sub[["genome", "gene", "pfam", "family"]].to_csv(OUT / "pfam_hits.tsv.gz", sep="\t", index=False)
fam.to_csv(OUT / "families.tsv.gz", sep="\t", index=False)
genes.to_csv(OUT / "genes.tsv.gz", sep="\t", index=False)
say("wrote", OUT)
