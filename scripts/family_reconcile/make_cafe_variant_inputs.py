#!/usr/bin/env python3
"""CAFE5 robustness-variant inputs (2026-10-04, Codex review of analysis/gene_families).

Variants (designs own_AB and dabbi_AB each; gate max-min < 70 and all-zero rows dropped exactly
as scripts/gene_families/make_cafe_inputs.py):
  noZ    Zoysia column dropped (allotetraploid, not split into subgenomes); tree tree_<d>.noZ.nwk
  TEfilt baseline tree; tef genes whose used-transcript CDS is >= 80% TE (te_overlap.py) removed
         from all four tef sets (own A/B, Dabbi A/B), and orthogroups whose own hap1 members are
         mostly TE-derived by Pfam (>= 50% of Pfam-annotated own members carry a TE Pfam in
         TE_PFAM) dropped entirely.
  clock  baseline counts; chronos strict-clock tree tree_<d>.clock.nwk
  mpl    baseline counts; chronoMPL tree tree_<d>.mpl.nwk
Usage: make_cafe_variant_inputs.py --counts orthogroup_counts_annotated.tsv(.gz) --variant V
           --treedir DIR --outdir OUT [--orthogroups Orthogroups.tsv --te own.tsv,dabbi.tsv
           --pfam own_pfam.tsv]
"""
import argparse
import os
import shutil

import pandas as pd

OUT = ["ecu", "oth", "zjn", "sbi", "sit", "osa"]
TEF = ["EtefOwnA", "EtefOwnB", "EtefDabbiA", "EtefDabbiB"]
# Pfam domains of transposable elements (retrotransposon RT/RNase H/integrase/gag, DNA transposases,
# MULE/FAR1, hAT, CACTA/En-Spm, Harbinger, Helitron, and the TE-borne Ulp1 protease domain).
TE_PFAM = {
    "PF00078", "PF07727", "PF13456", "PF13966", "PF00665", "PF13683", "PF17921", "PF17917",
    "PF17919", "PF03732", "PF14223", "PF14244", "PF13976", "PF13975", "PF08284", "PF03078",
    "PF04195", "PF10551", "PF03101", "PF03108", "PF09322", "PF13359", "PF05699", "PF14372",
    "PF03004", "PF03017", "PF14214", "PF05970", "PF13963", "PF13952", "PF13960", "PF02902",
    "PF02992", "PF04827", "PF03184",
}


def write(df, path):
    with open(path, "w") as fh:
        fh.write("Desc\tFamily ID\t" + "\t".join(df.columns) + "\n")
        for og, r in df.iterrows():
            fh.write("(null)\t" + og + "\t" + "\t".join(str(int(x)) for x in r) + "\n")


def te_og_flags(og_members, pfam_path):
    pf = pd.read_csv(pfam_path, sep="\t", header=None, names=["tx", "pfam", "desc", "ipr", "ipr_desc"])
    pf["gene"] = pf.tx.str.replace(r"\.t\d+$", "", regex=True)
    ann = pf.groupby("gene").pfam.apply(set)
    rows = []
    for og, genes in og_members.items():
        annotated = [g for g in genes if g in ann.index]
        te = [g for g in annotated if ann[g] & TE_PFAM]
        rows.append({"og": og, "own_members": len(genes), "own_pfam_annotated": len(annotated),
                     "own_te_pfam": len(te),
                     "te_derived": bool(annotated) and len(te) / len(annotated) >= 0.5})
    return pd.DataFrame(rows).set_index("og")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--counts", required=True)
    ap.add_argument("--variant", required=True, choices=["noZ", "TEfilt", "clock", "mpl"])
    ap.add_argument("--treedir", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--orthogroups")
    ap.add_argument("--te")
    ap.add_argument("--pfam")
    ap.add_argument("--te-threshold", type=float, default=0.8)
    a = ap.parse_args()
    c = pd.read_csv(a.counts, sep="\t", index_col=0)
    c = c[[x for x in c.columns if x.startswith("n_")]]
    c.columns = [x[2:] for x in c.columns]
    c = c[TEF + OUT]
    os.makedirs(a.outdir, exist_ok=True)
    out_cols = [x for x in OUT if not (a.variant == "noZ" and x == "zjn")]
    log = {}
    if a.variant == "TEfilt":
        te = pd.concat([pd.read_csv(p, sep="\t") for p in a.te.split(",")])
        te_genes = set(te.loc[te.te_frac >= a.te_threshold, "gene"])
        og = pd.read_csv(a.orthogroups, sep="\t", index_col=0)
        newc = c.copy()
        own_members = {}
        for s in TEF:
            col = og[s].fillna("")
            mem = col.map(lambda x: [g for g in x.split(", ") if g])
            newc[s] = mem.map(lambda gs: sum(g not in te_genes for g in gs)).reindex(c.index).fillna(0).astype(int)
            if s.startswith("EtefOwn"):
                for o, gs in mem.items():
                    own_members.setdefault(o, []).extend(gs)
        flags = te_og_flags(own_members, a.pfam)
        flags.to_csv(os.path.join(a.outdir, "te_og_flags.tsv"), sep="\t")
        drop = set(flags.index[flags.te_derived])
        log["tef_genes_te_ge_threshold"] = {s: int(te[(te.set == s) & (te.te_frac >= a.te_threshold)].shape[0]) for s in TEF}
        log["te_derived_ogs"] = len(drop)
        c = newc.drop(index=[o for o in drop if o in newc.index])
    for d, tef in (("own_AB", ["EtefOwnA", "EtefOwnB"]), ("dabbi_AB", ["EtefDabbiA", "EtefDabbiB"])):
        df = c[tef + out_cols]
        df = df[df.sum(axis=1) > 0]
        diff = df.max(axis=1) - df.min(axis=1)
        keep = diff < 70
        write(df[keep], os.path.join(a.outdir, f"{d}.gated.tsv"))
        df[~keep].assign(max_minus_min=diff[~keep]).to_csv(os.path.join(a.outdir, f"{d}.gate70_excluded.tsv"), sep="\t")
        tree = {"noZ": f"tree_{d}.noZ.nwk", "clock": f"tree_{d}.clock.nwk", "mpl": f"tree_{d}.mpl.nwk",
                "TEfilt": f"tree_{d}.nwk"}[a.variant]
        shutil.copy(os.path.join(a.treedir, tree), os.path.join(a.outdir, f"tree_{d}.nwk"))
        log[d] = {"families": int(len(df)), "kept": int(keep.sum()), "excluded": int((~keep).sum()), "tree": tree}
    print(a.variant, log)


if __name__ == "__main__":
    main()
