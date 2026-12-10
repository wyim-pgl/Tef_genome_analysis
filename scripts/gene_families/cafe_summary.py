#!/usr/bin/env python3
"""Summarise CAFE5 runs into tef-lineage expansion/contraction calls.

Usage: cafe_summary.py <cafe_dir> <orthogroup_counts_annotated.tsv> <outdir>
Runs read (if present): <design>_k1e (Base_*), <design>_k3e (Gamma_*), and the
pangenome-mirror cafe_k4 (Gamma_*, own_AB ungated).
Per run: family p-values are BH-adjusted within the families CAFE evaluated in that run.
Branch call on branch X: family q < 0.05, branch probability on X < 0.05, change on X
(> 0 expansion, < 0 contraction). Branches: A tip, B tip, tef stem (MRCA of A and B,
i.e. the diploid-progenitor-ancestor branch after the split from curvula) or merged
Etef tip. Replicated tef call = same branch/direction in own_AB and dabbi_AB.
"""
import collections
import json
import os
import re
import sys

import numpy as np
import pandas as pd


def bh(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    q = p[o] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(len(p))
    out[o] = np.minimum(q, 1)
    return out


def read_run(d, prefix):
    fr = pd.read_csv(os.path.join(d, f"{prefix}_family_results.txt"), sep="\t")
    fr.columns = ["family", "p", "sig"]
    fr = fr.set_index("family")
    fr["q"] = bh(fr.p.values)
    ch = pd.read_csv(os.path.join(d, f"{prefix}_change.tab"), sep="\t", index_col=0)
    bp = pd.read_csv(os.path.join(d, f"{prefix}_branch_probabilities.tab"), sep="\t",
                     index_col=0, na_values=["N/A"])
    tree = next(l for l in open(os.path.join(d, f"{prefix}_asr.tre")) if "TREE " in l and "=" in l)
    return fr, ch, bp, tree


def branches(cols, tree):
    tips = {re.sub(r"<\d+>$", "", c): c for c in cols if not c.startswith("<")}
    out = {}
    a = next((k for k in tips if k.endswith("A") and k.startswith("Etef")), None)
    b = next((k for k in tips if k.endswith("B") and k.startswith("Etef")), None)
    if a and b:
        out["A_tip"], out["B_tip"] = tips[a], tips[b]
        m = re.search(re.escape(tips[a]) + r"[^,()]*,\s*" + re.escape(tips[b]) + r"[^()]*\)(<\d+>)", tree)
        out["tef_stem"] = m.group(1)
    elif "Etef" in tips:
        out["Etef_tip"] = tips["Etef"]
    return out


def calls(fr, ch, bp, br):
    rows = []
    for name, col in br.items():
        sig = (fr.q < 0.05).reindex(ch.index).fillna(False) & (bp[col] < 0.05).reindex(ch.index).fillna(False)
        for direction, mask in (("expansion", ch[col] > 0), ("contraction", ch[col] < 0)):
            for fam in ch.index[sig & mask]:
                rows.append({"family": fam, "branch": name, "direction": direction,
                             "change": int(ch.at[fam, col]), "q": fr.at[fam, "q"]})
    return pd.DataFrame(rows, columns=["family", "branch", "direction", "change", "q"])


def main():
    cdir, counts_p, od = sys.argv[1:4]
    os.makedirs(od, exist_ok=True)
    counts = pd.read_csv(counts_p, sep="\t", index_col=0)
    runs = {}
    for design in ("own_AB", "dabbi_AB", "own_merged"):
        for k, prefix in (("k1e", "Base"), ("k3e", "Gamma")):
            d = os.path.join(cdir, f"{design}_{k}")
            if os.path.exists(os.path.join(d, f"{prefix}_family_results.txt")):
                runs[f"{design}_{k}"] = read_run(d, prefix)
    if os.path.exists(os.path.join(cdir, "cafe_k4", "Gamma_family_results.txt")):
        runs["mirror_own_AB_ungated_k4"] = read_run(os.path.join(cdir, "cafe_k4"), "Gamma")
    summary, allcalls = {}, []
    for name, (fr, ch, bp, tree) in runs.items():
        br = branches(ch.columns, tree)
        cl = calls(fr, ch, bp, br)
        cl.insert(0, "run", name)
        allcalls.append(cl)
        res_txt = os.path.join(cdir, name.replace("mirror_own_AB_ungated_k4", "cafe_k4"),
                               "Gamma_results.txt" if "k1e" not in name else "Base_results.txt")
        params = open(res_txt).read().strip().splitlines()[:4] if os.path.exists(res_txt) else []
        summary[name] = {"families_evaluated": int(len(fr)), "family_p<0.05": int((fr.p < 0.05).sum()),
                         "family_q<0.05": int((fr.q < 0.05).sum()), "branches": br, "model": params,
                         "calls": cl.groupby(["branch", "direction"]).size().to_dict() if len(cl) else {}}
        summary[name]["calls"] = {f"{k[0]}|{k[1]}": int(v) for k, v in summary[name]["calls"].items()}
    allc = pd.concat(allcalls) if allcalls else pd.DataFrame()
    allc.to_csv(os.path.join(od, "cafe_branch_calls.tsv"), sep="\t", index=False)
    # replication own_AB vs dabbi_AB per model
    rep_rows = []
    for k in ("k1e", "k3e"):
        o, d = f"own_AB_{k}", f"dabbi_AB_{k}"
        if o not in runs or d not in runs:
            continue
        so = allc[allc.run == o].set_index(["family", "branch", "direction"])
        sd = allc[allc.run == d].set_index(["family", "branch", "direction"])
        both = so.index.intersection(sd.index)
        for fam, branch, direction in both:
            r = {"model": k, "family": fam, "branch": branch, "direction": direction,
                 "own_change": so.at[(fam, branch, direction), "change"],
                 "dabbi_change": sd.at[(fam, branch, direction), "change"],
                 "own_q": so.at[(fam, branch, direction), "q"], "dabbi_q": sd.at[(fam, branch, direction), "q"]}
            rep_rows.append(r)
        summary[f"replicated_{k}"] = pd.DataFrame(rep_rows)[lambda x: x.model == k].groupby(
            ["branch", "direction"]).size().rename(lambda t: f"{t[0]}|{t[1]}" if isinstance(t, tuple) else t).to_dict() if rep_rows else {}
        summary[f"replicated_{k}"] = {("|".join(kk) if isinstance(kk, tuple) else kk): int(v)
                                      for kk, v in summary[f"replicated_{k}"].items()}
    # pangenome-mirror (own_AB, ungated, -k 4, no error model): replication against Dabbi runs
    if "mirror_own_AB_ungated_k4" in runs:
        sm = set(map(tuple, allc[allc.run == "mirror_own_AB_ungated_k4"][["family", "branch", "direction"]].values))
        for k in ("k1e", "k3e"):
            if f"dabbi_AB_{k}" in runs:
                sd = set(map(tuple, allc[allc.run == f"dabbi_AB_{k}"][["family", "branch", "direction"]].values))
                cnt = collections.Counter((b, d) for _, b, d in sm & sd)
                summary[f"mirror_k4_replicated_in_dabbi_{k}"] = {f"{b}|{d}": int(n) for (b, d), n in cnt.items()}
    rep = pd.DataFrame(rep_rows)
    if len(rep):
        ann = counts[[c for c in counts.columns if c.startswith("n_")] + ["n_flagged_own_genes", "pfam_top_own"]]
        rep = rep.join(ann, on="family")
        # stable across k1e and k3e
        key = rep.groupby(["family", "branch", "direction"]).model.nunique()
        rep["in_k1e_and_k3e"] = rep.set_index(["family", "branch", "direction"]).index.map(lambda t: key[t] == 2)
        rep = rep.sort_values(["model", "branch", "direction", "own_change"], ascending=[True, True, True, False])
    rep.to_csv(os.path.join(od, "cafe_replicated_tef_calls.tsv"), sep="\t", index=False)
    if len(rep):
        summary["replicated_in_both_models"] = {
            f"{b}|{d}": int(n) for (b, d), n in
            rep[(rep.model == "k1e") & rep.in_k1e_and_k3e].groupby(["branch", "direction"]).size().items()}
    json.dump(summary, open(os.path.join(od, "cafe_summary.json"), "w"), indent=1, default=str)
    print(json.dumps(summary, indent=1, default=str))


if __name__ == "__main__":
    main()
