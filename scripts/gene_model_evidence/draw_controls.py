#!/usr/bin/env python3
"""Draw expression-, exon-count- and mappability-matched random control genes (protocol.md).

Reads only models.tsv (exon count), mappability_gene.tsv and v1 DE baseMean, never the
junction/coding/homolog/Helixer evidence.
Usage: draw_controls.py --raw <dir> --root <repo> --out <analysis/gene_model_evidence>
"""
import argparse
import csv
import gzip
import math
import random
from pathlib import Path

N_PER, SEED = 5, 20261004
GENO = ("D", "P37", "P55")


def exon_bin(n):
    n = int(n)
    return "1" if n == 1 else "2" if n == 2 else "3" if n == 3 else "4-5" if n <= 5 else "6-9" if n <= 9 else ">=10"


def su_bin(v):
    if v in ("NA", ""):
        return "NA"
    v = float(v)
    return "<0.5" if v < 0.5 else "0.5-0.9" if v < 0.9 else "0.9-0.99" if v < 0.99 else ">=0.99"


def deciles(values):
    s = sorted(values)
    cuts = [s[int(len(s) * k / 10)] for k in range(1, 10)]
    return lambda v: sum(v >= c for c in cuts)


def draw(members, strata, pool_by, rng, n_per=N_PER):
    """members: list of genes; strata[g] = (decile, exon_bin, su_bin); pool_by[(d,e,s)] = list.
    Returns list of (member, control, widened) and shortfall count."""
    used, out, short = set(), [], 0
    for g in sorted(members):
        d, e, s = strata[g]
        got = []
        for w in (0, 1, 2):
            cands = sorted({c for dd in range(d - w, d + w + 1) for c in pool_by.get((dd, e, s), ())} - used)
            rng.shuffle(cands)
            for c in cands:
                if len(got) == n_per:
                    break
                got.append((c, w))
                used.add(c)
            if len(got) == n_per:
                break
        short += n_per - len(got)
        out += [(g, c, w) for c, w in got]
    return out, short


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", required=True)
    ap.add_argument("--root", default=".")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    raw, R, out = Path(a.raw), Path(a.root), Path(a.out)
    nex = {r["gene"]: r["n_exons"] for r in csv.DictReader(gzip.open(raw / "models.tsv.gz", "rt"), delimiter="\t")}
    su = {r["gene"]: r["self_unique"] for r in csv.DictReader(open(raw / "mappability_gene.tsv"), delimiter="\t")}
    bm = {}
    for g in GENO:
        p = R / f"analysis/genome_publication/rna_annotation_impact/inputs/de_simple__DE_simple_{g}.csv"
        for r in csv.DictReader(open(p)):
            try:
                v = float(r["baseMean"])
            except ValueError:
                continue
            if math.isfinite(v):
                bm.setdefault(r["gene"], []).append(v)
    expr = {g: math.log2(sum(v) / len(v) + 1) for g, v in bm.items() if len(v) == len(GENO) and g in nex}
    dec = deciles(list(expr.values()))
    strata = {g: (dec(x), exon_bin(nex[g]), su_bin(su[g])) for g, x in expr.items()}
    sets = {}
    for r in csv.DictReader(open(out / "ledger_sets.tsv"), delimiter="\t"):
        sets.setdefault(r["set"], set()).add(r["gene"])
    claim = set().union(*sets.values())
    pool_by = {}
    for g, st in strata.items():
        if g not in claim:
            pool_by.setdefault(st, []).append(g)
    rng = random.Random(SEED)
    with open(out / "controls.tsv", "w") as fh:
        fh.write("set\trole\tgene\tcopy\tunit\tpartner\tselection_note\n")
        for name in sets:
            mem = [g for g in sets[name] if g in strata]
            pairs, short = draw(mem, strata, pool_by, rng)
            for m, c, w in pairs:
                d, e, s = strata[m]
                fh.write(f"CTRL_{name}\tcontrol\t{c}\t\t{m}\t\tmatched to {m}: decile {d} (widened {w}), exons {e}, self_unique {s}\n")
            print(f"{name}: members {len(sets[name])} (with baseMean {len(mem)}), controls {len(pairs)}, shortfall {short}")


if __name__ == "__main__":
    main()
