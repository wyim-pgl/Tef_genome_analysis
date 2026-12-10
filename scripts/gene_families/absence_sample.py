#!/usr/bin/env python3
"""Sample orthogroup 'absences' (and matched controls) for a genomic miniprot check,
then (mode 'score') classify the miniprot hits.

sample: absence_sample.py sample <Orthogroups.tsv> <out.tsv> [n=40] [seed=1]
full  : absence_sample.py full <Orthogroups.tsv> <out.tsv>   (all A/B-specific OG genes)
score : absence_sample.py score <absence_dir> <out.tsv>
One gene per sampled orthogroup (first listed gene). Categories -> target genome:
  own_not_dabbi   own gene, OG has no Dabbi gene           -> Dabbi genome
  dabbi_not_own   Dabbi gene, OG has no own gene            -> own hap1 genome (incl. unplaced)
  A_specific      own A gene, OG absent from own B & Dabbi B -> own B chromosomes
  B_specific      own B gene, OG absent from own A & Dabbi A -> own A chromosomes
  tef_specific    own gene, OG in own+Dabbi, no outgroup    -> E. curvula genome
  ctl_*           same targets, OGs with 1 gene in each of the 4 tef sets and in ecu
'ident' = miniprot np (positive aa) / aligned query aa.
Classes (best hit): intact = query cov >=0.9, no frameshift (fs) or in-frame stop (st);
disrupted = cov >=0.5 with fs/st >0; partial = cov 0.5-0.9 without fs/st; none = no hit with cov >=0.5.
"""
import csv
import glob
import os
import random
import re
import sys

TEF = ["EtefOwnA", "EtefOwnB", "EtefDabbiA", "EtefDabbiB"]
OUT = ["ecu", "oth", "zjn", "sbi", "sit", "osa"]


def sample(og_path, out_path, n=40, seed=1):
    rows = list(csv.DictReader(open(og_path), delimiter="\t"))
    rnd = random.Random(seed)

    def genes(r, s):
        return [g.strip() for g in (r.get(s) or "").split(",") if g.strip()]

    def cnt(r, s):
        return len(genes(r, s))

    defs = {
        "own_not_dabbi": (lambda r: (cnt(r, "EtefOwnA") + cnt(r, "EtefOwnB")) > 0 and cnt(r, "EtefDabbiA") + cnt(r, "EtefDabbiB") == 0,
                          ["EtefOwnA", "EtefOwnB"], "dabbi_full"),
        "dabbi_not_own": (lambda r: (cnt(r, "EtefDabbiA") + cnt(r, "EtefDabbiB")) > 0 and cnt(r, "EtefOwnA") + cnt(r, "EtefOwnB") == 0,
                          ["EtefDabbiA", "EtefDabbiB"], "own_full"),
        "A_specific": (lambda r: cnt(r, "EtefOwnA") and cnt(r, "EtefDabbiA") and not cnt(r, "EtefOwnB") and not cnt(r, "EtefDabbiB"),
                       ["EtefOwnA"], "own_B_chr"),
        "B_specific": (lambda r: cnt(r, "EtefOwnB") and cnt(r, "EtefDabbiB") and not cnt(r, "EtefOwnA") and not cnt(r, "EtefDabbiA"),
                       ["EtefOwnB"], "own_A_chr"),
        "tef_specific": (lambda r: not any(cnt(r, s) for s in OUT) and (cnt(r, "EtefOwnA") + cnt(r, "EtefOwnB")) and (cnt(r, "EtefDabbiA") + cnt(r, "EtefDabbiB")),
                         ["EtefOwnA", "EtefOwnB"], "ecurv"),
    }
    ctl = lambda r: all(cnt(r, s) == 1 for s in TEF) and cnt(r, "ecu") == 1
    defs["ctl_own_vs_dabbi"] = (ctl, ["EtefOwnA", "EtefOwnB"], "dabbi_full")
    defs["ctl_dabbi_vs_own"] = (ctl, ["EtefDabbiA", "EtefDabbiB"], "own_full")
    defs["ctl_A_vs_Bchr"] = (ctl, ["EtefOwnA"], "own_B_chr")
    defs["ctl_B_vs_Achr"] = (ctl, ["EtefOwnB"], "own_A_chr")
    defs["ctl_own_vs_ecurv"] = (ctl, ["EtefOwnA", "EtefOwnB"], "ecurv")
    with open(out_path, "w") as fh:
        fh.write("category\torthogroup\tquery_set\tgene\ttarget\tn_eligible_OGs\n")
        for cat, (f, sets, tgt) in defs.items():
            elig = [r for r in rows if f(r)]
            for r in rnd.sample(elig, min(n, len(elig))):
                s = next(s for s in sets if genes(r, s))
                fh.write(f"{cat}\t{r['Orthogroup']}\t{s}\t{genes(r, s)[0]}\t{tgt}\t{len(elig)}\n")


def full(og_path, out_path):
    """Every own and Dabbi gene of every A-specific / B-specific orthogroup, queried
    against the other subgenome's chromosomes of the same assembly."""
    rows = list(csv.DictReader(open(og_path), delimiter="\t"))

    def genes(r, s):
        return [g.strip() for g in (r.get(s) or "").split(",") if g.strip()]

    with open(out_path, "w") as fh:
        fh.write("category\torthogroup\tquery_set\tgene\ttarget\tn_eligible_OGs\n")
        for sg, other in (("A", "B"), ("B", "A")):
            sel = [r for r in rows if genes(r, f"EtefOwn{sg}") and genes(r, f"EtefDabbi{sg}")
                   and not genes(r, f"EtefOwn{other}") and not genes(r, f"EtefDabbi{other}")]
            for r in sel:
                for acc, tgt in (("Own", f"own_{other}_chr"), ("Dabbi", f"dabbi_{other}_chr")):
                    for g in genes(r, f"Etef{acc}{sg}"):
                        fh.write(f"full_{sg}_specific:{r['Orthogroup']}\t{r['Orthogroup']}\t"
                                 f"Etef{acc}{sg}\t{g}\t{tgt}\t{len(sel)}\n")


def score(adir, out_path):
    best = {}
    for paf in glob.glob(os.path.join(adir, "hits_*.paf")):
        for line in open(paf):
            if not line.strip() or line.startswith("##"):
                continue
            f = line.rstrip("\n").split("\t")
            q, qlen, qs, qe = f[0], int(f[1]), int(f[2]), int(f[3])
            tags = dict((t.split(":", 2)[0], t.split(":", 2)[2]) for t in f[12:] if t.count(":") >= 2)
            cov = (qe - qs) / qlen
            # positive-scoring aa (np tag) per aligned query aa
            ident = int(tags.get("np", 0)) / (qe - qs) if qe > qs else 0
            fs, st = int(tags.get("fs", 0)), int(tags.get("st", 0))
            rec = (cov, ident, fs, st, f[5])
            if q not in best or cov > best[q][0]:
                best[q] = rec
    queries = []
    for fa in glob.glob(os.path.join(adir, "q_*.fa")):
        queries += [l[1:].strip() for l in open(fa) if l.startswith(">")]
    with open(out_path, "w") as fh:
        fh.write("category\tquery_set\tgene\tcov\tident\tfs\tst\ttarget_seq\tclass\n")
        for q in queries:
            cat, s, g = q.split("|")
            cat = cat.split(":")[0] if not cat.startswith("full_") else cat
            cov, ident, fs, st, t = best.get(q, (0, 0, 0, 0, ""))
            if cov >= 0.9 and fs == 0 and st == 0:
                cl = "intact"
            elif cov >= 0.5 and (fs or st):
                cl = "disrupted"
            elif cov >= 0.5:
                cl = "partial"
            else:
                cl = "none"
            fh.write(f"{cat}\t{s}\t{g}\t{cov:.3f}\t{ident:.3f}\t{fs}\t{st}\t{t}\t{cl}\n")


if __name__ == "__main__":
    if sys.argv[1] == "full":
        full(sys.argv[2], sys.argv[3])
    elif sys.argv[1] == "sample":
        sample(sys.argv[2], sys.argv[3], *(int(x) for x in sys.argv[4:6]))
    else:
        score(sys.argv[2], sys.argv[3])
