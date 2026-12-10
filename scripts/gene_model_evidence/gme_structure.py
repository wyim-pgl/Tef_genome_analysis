#!/usr/bin/env python3
"""Homolog (miniprot) and Helixer agreement with each model's CDS intron chain.

Usage: gme_structure.py <models.tsv> <helixer.gff3> <outdir> <miniprot.gff> [<miniprot.gff> ...]
Writes structure_gene.tsv.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from gme_lib import BinIndex, bp, chain_match, opener, overlap_bp  # noqa: E402

MIN_MODEL_OVL, MIN_QCOV, MIN_ID, HOM_TOL = 0.5, 0.7, 0.40, 3


def attrs(s):
    return dict(x.split("=", 1) for x in s.strip().split(";") if "=" in x)


def read_miniprot(path, src):
    alns, paf = {}, None
    with opener(path) as fh:
        for line in fh:
            if line.startswith("##PAF"):
                p = line.rstrip("\n").split("\t")
                paf = (p[1], int(p[2]), int(p[3]), int(p[4]))
                continue
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            a = attrs(f[8])
            if f[2] == "mRNA":
                qname, qlen, qs, qe = paf
                alns[a["ID"]] = {"seqid": f[0], "strand": f[6], "cds": [], "src": src, "q": qname,
                                 "qcov": (qe - qs) / qlen, "ident": float(a.get("Identity", 0))}
            elif f[2] == "CDS":
                alns[a["Parent"]]["cds"].append((int(f[3]), int(f[4])))
    for a in alns.values():
        a["cds"] = close_small_gaps(a["cds"])
    return list(alns.values())


def close_small_gaps(cds, min_intron=20):
    """miniprot can split a CDS at frameshifts/small indels; gaps < min_intron bp are not introns."""
    out = []
    for s, e in sorted(cds):
        if out and s - out[-1][1] - 1 < min_intron:
            out[-1] = (out[-1][0], max(out[-1][1], e))
        else:
            out.append((s, e))
    return out


def read_helixer(path):
    tx = {}
    with opener(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "CDS":
                continue
            p = attrs(f[8])["Parent"]
            t = tx.setdefault(p, {"seqid": f[0], "strand": f[6], "cds": [], "q": p})
            t["cds"].append((int(f[3]), int(f[4])))
    return list(tx.values())


def index(items):
    idx = BinIndex()
    for it in items:
        s, e = min(x[0] for x in it["cds"]), max(x[1] for x in it["cds"])
        idx.add(it["seqid"], s, e, it)
    return idx


def evaluate(model_cds, seqid, strand, idx, tol, qualifies):
    s, e = min(x[0] for x in model_cds), max(x[1] for x in model_cds)
    mbp = bp(model_cds)
    cands = []
    for _, _, it in idx.query(seqid, s, e):
        if it["strand"] != strand or not it["cds"]:
            continue
        if overlap_bp(model_cds, it["cds"]) / mbp < MIN_MODEL_OVL or not qualifies(it):
            continue
        cands.append(it)
    if not cands:
        return "none", 0, ""
    ok = [it for it in cands if chain_match(model_cds, it["cds"], tol)]
    return ("support" if ok else "conflict"), len(cands), (ok[0] if ok else cands[0])["q"]


def main():
    models, hel, out, mps = sys.argv[1], sys.argv[2], Path(sys.argv[3]), sys.argv[4:]
    aln = []
    for p in mps:
        aln += read_miniprot(p, Path(p).stem)
    hx = read_helixer(hel)
    print(f"miniprot alignments {len(aln)}; seqid sample {aln[0]['seqid']}; Helixer transcripts {len(hx)}; seqid sample {hx[0]['seqid']}")
    ai, hi = index(aln), index(hx)
    qual_h = lambda it: it["qcov"] >= MIN_QCOV and it["ident"] >= MIN_ID  # noqa: E731
    with open(models) as fh, open(out / "structure_gene.tsv", "w") as o:
        hdr = fh.readline().rstrip("\n").split("\t")
        o.write("gene\thomolog\thomolog_n\thomolog_best\thelixer\thelixer_n\thelixer_best\n")
        for line in fh:
            r = dict(zip(hdr, line.rstrip("\n").split("\t")))
            if not r["cds"]:
                o.write(f"{r['gene']}\tno_cds\t0\t\tno_cds\t0\t\n")
                continue
            cds = [tuple(map(int, x.split("-"))) for x in r["cds"].split(",")]
            h = evaluate(cds, r["seqid"], r["strand"], ai, HOM_TOL, qual_h)
            x = evaluate(cds, r["seqid"], r["strand"], hi, 0, lambda it: True)
            o.write("\t".join(map(str, [r["gene"], *h, *x])) + "\n")


if __name__ == "__main__":
    main()
