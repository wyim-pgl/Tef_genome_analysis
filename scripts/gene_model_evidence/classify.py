#!/usr/bin/env python3
"""Apply the frozen classification rules (protocol.md) to the raw per-gene evidence.

Usage: classify.py --raw <dir with models.tsv junction_gene.tsv structure_gene.tsv mappability_gene.tsv>
                   --root <repo root> --out <analysis/gene_model_evidence>
Writes gene_evidence_all.tsv.gz (all hap1 genes) and ledger.tsv (claim sets + controls).
"""
import argparse
import csv
import gzip
from pathlib import Path

SU_GOOD, SU_FAIL = 0.9, 0.5
FAMILY_TERM = {"PP2C_T2up": "IPR001932", "WRKY_T3up": "IPR003657", "HSF_T3up": "IPR000232"}


def read_tsv(path):
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def classify(e):
    """e: merged evidence dict for one gene. Returns (class, reasons)."""
    su = None if e["self_unique"] in ("NA", "", None) else float(e["self_unique"])
    coding_fail = e["frame_ok"] == "0" or e["internal_stop"] == "1"
    complete = e["start_ok"] == "1" and e["stop_ok"] == "1" and not coding_fail
    jconf = e["junction_conflict"] == "1"
    hconf, xconf = e["homolog"] == "conflict", e["helixer"] == "conflict"
    reasons = []
    if coding_fail:
        reasons.append("coding_fail")
    if su is not None and su < SU_FAIL:
        reasons.append("mappability<0.5")
    if jconf and (hconf or xconf):
        reasons.append("junction_conflict+" + ("homolog" if hconf else "") + ("helixer" if xconf else ""))
    if reasons:
        return "contradicted", reasons
    cov = []
    if e["retention_flag"] == "1":
        cov.append("retention_class")
    if e["internal_splice"] == "1":
        cov.append("internal_splice")
    if e["other_gene_exon_overlap"]:
        cov.append("other_gene_overlap")
    multi = int(e["n_introns"]) > 0
    rna_ok = (int(e["pass_P37_T3"]) == int(e["n_introns"])) if multi else e["internal_splice"] == "0"
    struct_ok = e["homolog"] == "support" or e["helixer"] == "agree"
    unres = []
    if cov:
        unres.append("coverage_inspection:" + "+".join(cov))
    if not complete:
        unres.append("incomplete_cds")
    if su is None:
        unres.append("mappability_NA")
    elif su < SU_GOOD:
        unres.append("mappability_0.5-0.9")
    if not rna_ok:
        unres.append("junction_incomplete_P37_T3" if multi else "single_exon_internal_splice")
    if not struct_ok:
        unres.append(f"no_structural_agreement(homolog={e['homolog']},helixer={e['helixer']})")
    if unres:
        return "unresolved", unres
    return "supported", []


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", required=True)
    ap.add_argument("--root", default=".")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    raw, R, out = Path(a.raw), Path(a.root), Path(a.out)
    models = {r["gene"]: r for r in read_tsv(raw / "models.tsv.gz")}
    for name in ("junction_gene.tsv", "structure_gene.tsv", "mappability_gene.tsv"):
        rows = read_tsv(raw / name)
        if len(rows) != len(models):
            raise SystemExit(f"{name}: {len(rows)} rows vs {len(models)} models")
        for r in rows:
            m = models[r["gene"]]
            for k, v in r.items():
                m.setdefault(k, v)
    for m in models.values():  # Helixer labels used by the rules
        m["helixer"] = {"support": "agree"}.get(m["helixer"], m["helixer"])
    ret = {r["gene"] for r in read_tsv(R / "analysis/genome_publication/transcript_structure_followup/affected_transcripts.tsv")
           if r["assembly"] == "PI494237_hap1" and r["classification"] == "CDS_intron_fully_retained"}
    annot = {}
    for line in open(R / "analysis/gene_model_evidence/inputs/hap1_annot.tsv"):
        f = line.split("\t")
        annot.setdefault(f[0], set()).add(f[1])
    for g, m in models.items():
        m["retention_flag"] = str(int(g in ret))
        m["class"], why = classify(m)
        m["reasons"] = ";".join(why)
    cols = ["gene", "class", "reasons", "rep_tx", "seqid", "strand", "gene_start", "gene_end", "n_tx", "n_exons", "n_introns",
            "cds_len", "frame_ok", "start_ok", "stop_ok", "internal_stop",
            "pass_P37_T1", "pass_P37_T3", "pass_P37_T5", "pass_D_T1", "pass_D_T3", "pass_D_T5", "pass_P55_T1", "pass_P55_T3", "pass_P55_T5",
            "junction_conflict", "conflict_introns", "internal_splice", "retention_flag", "other_gene_exon_overlap",
            "homolog", "homolog_n", "homolog_best", "helixer", "helixer_n", "helixer_best",
            "sim_pairs", "self_unique", "partner", "partner_leak"]
    with gzip.open(out / "gene_evidence_all.tsv.gz", "wt") as fh:
        fh.write("\t".join(cols) + "\n")
        for g in sorted(models):
            fh.write("\t".join(str(models[g].get(c, "")) for c in cols) + "\n")
    rows = read_tsv(out / "ledger_sets.tsv")
    ctrl_path = out / "controls.tsv"
    if ctrl_path.exists():
        rows += read_tsv(ctrl_path)
    lcols = ["set", "role", "gene", "copy", "unit", "partner_in_unit", "selection_note", "class", "reasons", "family_domain"] + cols[3:]
    with open(out / "ledger.tsv", "w") as fh:
        fh.write("\t".join(lcols) + "\n")
        for r in rows:
            m = models[r["gene"]]
            term = FAMILY_TERM.get(r["set"])  # controls (CTRL_*) are not family-checked
            dom = "" if not term else ("present" if term in annot.get(r["gene"], ()) else "absent")
            cls, why = m["class"], m["reasons"]
            if dom == "absent" and cls == "supported":
                cls, why = "unresolved", "family_domain_absent"
            elif dom == "absent":
                why = (why + ";family_domain_absent").lstrip(";")
            base = {"set": r["set"], "role": r.get("role", "claim"), "gene": r["gene"], "copy": r.get("copy", ""),
                    "unit": r.get("unit", ""), "partner_in_unit": r.get("partner", ""), "selection_note": r.get("selection_note", ""),
                    "class": cls, "reasons": why, "family_domain": dom}
            fh.write("\t".join(str(base.get(c, m.get(c, ""))) for c in lcols) + "\n")
    from collections import Counter
    print("genome-wide:", dict(Counter(m["class"] for m in models.values())))


if __name__ == "__main__":
    main()
