#!/usr/bin/env python3
"""Independently re-derive collected genome BUSCO and Hi-C pilot QC numbers.

Reads only the collected copies under analysis/genome_publication and writes
one parent_verification.json per product. Never touches remote data.
"""
import argparse
import csv
import hashlib
import json
import re
from collections import Counter
from pathlib import Path

BUSCO_STATUSES = ("Complete", "Duplicated", "Fragmented", "Missing")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def busco_full_table_counts(path):
    """Count marker status from a BUSCO full table (one status per marker)."""
    status = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            marker, st = line.rstrip("\n").split("\t")[:2]
            if st not in BUSCO_STATUSES:
                raise ValueError(f"unknown BUSCO status {st!r} for {marker}")
            prev = status.setdefault(marker, st)
            if prev != st:
                raise ValueError(f"marker {marker} has conflicting statuses {prev}/{st}")
    return Counter(status.values()), len(status)


def parse_busco_summary_txt(path):
    text = Path(path).read_text()
    m = re.search(r"C:([\d.]+)%\[S:([\d.]+)%,D:([\d.]+)%\],F:([\d.]+)%,M:([\d.]+)%,n:(\d+)", text)
    if not m:
        raise ValueError(f"no BUSCO summary line in {path}")
    c, s, d, f, miss, n = m.groups()
    return dict(C=float(c), S=float(s), D=float(d), F=float(f), M=float(miss), n=int(n))


def validate_busco(root, expected_inputs):
    root = Path(root)
    manifest = json.loads((root / "manifest.json").read_text())
    out = {"status": "PASS", "scope": "genome mode, MetaEuk, poales_odb10 4,896 markers; DNA-only; "
           "not comparable to protein-mode BUSCO", "assemblies": {}, "problems": []}
    for name in ("own_hap1_full", "Dabbi_full"):
        d = root / name
        counts, n_markers = busco_full_table_counts(d / "run_poales_odb10" / "full_table.tsv")
        remote_val = json.loads((d / "validation.json").read_text())
        summary = parse_busco_summary_txt(d / f"short_summary.specific.poales_odb10.{name}.txt")
        local_ft_hash = sha256(d / "run_poales_odb10" / "full_table.tsv")
        complete = counts["Complete"] + counts["Duplicated"]
        rec = {
            "markers": n_markers,
            "recounted": dict(counts),
            "complete_total": complete,
            "recounted_percent": {
                "C": round(100 * complete / n_markers, 1),
                "S": round(100 * counts["Complete"] / n_markers, 1),
                "D": round(100 * counts["Duplicated"] / n_markers, 1),
                "F": round(100 * counts["Fragmented"] / n_markers, 1),
                "M": round(100 * counts["Missing"] / n_markers, 1),
            },
            "reported_summary": summary,
            "full_table_sha256_local": local_ft_hash,
            "full_table_sha256_remote_validation": remote_val["full_table_sha256"],
            "input_fasta_sha256_manifest": expected_inputs.get(name),
        }
        if n_markers != 4896:
            out["problems"].append(f"{name}: {n_markers} markers, expected 4896")
        if dict(counts) != {k: v for k, v in remote_val["counts"].items()}:
            out["problems"].append(f"{name}: recount {dict(counts)} != remote validation {remote_val['counts']}")
        if local_ft_hash != remote_val["full_table_sha256"]:
            out["problems"].append(f"{name}: full_table hash differs from remote validation")
        if summary["n"] != n_markers:
            out["problems"].append(f"{name}: summary n {summary['n']} != {n_markers}")
        for key in ("C", "S", "D", "F", "M"):
            if abs(summary[key] - rec["recounted_percent"][key]) > 0.051:
                out["problems"].append(f"{name}: summary {key} {summary[key]} != recount {rec['recounted_percent'][key]}")
        out["assemblies"][name] = rec
    out["manifest_keys"] = sorted(manifest.keys())
    if out["problems"]:
        out["status"] = "FAIL"
    return out


def validate_hic(root, expected_sequences=533):
    root = Path(root)
    qc = json.loads((root / "qc" / "qc.json").read_text())
    c = qc["counts"]
    sampling = json.loads((root / "sample" / "sampling.json").read_text())
    out = {"status": "PASS", "scope": "nominal 1% deterministic read-name-hash subsample of trimmed Hi-C "
           "pairs mapped to HAP1.fa; unbalanced 500 kb contact counts; not a phasing or "
           "scaffolding validation", "problems": [], "identities": {}}

    def check(label, lhs, rhs):
        out.setdefault("identities", {})[label] = {"lhs": lhs, "rhs": rhs, "equal": lhs == rhs}
        if lhs != rhs:
            out["problems"].append(f"{label}: {lhs} != {rhs}")

    check("input = accepted + rejected", c["input_pairs"], c["accepted_pairs"] + c["rejected_pairs"])
    check("rejected = low_mapq + unmapped + unknown_mapq + qc_fail + invalid_primary",
          c["rejected_pairs"], c["low_mapq_pairs"] + c["unmapped_pairs"] + c["unknown_mapq_pairs"]
          + c["qc_fail_pairs"] + c["invalid_primary_pair_pairs"])
    check("accepted = mapped_mapq30", c["accepted_pairs"], c["mapped_mapq30_pairs"])
    check("unique = accepted - duplicate", c["unique_pairs"], c["accepted_pairs"] - c["duplicate_pairs"])
    check("matrix = unique - unplaced", c["matrix_pairs"], c["unique_pairs"] - c["unplaced_pairs"])
    check("matrix = cis + trans", c["matrix_pairs"], c["cis_pairs"] + c["trans_pairs"])
    check("cis = short + long", c["cis_pairs"], c["short_cis_pairs"] + c["long_cis_pairs"])
    check("sampling selected_pairs = qc input_pairs", sampling["selected_pairs"], c["input_pairs"])

    # Per-chromosome table vs totals.
    with open(root / "qc" / "chromosome_diagnostics.tsv") as fh:
        diag = list(csv.DictReader(fh, delimiter="\t"))
    check("chromosome_diagnostics rows", len(diag), 20)
    check("sum cis per chromosome = cis_pairs", sum(int(r["cis_pairs"]) for r in diag), c["cis_pairs"])
    check("sum long cis per chromosome = long_cis_pairs", sum(int(r["long_cis_pairs"]) for r in diag), c["long_cis_pairs"])
    check("sum trans endpoints = 2 * trans_pairs", sum(int(r["trans_endpoints"]) for r in diag), 2 * c["trans_pairs"])
    check("chromosome ids = qc chromosomes", [r["seqid"] for r in diag], qc["chromosomes"])

    # Contact matrix recount: cis vs trans from the sparse 500 kb table.
    with open(root / "qc" / "reference_labels.tsv") as fh:
        labels = {r["seqid"]: r for r in csv.DictReader(fh, delimiter="\t")}
    with open(root / "qc" / "bins.tsv") as fh:
        bins = list(csv.DictReader(fh, delimiter="\t"))
    bin_chr = {b["bin"]: b["seqid"] for b in bins}
    cis = trans = 0
    with open(root / "qc" / "contacts_500kb.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            n = int(r["pairs"])
            if bin_chr[r["bin1"]] == bin_chr[r["bin2"]]:
                cis += n
            else:
                trans += n
    long_cis = 0
    with open(root / "qc" / "long_cis_500kb.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if bin_chr[r["bin1"]] != bin_chr[r["bin2"]]:
                raise ValueError("long_cis table contains a trans bin pair")
            long_cis += int(r["pairs"])
    check("long_cis matrix sum = long_cis_pairs", long_cis, c["long_cis_pairs"])
    check("contact matrix cis sum = cis_pairs", cis, c["cis_pairs"])
    check("contact matrix trans sum = trans_pairs", trans, c["trans_pairs"])

    # Bin totals vs chromosome lengths.
    bw = qc["bin_width"]
    for r in diag:
        length = int(labels[r["seqid"]]["length"])
        expected = -(-length // bw)
        if int(r["total_bins"]) != expected:
            out["problems"].append(f"{r['seqid']}: total_bins {r['total_bins']} != ceil(len/bw) {expected}")
    included = [s for s, r in labels.items() if r["matrix_included"] == "1"]
    check("matrix-included sequences", len(included), 20)
    check("reference sequences (20 chr + unplaced)", len(labels), expected_sequences)
    out["reference_sha256"] = qc["reference"]["sha256"]
    out["sampling"] = {k: sampling[k] for k in ("input_pairs", "selected_pairs", "realized_fraction", "seed")}
    out["rates"] = {
        "accepted_fraction_of_input": round(c["accepted_pairs"] / c["input_pairs"], 4),
        "duplicate_fraction_of_accepted": round(c["duplicate_pairs"] / c["accepted_pairs"], 5),
        "trans_fraction_of_matrix": round(c["trans_pairs"] / c["matrix_pairs"], 4),
        "long_cis_fraction_of_cis": round(c["long_cis_pairs"] / c["cis_pairs"], 4),
        "unplaced_fraction_of_unique": round(c["unplaced_pairs"] / c["unique_pairs"], 6),
    }
    out["occupancy"] = {r["label"]: f"{r['occupied_bins']}/{r['total_bins']}" for r in diag}
    if out["problems"]:
        out["status"] = "FAIL"
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--busco-root", default="analysis/genome_publication/genome_busco/collected")
    ap.add_argument("--hic-root", default="analysis/genome_publication/hic_qc/collected")
    ap.add_argument("--busco-out", default="analysis/genome_publication/genome_busco/parent_verification.json")
    ap.add_argument("--hic-out", default="analysis/genome_publication/hic_qc/parent_verification.json")
    a = ap.parse_args()
    manifest = json.loads((Path(a.busco_root) / "manifest.json").read_text())
    inputs = {e["name"]: e["fasta_sha256"] for e in manifest["inputs"]}
    busco = validate_busco(a.busco_root, inputs)
    hic = validate_hic(a.hic_root)
    busco["hic_reference_matches_own_busco_input"] = (
        hic["reference_sha256"] == inputs.get("own_hap1_full"))
    Path(a.busco_out).write_text(json.dumps(busco, indent=2) + "\n")
    Path(a.hic_out).write_text(json.dumps(hic, indent=2) + "\n")
    print("BUSCO", busco["status"], busco["problems"])
    for n, r in busco["assemblies"].items():
        print(f"  {n}: recount {r['recounted_percent']} reported {r['reported_summary']}")
    print("Hi-C", hic["status"], hic["problems"])
    print("  rates", hic["rates"])
    print("  hic reference == own BUSCO input FASTA:", busco["hic_reference_matches_own_busco_input"])


if __name__ == "__main__":
    main()
