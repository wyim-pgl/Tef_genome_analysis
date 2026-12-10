#!/usr/bin/env python3
"""Verify that two transcript audit tables agree on every shared field.

Used to bridge a catalogue built from one audit version (e.g. v1 without the
mRNA assay) to a release staged with a later audit (e.g. v2). PASS means every
transcript is present in both tables and every field common to both tables is
identical; fields present in only one table are listed, not compared.
"""
import argparse
import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "genome_comparison"))
from assembly_stats import fingerprint  # noqa: E402


def read_rows(path):
    with open(path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        rows = {}
        for r in reader:
            if r["transcript"] in rows:
                raise ValueError(f"duplicate transcript {r['transcript']} in {path}")
            rows[r["transcript"]] = r
        return rows, list(reader.fieldnames)


def compare(a, b):
    rows_a, fields_a = read_rows(a)
    rows_b, fields_b = read_rows(b)
    shared = [f for f in fields_a if f in fields_b]
    only_a = sorted(set(rows_a) - set(rows_b))
    only_b = sorted(set(rows_b) - set(rows_a))
    differing_fields = {}
    differing_rows = 0
    for tx in rows_a.keys() & rows_b.keys():
        ra, rb = rows_a[tx], rows_b[tx]
        bad = [f for f in shared if ra[f] != rb[f]]
        if bad:
            differing_rows += 1
            for f in bad:
                differing_fields[f] = differing_fields.get(f, 0) + 1
    status = "PASS" if not (only_a or only_b or differing_rows) else "FAIL"
    return dict(status=status, a=fingerprint(a), b=fingerprint(b), rows=len(rows_a.keys() & rows_b.keys()),
                shared_fields=shared, fields_only_in_a=[f for f in fields_a if f not in fields_b],
                fields_only_in_b=[f for f in fields_b if f not in fields_a],
                transcripts_only_in_a=len(only_a), transcripts_only_in_b=len(only_b),
                differing_rows=differing_rows, differing_fields=differing_fields,
                meaning="PASS: every shared field identical for every transcript; fields unique to one "
                        "table are not compared. This is table equivalence, not biological validation.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--a", type=Path, required=True, help="audit TSV the catalogue was built from")
    p.add_argument("--b", type=Path, required=True, help="audit TSV used for staging")
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    rep = compare(args.a, args.b)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(rep, indent=2) + "\n")
    print(json.dumps({k: rep[k] for k in ("status", "rows", "transcripts_only_in_a", "transcripts_only_in_b",
                                           "differing_rows", "fields_only_in_b")}, indent=2))
    if rep["status"] != "PASS":
        sys.exit(1)


if __name__ == "__main__":
    main()
