#!/usr/bin/env python3
"""Non-overlapping TE bp by class from RepeatMasker .out files (combined-library re-mask).

    python3 summarize_mask.py OUT_DIR h1:/path/h1.fa.out:566279372 db:... > mask_summary.tsv

Each argument is id:RepeatMasker .out:N-excluded length (bp). Per class, overlapping hits are merged
before counting, so a base is counted once per class; 'TE total' is the union of all TE classes.
Simple_repeat, Low_complexity, Satellite and RNA hits are not TEs and are reported separately.
Denominator: assembly length excluding N (te_compare README reporting rule).
"""
import sys
from collections import defaultdict

NON_TE = {"Simple_repeat": "simple/low complexity", "Low_complexity": "simple/low complexity",
          "Satellite": "other non-TE", "tRNA": "other non-TE", "rRNA": "other non-TE", "snRNA": "other non-TE"}


def te_class(rc):
    """EDTA/RepeatMasker class/family -> reporting class."""
    cls, _, fam = rc.partition("/")
    if rc in NON_TE or cls in NON_TE:
        return NON_TE.get(rc, NON_TE.get(cls))
    if cls == "LTR":
        return {"Copia": "LTR/Copia", "Gypsy": "LTR/Gypsy"}.get(fam, "LTR/other or unknown")
    if fam == "Helitron" or cls == "RC":
        return "Helitron"
    if cls in ("DNA", "MITE"):
        return "DNA (TIR)"
    if cls in ("LINE", "SINE"):
        return "LINE/SINE"
    return "unclassified"


def merged_bp(iv):
    n, end = 0, -1
    for s, e in sorted(iv):
        if e <= end:
            continue
        n += e - max(s, end + 1) + 1
        end = e
    return n


def summarize(path):
    by = defaultdict(lambda: defaultdict(list))
    with open(path) as fh:
        for ln in fh:
            f = ln.split()
            if len(f) < 11 or not f[0].isdigit():
                continue
            seq, s, e, c = f[4], int(f[5]), int(f[6]), te_class(f[10])
            by[c][seq].append((s, e))
            if not c.startswith(("simple", "other")):
                by["TE total"][seq].append((s, e))
    return {c: sum(merged_bp(v) for v in d.values()) for c, d in by.items()}


def main(args):
    order = ["TE total", "LTR/Copia", "LTR/Gypsy", "LTR/other or unknown", "DNA (TIR)", "Helitron", "LINE/SINE",
             "unclassified", "simple/low complexity", "other non-TE"]
    print("id\tclass\tbp\tdenominator_bp\tpct")
    for a in args:
        g, path, denom = a.split(":")
        bp = summarize(path)
        assert set(bp) <= set(order), set(bp) - set(order)
        for c in order:
            print(f"{g}\t{c}\t{bp.get(c, 0)}\t{denom}\t{100 * bp.get(c, 0) / int(denom):.2f}")


if __name__ == "__main__":
    main(sys.argv[1:])
