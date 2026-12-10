#!/usr/bin/env python3
"""Per-sequence N runs and gap-delimited segment lengths of a FASTA.

Usage: n_segments.py <fasta> > out.tsv
Output columns: seqid, length, n_runs, n_bp, segment_lengths (comma-separated, in order).
A segment is a maximal run of non-N bases (case-insensitive); any run of >= 1 N splits.
"""
import re
import sys

NRUN = re.compile(r"[Nn]+")


def report(name: str, seq: str) -> None:
    runs = [m.span() for m in NRUN.finditer(seq)]
    segs, prev = [], 0
    for s, e in runs:
        if s > prev:
            segs.append(s - prev)
        prev = e
    if len(seq) > prev:
        segs.append(len(seq) - prev)
    nbp = sum(e - s for s, e in runs)
    print(f"{name}\t{len(seq)}\t{len(runs)}\t{nbp}\t{','.join(map(str, segs))}")


def main() -> None:
    name, buf = None, []
    with open(sys.argv[1]) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    report(name, "".join(buf))
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None:
        report(name, "".join(buf))


if __name__ == "__main__":
    main()
