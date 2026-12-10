#!/usr/bin/env python3
"""Small FASTA helpers for the assembly-structure metrics (no third-party deps).

subset : keep the 20 chromosomes of one assembly and give them short IDs
         (EDTA/LTR_retriever require IDs <= 13 chars).
gaps   : per-sequence N-run table (every run of >=1 N, case-insensitive).
"""
import argparse
import re
import sys


def read_fasta(path):
    name, chunks = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks)


# assembly -> (regex on original first header token, prefix for short ID)
PATTERNS = {
    "h1": (re.compile(r"^HAP1_Teff1H(\d+[AB])$"), "h1_"),
    "h2": (re.compile(r"^HAP2_Teff2H(\d+[AB])$"), "h2_"),
    "db": (re.compile(r"^(\d+[AB])$"), "db_"),
}


def cmd_subset(args):
    rx, prefix = PATTERNS[args.assembly]
    kept = []
    with open(args.out, "w") as out, open(args.map, "w") as mp:
        mp.write("short_id\toriginal_id\tlength_bp\n")
        for name, seq in read_fasta(args.fasta):
            m = rx.match(name)
            if not m:
                continue
            sid = prefix + m.group(1)
            if len(sid) > 13:
                sys.exit(f"ID too long for EDTA: {sid}")
            out.write(f">{sid}\n")
            for i in range(0, len(seq), 60):
                out.write(seq[i:i + 60] + "\n")
            mp.write(f"{sid}\t{name}\t{len(seq)}\n")
            kept.append(sid)
    if len(kept) != 20:
        sys.exit(f"expected 20 chromosomes for {args.assembly}, got {len(kept)}: {kept}")
    print(f"{args.assembly}: wrote {len(kept)} chromosomes", file=sys.stderr)


def cmd_gaps(args):
    nrx = re.compile(r"[Nn]+")
    with open(args.out, "w") as out:
        out.write("seq\tlength_bp\tn_bp\tn_runs\tn_runs_ge10\tgap_starts_1based\tgap_lengths\n")
        for name, seq in read_fasta(args.fasta):
            runs = [(m.start() + 1, m.end() - m.start()) for m in nrx.finditer(seq)]
            out.write("\t".join([
                name, str(len(seq)), str(sum(l for _, l in runs)), str(len(runs)),
                str(sum(1 for _, l in runs if l >= 10)),
                ",".join(str(s) for s, _ in runs) or ".",
                ",".join(str(l) for _, l in runs) or ".",
            ]) + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("subset")
    s.add_argument("--assembly", choices=PATTERNS, required=True)
    s.add_argument("--fasta", required=True)
    s.add_argument("--out", required=True)
    s.add_argument("--map", required=True)
    s.set_defaults(func=cmd_subset)
    g = sub.add_parser("gaps")
    g.add_argument("--fasta", required=True)
    g.add_argument("--out", required=True)
    g.set_defaults(func=cmd_gaps)
    args = ap.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
