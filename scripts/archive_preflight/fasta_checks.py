#!/usr/bin/env python3
"""NCBI WGS-style FASTA format screen for a genome FASTA.

Per sequence: length, GC (of ACGT), N count, lowercase count, non-ACGTN IUPAC
count, leading/trailing N run, longest internal N run, N-run count (>=10 N),
and fraction N. Also checks the seqid against NCBI rules (<=50 chars,
[A-Za-z0-9_.:*#-] only, unique) and flags records < 200 bp.

Usage: fasta_checks.py <fasta> <out.tsv>   (prints a one-line summary)
"""
import re
import sys

ID_OK = re.compile(r"^[A-Za-z0-9_.:*#-]{1,50}$")


def records(path):
    name, chunks = None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n\r")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name, chunks = line[1:], []
            else:
                chunks.append(line)
    if name is not None:
        yield name, "".join(chunks)


def main(fa, out):
    seen = set()
    issues = {"bad_id": 0, "dup_id": 0, "lt200": 0, "end_N": 0, "lower": 0,
              "iupac": 0, "defline_extra": 0}
    n_rec = 0
    with open(out, "w") as o:
        o.write("seqid\tlength\tgc\tn_bp\tlower_bp\tiupac_bp\tlead_N\ttrail_N\t"
                "n_runs_ge10\tmax_N_run\tid_ok\n")
        for header, seq in records(fa):
            n_rec += 1
            sid = header.split()[0]
            if len(header.split()) > 1:
                issues["defline_extra"] += 1
            id_ok = bool(ID_OK.match(sid))
            if not id_ok:
                issues["bad_id"] += 1
            if sid in seen:
                issues["dup_id"] += 1
            seen.add(sid)
            up = seq.upper()
            L = len(up)
            lower = sum(1 for c in seq if c.islower())
            gc = up.count("G") + up.count("C")
            acgt = gc + up.count("A") + up.count("T")
            nbp = up.count("N")
            iupac = L - acgt - nbp
            lead = len(up) - len(up.lstrip("N"))
            trail = len(up) - len(up.rstrip("N"))
            runs = [len(m) for m in re.findall(r"N{10,}", up)]
            if L < 200:
                issues["lt200"] += 1
            if lead or trail:
                issues["end_N"] += 1
            if lower:
                issues["lower"] += 1
            if iupac:
                issues["iupac"] += 1
            o.write(f"{sid}\t{L}\t{gc / acgt if acgt else 0:.4f}\t{nbp}\t{lower}\t"
                    f"{iupac}\t{lead}\t{trail}\t{len(runs)}\t{max(runs, default=0)}\t"
                    f"{int(id_ok)}\n")
    print(fa, "records", n_rec, " ".join(f"{k}={v}" for k, v in issues.items()))


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
