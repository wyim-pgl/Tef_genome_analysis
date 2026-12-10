#!/usr/bin/env python3
"""Junction evidence per gene from existing STAR SJ.out.tab files (72 tef samples).

Usage: gme_junctions.py <models.tsv> <sj_dir> <outdir>
Only expected-strand records (col4 1 '+', 2 '-') and unique reads (col7) are used.
Writes junction_gene.tsv and junction_intron.tsv.gz.
"""
import gzip
import sys
from array import array
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from gme_lib import BinIndex, cell_of, passes  # noqa: E402

GENO = ("D", "P37", "P55")
THR = (1, 3, 5)


def parse_iv(s):
    return [tuple(map(int, x.split("-"))) for x in s.replace(";", ",").split(",") if x]


def main():
    models, sjdir, out = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
    files = sorted(sjdir.glob("*.SJ.out.tab"))
    samples = [f.name.replace(".SJ.out.tab", "") for f in files]
    for s in samples:
        cell_of(s)
    if len(samples) != 72:
        sys.exit(f"expected 72 SJ files, found {len(samples)}")
    n = len(samples)
    junc = {}
    rows = 0
    for k, f in enumerate(files):
        with open(f) as fh:
            for line in fh:
                c = line.split("\t")
                rows += 1
                if c[3] not in ("1", "2"):
                    continue
                u = int(c[6])
                if u == 0:
                    continue
                key = (c[0], int(c[1]), int(c[2]), "+" if c[3] == "1" else "-")
                a = junc.get(key)
                if a is None:
                    a = junc[key] = array("i", [0] * n)
                a[k] = u
    print(f"SJ rows {rows}; expected-strand junctions with unique reads {len(junc)}; seqid sample {next(iter(junc))[0]}")
    p37 = BinIndex()
    for key, a in junc.items():
        if passes(a, samples, "P37", 3):
            p37.add(key[0], key[1], key[2], key)
    zero = array("i", [0] * n)
    p37_idx = [i for i, s in enumerate(samples) if cell_of(s)[0] == "P37"]
    with open(models) as fh, open(out / "junction_gene.tsv", "w") as go, gzip.open(out / "junction_intron.tsv.gz", "wt") as io:
        hdr = fh.readline().rstrip("\n").split("\t")
        cols = ["gene", "n_introns"] + [f"pass_{g}_T{t}" for g in GENO for t in THR] + ["junction_conflict", "internal_splice", "conflict_introns"]
        go.write("\t".join(cols) + "\n")
        io.write("gene\tintron\tp37_unique_sum\t" + "\t".join(f"pass_{g}_T{t}" for g in GENO for t in THR) + "\n")
        for line in fh:
            r = dict(zip(hdr, line.rstrip("\n").split("\t")))
            seqid, strand = r["seqid"], r["strand"]
            ex = parse_iv(r["exons"])
            ints = [(ex[i][1] + 1, ex[i + 1][0] - 1) for i in range(len(ex) - 1)]
            gene_ints = set(parse_iv(r["all_exon_introns"]))
            npass = {(g, t): 0 for g in GENO for t in THR}
            conflict = []
            for iv in ints:
                a = junc.get((seqid, iv[0], iv[1], strand), zero)
                flags = []
                for g in GENO:
                    for t in THR:
                        ok = passes(a, samples, g, t)
                        npass[(g, t)] += ok
                        flags.append(str(int(ok)))
                p37sum = sum(a[i] for i in p37_idx)
                io.write(f"{r['gene']}\t{iv[0]}-{iv[1]}\t{p37sum}\t" + "\t".join(flags) + "\n")
                if p37sum == 0:
                    alt = [x for x in p37.query(seqid, iv[0], iv[1]) if x[2][3] == strand and (x[0], x[1]) not in gene_ints]
                    if alt:
                        conflict.append(f"{iv[0]}-{iv[1]}")
            internal = False
            for s, e in ex:
                for x in p37.query(seqid, s, e):
                    if x[2][3] == strand and x[0] >= s and x[1] <= e and (x[0], x[1]) not in gene_ints:
                        internal = True
                        break
                if internal:
                    break
            go.write("\t".join([r["gene"], str(len(ints))] + [str(npass[(g, t)]) for g in GENO for t in THR]
                               + [str(int(bool(conflict))), str(int(internal)), ",".join(conflict)]) + "\n")


if __name__ == "__main__":
    main()
