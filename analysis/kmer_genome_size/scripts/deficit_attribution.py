#!/usr/bin/env python3
"""Attribute the high-copy k-mer deficit (reads > hap1) to repeat classes.

Step 'select': from meryl print outputs of read k-mers (count >= threshold) and
their hap1 counts, write k-mers whose read-implied haploid copy number exceeds
hap1 copies, as FASTA (one record per k-mer) plus a TSV with the deficit.

Step 'attribute': given meryl-lookup -bed output on the chromosome FASTA (one
record per k-mer hit; the k-mer is re-read from the FASTA at that position), TRF
.ngs tables and a RepeatMasker .out file, assign each deficit k-mer to the class
covering its first hit and sum deficits. Priority: TRF array (by period class),
then RepeatMasker class, then 'chromosome_other'; k-mers with no chromosome hit
are 'absent_from_chromosomes' (unplaced contigs or not assembled).
"""
import argparse
import collections
import glob
import json
import os
import sys

COMP = str.maketrans("ACGT", "TGCA")


def canon(k: str) -> str:
    r = k.translate(COMP)[::-1]
    return min(k, r)


def load_counts(path: str) -> dict:
    out = {}
    with open(path) as fh:
        for line in fh:
            k, c = line.split()
            out[k] = int(c)
    return out


def select(a) -> None:
    hap1 = load_counts(a.hap1)
    n = 0
    with open(a.reads) as fh, open(a.out_prefix + ".fa", "w") as fa, \
            open(a.out_prefix + ".tsv", "w") as tsv:
        for line in fh:
            k, m = line.split()
            hap = int(m) / (2 * a.lam)
            if hap < a.min_hap:
                continue
            d = hap - hap1.get(k, 0)
            if d <= 0:
                continue
            n += 1
            fa.write(f">{n}\n{k}\n")
            tsv.write(f"{canon(k)}\t{hap:.2f}\t{hap1.get(k, 0)}\t{d:.2f}\n")
    print(f"selected {n} k-mers", file=sys.stderr)


def read_fasta(path: str) -> dict:
    seqs, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip().upper())
    if name:
        seqs[name] = "".join(buf)
    return seqs


def intervals_trf(trf_dir: str) -> dict:
    iv = collections.defaultdict(list)
    for f in glob.glob(os.path.join(trf_dir, "*.ngs")):
        chrom = None
        with open(f) as fh:
            for line in fh:
                if line.startswith("@"):
                    chrom = line[1:].strip()
                    continue
                p = line.split()
                period = int(p[2])
                cls = "TRF_period_150-200" if 150 <= period <= 200 else (
                    "TRF_period_<150" if period < 150 else "TRF_period_>200")
                iv[chrom].append((int(p[0]) - 1, int(p[1]), cls))
    return iv


def intervals_rm(rm_out: str) -> dict:
    iv = collections.defaultdict(list)
    with open(rm_out) as fh:
        for i, line in enumerate(fh):
            p = line.split()
            if i < 3 or len(p) < 11:
                continue
            iv[p[4]].append((int(p[5]) - 1, int(p[6]), "RM_" + p[10]))
    return iv


def build_index(iv: dict, bin_size: int = 100000) -> dict:
    idx = {}
    for chrom, lst in iv.items():
        b = collections.defaultdict(list)
        for s, e, c in lst:
            for x in range(s // bin_size, e // bin_size + 1):
                b[x].append((s, e, c))
        idx[chrom] = b
    return idx


def find(idx: dict, chrom: str, pos: int, bin_size: int = 100000):
    for s, e, c in idx.get(chrom, {}).get(pos // bin_size, ()):
        if s <= pos < e:
            return c
    return None


def attribute(a) -> None:
    deficit = {}
    with open(a.tsv) as fh:
        for line in fh:
            k, hap, h1, d = line.split()
            deficit[k] = (float(hap), int(h1), float(d))
    seqs = read_fasta(a.fasta)
    trf = build_index(intervals_trf(a.trf_dir))
    rm = build_index(intervals_rm(a.rm_out))
    first_hit = {}
    with open(a.bed) as fh:
        for line in fh:
            chrom, s, e = line.split()[:3]
            s = int(s)
            k = canon(seqs[chrom][s:s + a.k])
            if k in deficit and k not in first_hit:
                first_hit[k] = (chrom, s)
    tot = collections.Counter()
    nk = collections.Counter()
    for k, (hap, h1, d) in deficit.items():
        if k not in first_hit:
            cls = "absent_from_chromosomes"
        else:
            chrom, s = first_hit[k]
            cls = find(trf, chrom, s) or find(rm, chrom, s) or "chromosome_other"
        tot[cls] += d
        nk[cls] += 1
    res = {c: dict(deficit_bp=round(tot[c]), n_kmers=nk[c]) for c in sorted(tot, key=tot.get, reverse=True)}
    res["_total"] = dict(deficit_bp=round(sum(tot.values())), n_kmers=sum(nk.values()))
    with open(a.out, "w") as fh:
        json.dump(res, fh, indent=1)
    json.dump(res, sys.stdout, indent=1)


def main() -> None:
    ap = argparse.ArgumentParser()
    sp = ap.add_subparsers(dest="cmd", required=True)
    s = sp.add_parser("select")
    s.add_argument("--reads", required=True)
    s.add_argument("--hap1", required=True)
    s.add_argument("--lam", type=float, required=True)
    s.add_argument("--min-hap", type=float, default=5.0)
    s.add_argument("--out-prefix", required=True)
    t = sp.add_parser("attribute")
    for x in ("--tsv", "--fasta", "--bed", "--trf-dir", "--rm-out", "--out"):
        t.add_argument(x, required=True)
    t.add_argument("--k", type=int, default=21)
    a = ap.parse_args()
    select(a) if a.cmd == "select" else attribute(a)


if __name__ == "__main__":
    main()
