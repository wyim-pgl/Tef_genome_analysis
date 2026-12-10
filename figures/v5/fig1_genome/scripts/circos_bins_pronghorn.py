#!/usr/bin/env python3
"""Per-1-Mb-bin tracks for the Fig. 1a circos (run on pronghorn; inputs are the final hap1 v2 / hap2 v2_2 files
linked in ~/scratch/data/Teff/hap_pav_final_20261004/inputs/).

Outputs (tsv):
  bins_1Mb.tsv  hap, chrom, start0, end0, acgt_bp, gc_frac (G+C / ACGT bases), n_bp, genes (gene starts in bin),
                ltr_bp (bp covered by RepeatMasker hits of the LTR_retriever library, merged), ltr_frac (/ ACGT bp)
  gaps.tsv      hap, chrom, start0, end0 of every N run on the 40 chromosomes
Usage: circos_bins_pronghorn.py INPUT_DIR OUT_DIR
"""
import re
import sys
from collections import defaultdict
from pathlib import Path

BIN = 1_000_000
CHR = re.compile(r"^Teff[12]H\d+[AB]$")
inp, out = Path(sys.argv[1]), Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)


def fasta(path):
    name, buf = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    yield name, "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name:
        yield name, "".join(buf)


def merged_len(iv, lo, hi):
    tot, cur_s, cur_e = 0, None, None
    for s, e in iv:
        s, e = max(s, lo), min(e, hi)
        if e <= s:
            continue
        if cur_e is None or s > cur_e:
            if cur_e is not None:
                tot += cur_e - cur_s
            cur_s, cur_e = s, e
        else:
            cur_e = max(cur_e, e)
    if cur_e is not None:
        tot += cur_e - cur_s
    return tot


with open(out / "bins_1Mb.tsv", "w") as fb, open(out / "gaps.tsv", "w") as fg:
    fb.write("hap\tchrom\tstart0\tend0\tacgt_bp\tgc_frac\tn_bp\tgenes\tltr_bp\tltr_frac\n")
    fg.write("hap\tchrom\tstart0\tend0\n")
    for hap, h in (("hap1", "h1"), ("hap2", "h2")):
        idmap = {}
        for line in open(inp / f"{h}.idmap.tsv"):
            f = line.split("\t")
            if f[0] != "short_id":
                idmap[f[0]] = f[1].replace("HAP1_", "").replace("HAP2_", "")
        genes = defaultdict(list)
        for line in open(inp / f"{hap}.bed"):
            f = line.split("\t")
            genes[f[0]].append(int(f[1]))
        ltr = defaultdict(list)
        with open(inp / f"{h}.fa.out") as fh:
            for line in fh:
                f = line.split()
                if len(f) < 11 or not f[0].isdigit():
                    continue
                ltr[idmap.get(f[4], f[4])].append((int(f[5]) - 1, int(f[6])))
        for k in ltr:
            ltr[k].sort()
        for name, seq in fasta(inp / f"{hap}.fa"):
            if not CHR.match(name):
                continue
            seq = seq.upper()
            for m in re.finditer(r"N+", seq):
                fg.write(f"{hap}\t{name}\t{m.start()}\t{m.end()}\n")
            gs = sorted(genes.get(name, []))
            gi = 0
            for s in range(0, len(seq), BIN):
                e = min(s + BIN, len(seq))
                sub = seq[s:e]
                gc = sub.count("G") + sub.count("C")
                acgt = gc + sub.count("A") + sub.count("T")
                nbp = sub.count("N")
                ng = 0
                while gi < len(gs) and gs[gi] < e:
                    ng += gs[gi] >= s
                    gi += 1
                lb = merged_len(ltr.get(name, []), s, e)
                fb.write(f"{hap}\t{name}\t{s}\t{e}\t{acgt}\t{gc / acgt if acgt else 0:.5f}\t{nbp}\t{ng}\t{lb}\t"
                         f"{lb / acgt if acgt else 0:.5f}\n")
            print(hap, name, len(seq), len(gs), len(ltr.get(name, [])), flush=True)
