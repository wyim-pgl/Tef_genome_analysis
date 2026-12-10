#!/usr/bin/env python3
"""Compare chromosome-end telomere signal in v1 vs v2 (tidk search -s TTTAGGG -w 10000).

Uses the genome_structure definitions: an end is telomere-positive when the 10-kb windows
overlapping its terminal 50 kb hold >= 100 TTTAGGG+CCCTAAA copies; `nearest_kb` is the distance
from the end to the nearest >= 100-copy window within 500 kb; orient_ok = 5' dominated by
CCCTAAA (reverse) and 3' by TTTAGGG (forward).
Usage: telomere_compare.py <out.tsv> <hap>:<v1_windows>:<v1_fai>:<v2_windows>:<v2_fai>:<changed_ends> ...
changed_ends = comma list like 2A5,2A3 (chromosome label + 5/3)."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "genome_structure"))
from summarize_structure import end_detail, telomere_ends  # noqa: E402


def lengths(fai):
    return {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(fai)}


def main():
    out = open(sys.argv[1], "w")
    out.write("hap\tchrom\tend\tchanged\tv1_terminal50kb_copies\tv1_positive\tv1_nearest_kb\tv1_orient_ok\t"
              "v2_terminal50kb_copies\tv2_positive\tv2_nearest_kb\tv2_orient_ok\n")
    for spec in sys.argv[2:]:
        hap, w1, f1, w2, f2, changed = spec.split(":")
        changed = set(changed.split(",")) if changed else set()
        res = {}
        for v, w, f in (("v1", w1, f1), ("v2", w2, f2)):
            L = {k: n for k, n in lengths(f).items() if k.startswith("Teff")}
            tel = telomere_ends(w, L, 50_000, 10_000)
            nogaps = {k: {"starts": []} for k in L}
            ends = end_detail(w, L, nogaps)
            res[v] = (L, tel, ends)
        for chrom in res["v1"][0]:
            lab = chrom[6:]
            for e, key in (("5", "5p"), ("3", "3p")):
                row = [hap, chrom, f"{e}'", int(f"{lab}{e}" in changed)]
                for v in ("v1", "v2"):
                    _, tel, ends = res[v]
                    c = sum(tel[chrom][key])
                    row += [c, int(c >= 100), ends[chrom][key][0], ends[chrom][key][1]]
                out.write("\t".join(map(str, row)) + "\n")


if __name__ == "__main__":
    main()
