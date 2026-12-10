"""Stream `bcftools query` lines (CHROM POS REF ALT AD) and aggregate per gene.

Usage: agg_sites.py GENES_BED OUT_PREFIX < query_lines

GENES_BED: chrom, start0, end, gene (exon union per gene, sorted by chrom, start).
Writes OUT_PREFIX.genes.tsv (gene, covered_bp at DP>=10, n_homalt AF>=0.9, n_mixed 0.2<=AF<0.8)
and OUT_PREFIX.sites.tsv.gz (every exonic site with DP>=10 and AF>=0.2: chrom pos ref alt dp alt_n genes).
AF = reads of the most frequent non-reference base / reads of all bases at the site.
"""
import gzip
import sys
from collections import defaultdict

MIN_DP = 10
HOM = 0.9
MIX_LO, MIX_HI = 0.2, 0.8


def load_bed(path):
    by_chrom = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            c, s, e, g = line.rstrip("\n").split("\t")[:4]
            by_chrom[c].append((int(s), int(e), g))
    for c in by_chrom:
        by_chrom[c].sort()
    return by_chrom


def main():
    bed = load_bed(sys.argv[1])
    out = sys.argv[2]
    cov = defaultdict(int)
    hom = defaultdict(int)
    mix = defaultdict(int)
    for c in bed:
        for _, _, g in bed[c]:
            cov[g] += 0
    sites = gzip.open(out + ".sites.tsv.gz", "wt")
    cur_chrom, ivs, k, active = None, [], 0, []
    n_lines = 0
    for line in sys.stdin:
        n_lines += 1
        chrom, pos, ref, alt, ad = line.rstrip("\n").split("\t")
        pos = int(pos)
        if chrom != cur_chrom:
            cur_chrom, ivs, k, active = chrom, bed.get(chrom, []), 0, []
        p0 = pos - 1
        while k < len(ivs) and ivs[k][0] <= p0:
            active.append(ivs[k])
            k += 1
        active = [iv for iv in active if iv[1] > p0]
        genes = {iv[2] for iv in active if iv[0] <= p0}
        if not genes or ref.upper() == "N":
            continue
        counts = [int(x) for x in ad.split(",")] if ad not in (".", "") else [0]
        dp = sum(counts)
        if dp < MIN_DP:
            continue
        alts = alt.split(",")
        best_n, best_a = 0, "."
        for a, n in zip(alts, counts[1:]):
            if a != "<*>" and n > best_n:
                best_n, best_a = n, a
        af = best_n / dp
        for g in genes:
            cov[g] += 1
            if af >= HOM:
                hom[g] += 1
            elif MIX_LO <= af < MIX_HI:
                mix[g] += 1
        if af >= MIX_LO:
            sites.write(f"{chrom}\t{pos}\t{ref}\t{best_a}\t{dp}\t{best_n}\t{','.join(sorted(genes))}\n")
    sites.close()
    with open(out + ".genes.tsv", "w") as fh:
        fh.write("gene\tcovered_bp\tn_homalt\tn_mixed\n")
        for g in sorted(cov):
            fh.write(f"{g}\t{cov[g]}\t{hom[g]}\t{mix[g]}\n")
    print(f"lines {n_lines}", file=sys.stderr)


if __name__ == "__main__":
    main()
