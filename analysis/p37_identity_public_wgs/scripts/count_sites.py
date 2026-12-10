"""Stream `bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%AD]\n'` (multi-sample, all covered
positions, SNV mode) and tally per-sample callable / homozygous-alt / mixed sites, genome-wide and in
exons, plus pairwise homozygous discordance between samples.

Usage: count_sites.py EXON_MERGED_BED SAMPLES(comma) CAPS(comma) OUT_PREFIX < query_lines

Definitions (per sample; DP = sum of AD after mpileup -q/-Q filters):
  callable2 : 2 <= DP <= cap
  homalt    : callable2, REF reads = 0, top non-REF base >= 2 reads and >= 0.9 * DP
  callable4 : 4 <= DP <= cap
  mixed     : callable4, REF >= 2 and top non-REF >= 2 reads, each >= 0.2 * DP
  hom call  : callable2 and one base (REF or top non-REF) >= 2 reads and >= 0.9 * DP
Pairwise: sites where both samples have a hom call; discordant = different bases.
Writes OUT_PREFIX.counts.tsv, OUT_PREFIX.pairs.tsv, OUT_PREFIX.homalt_sites.tsv.gz.
"""
import gzip
import sys
from collections import defaultdict


def load_bed(path):
    by_chrom = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            c, s, e = line.rstrip("\n").split("\t")[:3]
            by_chrom[c].append((int(s), int(e)))
    for c in by_chrom:
        by_chrom[c].sort()
    return by_chrom


def main():
    bed = load_bed(sys.argv[1])
    samples = sys.argv[2].split(",")
    caps = [int(x) for x in sys.argv[3].split(",")]
    out = sys.argv[4]
    n = len(samples)
    if len(caps) != n:
        sys.exit("caps and samples differ in length")
    keys = ["callable2", "homalt", "callable4", "mixed"]
    tally = {scope: [dict.fromkeys(keys, 0) for _ in range(n)] for scope in ("genome", "exon")}
    pairs = {scope: defaultdict(lambda: [0, 0]) for scope in ("genome", "exon")}
    sites = gzip.open(out + ".homalt_sites.tsv.gz", "wt")
    cur, ivs, k = None, [], 0
    n_lines = 0
    for line in sys.stdin:
        n_lines += 1
        f = line.rstrip("\n").split("\t")
        chrom, pos, ref, alt = f[0], int(f[1]), f[2], f[3]
        if ref.upper() == "N":
            continue
        if chrom != cur:
            cur, ivs, k = chrom, bed.get(chrom, []), 0
        p0 = pos - 1
        while k < len(ivs) and ivs[k][1] <= p0:
            k += 1
        in_exon = k < len(ivs) and ivs[k][0] <= p0
        alts = alt.split(",")
        calls = [None] * n
        homalt_any = []
        for i in range(n):
            ad = f[4 + i]
            if ad in (".", ""):
                continue
            cnt = [int(x) for x in ad.split(",")]
            dp = sum(cnt)
            if dp < 2 or dp > caps[i]:
                continue
            r = cnt[0]
            best, best_base = 0, None
            for j, a in enumerate(alts, start=1):
                if a != "<*>" and j < len(cnt) and cnt[j] > best:
                    best, best_base = cnt[j], a
            is_hom_alt = r == 0 and best >= 2 and best >= 0.9 * dp
            is_mixed = dp >= 4 and r >= 2 and best >= 2 and r >= 0.2 * dp and best >= 0.2 * dp
            for scope in (("genome", "exon") if in_exon else ("genome",)):
                t = tally[scope][i]
                t["callable2"] += 1
                if dp >= 4:
                    t["callable4"] += 1
                if is_hom_alt:
                    t["homalt"] += 1
                if is_mixed:
                    t["mixed"] += 1
            if r >= 2 and r >= 0.9 * dp:
                calls[i] = ref.upper()
            elif best >= 2 and best >= 0.9 * dp:
                calls[i] = best_base
            if is_hom_alt:
                homalt_any.append(f"{samples[i]}:{best_base}:{best}")
        for i in range(n):
            if calls[i] is None:
                continue
            for j in range(i + 1, n):
                if calls[j] is None:
                    continue
                for scope in (("genome", "exon") if in_exon else ("genome",)):
                    p = pairs[scope][(i, j)]
                    p[0] += 1
                    if calls[i] != calls[j]:
                        p[1] += 1
        if homalt_any:
            sites.write(f"{chrom}\t{pos}\t{ref}\t{int(in_exon)}\t{';'.join(homalt_any)}\n")
    sites.close()
    with open(out + ".counts.tsv", "w") as fh:
        fh.write("scope\tsample\t" + "\t".join(keys) + "\n")
        for scope in ("genome", "exon"):
            for i in range(n):
                fh.write(f"{scope}\t{samples[i]}\t" + "\t".join(str(tally[scope][i][x]) for x in keys) + "\n")
    with open(out + ".pairs.tsv", "w") as fh:
        fh.write("scope\tsample_a\tsample_b\tboth_hom\tdiscordant\n")
        for scope in ("genome", "exon"):
            for i in range(n):
                for j in range(i + 1, n):
                    b, d = pairs[scope][(i, j)]
                    fh.write(f"{scope}\t{samples[i]}\t{samples[j]}\t{b}\t{d}\n")
    print(f"lines {n_lines}", file=sys.stderr)


if __name__ == "__main__":
    main()
