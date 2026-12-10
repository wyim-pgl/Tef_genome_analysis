#!/usr/bin/env python3
"""Join per-sequence GC (fasta_checks), HiFi depth (samtools coverage MAPQ>=0 and >=20),
organelle class and kraken2 window calls into one unplaced-contig table and flag outliers.
Nuclear baseline = length-weighted chromosome MAPQ>=0 depth (chromosome GC is 0.450-0.462).
Flags: GC_OUTLIER if GC outside [0.38, 0.52]; DEPTH_HIGH if MAPQ0 depth > 3x baseline;
DEPTH_LOW if < 0.25x baseline; KRAKEN if >= 1 classified 10-kb window.
Usage: unplaced_profile.py <hap> <workdir> <out.tsv>"""
import sys
from collections import Counter
h, W, out = sys.argv[1:4]
pre = "HAP1_" if h == "hap1" else "HAP2_"
def tsv(p):
    for l in open(p):
        if l.startswith("#") or l.startswith("seqid"):
            continue
        yield l.rstrip("\n").split("\t")
fc = {f[0]: f for f in tsv(f"{W}/{h}.fasta_checks.tsv")}
cov0 = {f[0][len(pre):]: float(f[6]) for f in tsv(f"{W}/{h}.cov_mq0.tsv")}
cov20 = {f[0][len(pre):]: float(f[6]) for f in tsv(f"{W}/{h}.cov_mq20.tsv")}
org = {f[0]: f[7] for f in tsv(f"{W}/{h}.organelle_by_seq.tsv")}
kr = Counter(); krtax = {}
try:
    for f in tsv(f"{W}/{h}.kraken.classified.tsv"):
        sid = f[0].rsplit("_sliding:", 1)[0]
        kr[sid] += 1; krtax.setdefault(sid, Counter())[f[1]] += 1
except FileNotFoundError:
    pass
chrom = [k for k in fc if not k.startswith("un")]
L = sum(int(fc[k][1]) for k in chrom)
base = sum(cov0[k] * int(fc[k][1]) for k in chrom) / L
gcs = sorted(float(fc[k][2]) for k in chrom)
print(f"{h} chromosome baseline MAPQ0 depth {base:.2f}; chromosome GC range {gcs[0]:.3f}-{gcs[-1]:.3f}")
with open(out, "w") as o:
    o.write("seqid\tlength\tgc\tdepth_mq0\tdepth_mq20\tdepth_ratio\torganelle_class\tkraken_windows\tkraken_top\tflags\n")
    for k, f in fc.items():
        if not k.startswith("un"):
            continue
        gc, d0 = float(f[2]), cov0.get(k, 0.0); r = d0 / base
        fl = []
        if not 0.38 <= gc <= 0.52: fl.append("GC_OUTLIER")
        if r > 3: fl.append("DEPTH_HIGH")
        if r < 0.25: fl.append("DEPTH_LOW")
        if kr[k]: fl.append("KRAKEN")
        top = krtax[k].most_common(1)[0][0] if k in krtax else ""
        o.write(f"{k}\t{f[1]}\t{gc:.4f}\t{d0:.2f}\t{cov20.get(k, 0):.2f}\t{r:.2f}\t{org.get(k, 'NONE')}\t"
                f"{kr[k]}\t{top}\t{','.join(fl) or '.'}\n")
