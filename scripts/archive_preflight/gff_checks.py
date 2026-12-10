#!/usr/bin/env python3
"""Release GFF3 checks against the release FASTA (fasta_checks.tsv) and organelle calls.
Reports: seqids missing from FASTA, out-of-bounds features, feature types, attribute keys
per type, genes on wholly/partially organellar unplaced contigs and inside gap-delimited
organellar chromosome segments, and presence of ##sequence-region / ##gff-version pragmas.
Usage: gff_checks.py <gff3.gz> <fasta_checks.tsv> <organelle_by_seq.tsv> <organellar_segments.tsv>"""
import gzip, sys
from collections import Counter, defaultdict
gff, checks, org, segs = sys.argv[1:5]
lens = {l.split("\t")[0]: int(l.split("\t")[1]) for l in list(open(checks))[1:]}
orgcls = {l.split("\t")[0]: l.rstrip().split("\t")[7] for l in list(open(org))[1:]}
segl = defaultdict(list)
for l in list(open(segs))[1:]:
    f = l.split("\t"); segl[f[0]].append((int(f[3]), int(f[4])))
types, keys, pragmas = Counter(), defaultdict(Counter), Counter()
missing, oob, gseq = set(), 0, Counter()
genes_org, genes_seg, gff_seqids = Counter(), [], set()
with gzip.open(gff, "rt") as fh:
    for line in fh:
        if line.startswith("##"):
            pragmas[line.split()[0]] += 1; continue
        if line.startswith("#") or not line.strip():
            continue
        f = line.rstrip("\n").split("\t")
        sid, t, s, e = f[0], f[2], int(f[3]), int(f[4])
        gff_seqids.add(sid); types[t] += 1
        for kv in f[8].split(";"):
            if "=" in kv:
                keys[t][kv.split("=", 1)[0]] += 1
        if sid not in lens:
            missing.add(sid); continue
        if s < 1 or e > lens[sid] or s > e:
            oob += 1
        if t == "gene":
            gseq[sid] += 1
            if orgcls.get(sid, "").startswith("ORGANELLE"):
                genes_org[orgcls[sid]] += 1
            if any(s - 1 < b and e > a for a, b in segl.get(sid, [])):
                genes_seg.append((sid, s, e, f[8].split(";")[0]))
print("pragmas", dict(pragmas), "sequence_region_lines", pragmas.get('##sequence-region', 0))
print("gff_seqids", len(gff_seqids), "missing_from_fasta", len(missing), "out_of_bounds", oob)
print("types", dict(types))
for t in ("gene", "mRNA", "CDS"):
    print("attr_keys", t, dict(keys[t]))
print("genes_on_organellar_unplaced", dict(genes_org))
print("genes_in_organellar_chrom_segments", len(genes_seg))
for g in genes_seg[:50]:
    print("  ", *g)
