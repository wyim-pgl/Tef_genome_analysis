#!/usr/bin/env python3
"""Diagnostic SNVs between Dabbi (Salk_teff_dabbi_3.0) and PI-494237 hap1 from a paftools call output.

Filters (PREREGISTRATION.md): single-base A/C/G/T substitution; Dabbi position covered by exactly one
qualifying alignment (paftools depth column == 1); hap1 position covered by exactly one primary PAF record;
same chromosome name on both sides; no other paftools variant within --flank bp on either assembly;
no N within --gap-flank bp on either assembly; alleles re-read from both FASTAs; inside target exons.

Writes <out>/sites_genome.tsv (all filters except the exon one), <out>/sites.tsv (exon subset) and
<out>/sites_filter_log.tsv (counts removed at each step). Standard library only.
"""
import argparse
import bisect
import collections
import gzip
import hashlib
import os
import sys

COMP = str.maketrans("ACGT", "TGCA")


def read_fasta(path, keep=None):
    seqs, name, chunks = {}, None, []
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None and (keep is None or name in keep):
                    seqs[name] = "".join(chunks).upper()
                name, chunks = line[1:].split()[0], []
            elif keep is None or name in keep:
                chunks.append(line.strip())
    if name is not None and (keep is None or name in keep):
        seqs[name] = "".join(chunks).upper()
    return seqs


def primary_query_intervals(paf, min_mapq):
    iv = collections.defaultdict(list)
    with open(paf) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            tags = dict(t.split(":", 1) for t in f[12:] if t.count(":") >= 2)
            if tags.get("tp") != "A:P" or int(f[11]) < min_mapq:
                continue
            iv[f[0]].append((int(f[2]), int(f[3])))
    return iv


def cover_count(intervals, pos):
    return sum(1 for s, e in intervals if s <= pos < e)


def load_bed(path):
    bed = collections.defaultdict(list)
    with open(path) as fh:
        for line in fh:
            f = line.split("\t")
            bed[f[0]].append((int(f[1]), int(f[2]), f[3].strip() if len(f) > 3 else "."))
    for k in bed:
        bed[k].sort()
    return bed


def in_bed(bed_list, starts, pos):
    i = bisect.bisect_right(starts, pos) - 1
    # exon intervals can overlap (isoforms); scan back a few
    while i >= 0:
        s, e, name = bed_list[i]
        if s <= pos < e:
            return name
        if s < pos - 200000:
            break
        i -= 1
    return None


def near_other(sorted_pos, pos, flank):
    i = bisect.bisect_left(sorted_pos, pos - flank)
    while i < len(sorted_pos) and sorted_pos[i] <= pos + flank:
        if sorted_pos[i] != pos:
            return True
        i += 1
    return False


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--var", required=True, help="paftools.js call output (V lines)")
    ap.add_argument("--paf", required=True)
    ap.add_argument("--dabbi-fa", required=True)
    ap.add_argument("--hap1-fa", required=True, help="hap1 chromosomes as aligned (names 1A..10B)")
    ap.add_argument("--quant-fa", required=True, help="RNA-seq reference HAP1.fa (names HAP1_Teff1H1A..)")
    ap.add_argument("--rename", required=True, help="chromosome_rename.tsv source_id -> alignment_id")
    ap.add_argument("--exons", required=True, help="target exon BED in quant-fa names")
    ap.add_argument("--flank", type=int, default=10)
    ap.add_argument("--gap-flank", type=int, default=1000)
    ap.add_argument("--min-mapq", type=int, default=5)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    ren = {}
    with open(a.rename) as fh:
        next(fh)
        for line in fh:
            src, aid = line.split()
            ren[aid] = "HAP1_" + src
    dab = read_fasta(a.dabbi_fa, keep=set(ren))
    hap = read_fasta(a.hap1_fa, keep=set(ren))
    quant = read_fasta(a.quant_fa, keep=set(ren.values()))
    ident = []
    for aid, qn in sorted(ren.items()):
        same = hashlib.md5(hap[aid].encode()).hexdigest() == hashlib.md5(quant[qn].encode()).hexdigest()
        ident.append((aid, qn, len(hap[aid]), len(quant[qn]), same))
    with open(os.path.join(a.out, "hap1_sequence_identity.tsv"), "w") as fh:
        fh.write("alignment_id\tquant_contig\tlen_aligned\tlen_quant\tidentical_md5\n")
        for r in ident:
            fh.write("\t".join(map(str, r)) + "\n")
    if not all(r[4] for r in ident):
        sys.exit("hap1 alignment FASTA differs from the RNA-seq reference; stop")

    qiv = primary_query_intervals(a.paf, a.min_mapq)
    allv = []
    with open(a.var) as fh:
        for line in fh:
            if not line.startswith("V\t"):
                continue
            f = line.rstrip("\n").split("\t")
            allv.append(dict(t=f[1], ts=int(f[2]), te=int(f[3]), depth=int(f[4]), mapq=int(f[5]),
                             ref=f[6].upper(), alt=f[7].upper(), q=f[8], qs=int(f[9]), qe=int(f[10]), strand=f[11]))
    tpos = collections.defaultdict(list)
    qpos = collections.defaultdict(list)
    for v in allv:
        for p in range(v["ts"], max(v["te"], v["ts"] + 1)):
            tpos[v["t"]].append(p)
        for p in range(v["qs"], max(v["qe"], v["qs"] + 1)):
            qpos[v["q"]].append(p)
    for d in (tpos, qpos):
        for k in d:
            d[k].sort()

    bed = load_bed(a.exons)
    bstarts = {k: [s for s, _, _ in v] for k, v in bed.items()}
    log = collections.OrderedDict()
    log["paftools_V_records"] = len(allv)
    steps = collections.Counter()
    out_g, out_e = [], []
    for v in allv:
        if not (len(v["ref"]) == 1 and len(v["alt"]) == 1 and v["ref"] in "ACGT" and v["alt"] in "ACGT"):
            steps["not_snv"] += 1; continue
        if v["depth"] != 1:
            steps["dabbi_depth_ne_1"] += 1; continue
        if v["q"] != v["t"] or v["t"] not in ren:
            steps["not_same_chromosome"] += 1; continue
        if cover_count(qiv[v["q"]], v["qs"]) != 1:
            steps["hap1_primary_cover_ne_1"] += 1; continue
        if near_other(tpos[v["t"]], v["ts"], a.flank) or near_other(qpos[v["q"]], v["qs"], a.flank):
            steps["variant_within_flank"] += 1; continue
        d, h = dab[v["t"]], hap[v["q"]]
        g = a.gap_flank
        if "N" in d[max(0, v["ts"] - g):v["ts"] + g + 1] or "N" in h[max(0, v["qs"] - g):v["qs"] + g + 1]:
            steps["N_within_gap_flank"] += 1; continue
        hb = h[v["qs"]]
        hap_allele_t = v["alt"] if v["strand"] == "+" else v["alt"].translate(COMP)
        if d[v["ts"]] != v["ref"] or hb != hap_allele_t:
            steps["fasta_allele_mismatch"] += 1; continue
        qn = ren[v["q"]]
        row = [v["q"], qn, v["qs"] + 1, hb, v["t"], v["ts"] + 1, v["ref"], v["strand"]]
        # hap1-orientation Dabbi allele (what a read on the hap1 reference carries if Dabbi-like)
        dab_hap_orient = v["ref"] if v["strand"] == "+" else v["ref"].translate(COMP)
        row.append(dab_hap_orient)
        gene = in_bed(bed.get(qn, []), bstarts.get(qn, []), v["qs"])
        row.append(gene or ".")
        out_g.append(row)
        if gene:
            out_e.append(row)
    log.update(steps)
    log["kept_genome"] = len(out_g)
    log["kept_target_exons"] = len(out_e)
    hdr = "chrom\thap1_contig\thap1_pos\thap1_allele\tdabbi_contig\tdabbi_pos\tdabbi_allele_dabbi_strand\tstrand\tdabbi_allele_hap1_strand\tgene\n"
    for name, rows in (("sites_genome.tsv", out_g), ("sites.tsv", out_e)):
        with open(os.path.join(a.out, name), "w") as fh:
            fh.write(hdr)
            for r in rows:
                fh.write("\t".join(map(str, r)) + "\n")
    with open(os.path.join(a.out, "sites_filter_log.tsv"), "w") as fh:
        for k, n in log.items():
            fh.write(f"{k}\t{n}\n")
    print(dict(log))


if __name__ == "__main__":
    main()
