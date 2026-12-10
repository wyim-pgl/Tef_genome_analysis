#!/usr/bin/env python3
"""Helixer gene models -> TE-overlap filter, per-chromosome/subgenome counts, proteins.

Matches the 2026 teff pangenome filter: drop a gene when >= THRESHOLD of its CDS bp overlap
transposable-element annotation (pangenome text: "more than 80% of the CDS overlap with TEs").
TEs = RepeatMasker hits of the common archival PI-494237 EDTA library whose class is a TE class
(DNA, LTR, MITE, LINE, SINE, RC, Helitron, Unknown); Simple_repeat / Low_complexity / satellites and
small RNAs are not TEs and are excluded. Stdlib only (runs with any python >= 3.8).

Usage:
  helixer_postprocess.py --name own_hap1_full --gff X.helixer.gff3 --genome X.fa \
      --rm-out chr.out [--rm-out unplaced.out] --rm-chrom-prefix HAP1_Teff1H --outdir DIR
"""
import argparse
import bisect
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

TE_CLASS_PREFIXES = ("DNA", "LTR", "MITE", "LINE", "SINE", "RC", "Helitron", "Unknown")
CODON = {}
_b = "TCAG"
_aa = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for i, a in enumerate(_b):
    for j, b in enumerate(_b):
        for k, c in enumerate(_b):
            CODON[a + b + c] = _aa[16 * i + 4 * j + k]
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def parse_attrs(s):
    out = {}
    for kv in s.strip().split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            out[k] = v
    return out


def read_gff(path):
    """Return genes {id: dict}, transcripts {id: dict(gene, exons, cds)}."""
    genes, tx = {}, {}
    pending = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) != 9:
                raise ValueError(f"{path}: non-9-column GFF line: {line[:120]}")
            seqid, _, ftype, start, end, _, strand, phase, attrs = f
            a = parse_attrs(attrs)
            s, e = int(start), int(end)
            if ftype == "gene":
                genes[a["ID"]] = dict(seqid=seqid, start=s, end=e, strand=strand, tx=[])
            elif ftype in ("mRNA", "transcript"):
                tx[a["ID"]] = dict(gene=a["Parent"], seqid=seqid, strand=strand, start=s, end=e,
                                   exons=[], cds=[])
            elif ftype in ("exon", "CDS"):
                for p in a["Parent"].split(","):
                    pending.append((p, ftype, s, e, phase))
    for p, ftype, s, e, phase in pending:
        if p not in tx:
            raise ValueError(f"{path}: {ftype} parent {p} has no mRNA record")
        tx[p]["exons" if ftype == "exon" else "cds"].append((s, e, phase))
    for tid, t in tx.items():
        t["exons"].sort()
        t["cds"].sort()
        if t["gene"] in genes:
            genes[t["gene"]]["tx"].append(tid)
    return genes, tx


def merge(iv):
    iv = sorted(iv)
    out = []
    for s, e in iv:
        if out and s <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def read_rm(paths, rename):
    te = defaultdict(list)
    n = Counter()
    for p in paths:
        with open(p) as fh:
            for line in fh:
                f = line.split()
                if len(f) < 11 or not f[0].isdigit():
                    continue
                q, qs, qe, cls = f[4], int(f[5]), int(f[6]), f[10]
                if not cls.startswith(TE_CLASS_PREFIXES):
                    n["non_TE_hits"] += 1
                    continue
                te[rename(q)].append((qs, qe))
                n["TE_hits"] += 1
    merged = {k: merge(v) for k, v in te.items()}
    starts = {k: [s for s, _ in v] for k, v in merged.items()}
    return merged, starts, n


def overlap_bp(seqid, s, e, merged, starts):
    if seqid not in merged:
        return 0
    iv, st = merged[seqid], starts[seqid]
    i = max(bisect.bisect_right(st, e) - 1, 0)
    tot = 0
    while i >= 0 and i < len(iv):
        a, b = iv[i]
        if b < s:
            break
        if a <= e:
            tot += max(0, min(b, e) - max(a, s) + 1)
        i -= 1
    return tot


def read_fasta(path):
    seqs, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name:
        seqs[name] = "".join(buf)
    return seqs


def translate(cds_seq):
    return "".join(CODON.get(cds_seq[i:i + 3].upper(), "X") for i in range(0, len(cds_seq) - 2, 3))


def chrom_class(seqid, regex):
    m = re.match(regex, seqid)
    if not m:
        return "unplaced", "unplaced"
    return m.group(1) + m.group(2), m.group(2)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--name", required=True)
    ap.add_argument("--gff", required=True)
    ap.add_argument("--genome", required=True)
    ap.add_argument("--rm-out", action="append", required=True)
    ap.add_argument("--rm-chrom-prefix", default="",
                    help="prefix to add to bare RM chromosome names like 10A (hap1: HAP1_Teff1H)")
    ap.add_argument("--chrom-regex", required=True,
                    help=r"regex with (number)(A|B) groups for chromosomes, e.g. ^HAP1_Teff1H(\d+)([AB])$")
    ap.add_argument("--threshold", type=float, default=0.8)
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)

    def rename(q):
        return a.rm_chrom_prefix + q if re.match(r"^\d+[AB]$", q) else q

    genes, tx = read_gff(a.gff)
    merged, starts, rmn = read_rm(a.rm_out, rename)
    genome = read_fasta(a.genome)
    missing_rm = sorted({g["seqid"] for g in genes.values()} - set(merged))
    rows, keep = [], set()
    multi_tx = 0
    for gid, g in genes.items():
        if len(g["tx"]) != 1:
            multi_tx += 1
        cds = merge([(s, e) for t in g["tx"] for s, e, _ in tx[t]["cds"]])
        cds_bp = sum(e - s + 1 for s, e in cds)
        te_bp = sum(overlap_bp(g["seqid"], s, e, merged, starts) for s, e in cds)
        frac = te_bp / cds_bp if cds_bp else 0.0
        chrom, sub = chrom_class(g["seqid"], a.chrom_regex)
        te_gene = cds_bp > 0 and frac >= a.threshold
        no_cds = cds_bp == 0
        if not te_gene and not no_cds:
            keep.add(gid)
        rows.append((gid, g["seqid"], chrom, sub, g["start"], g["end"], g["strand"], len(g["tx"]),
                     cds_bp, te_bp, round(frac, 4), int(te_gene), int(frac > a.threshold), int(no_cds)))
    with open(out / f"{a.name}.gene_te.tsv", "w") as fh:
        fh.write("gene\tseqid\tchrom\tsubgenome\tstart\tend\tstrand\tn_tx\tcds_bp\tte_cds_bp\tte_frac\t"
                 "te_ge_thr\tte_gt_thr\tno_cds\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")

    # filtered GFF
    keep_tx = {t for t, v in tx.items() if v["gene"] in keep}
    with open(a.gff) as fi, open(out / f"{a.name}.helixer.TEfilt.gff3", "w") as fo:
        for line in fi:
            if line.startswith("#"):
                fo.write(line)
                continue
            f = line.split("\t")
            if len(f) != 9:
                continue
            at = parse_attrs(f[8])
            if f[2] == "gene":
                ok = at["ID"] in keep
            elif f[2] in ("mRNA", "transcript"):
                ok = at["ID"] in keep_tx
            else:
                ok = any(p in keep_tx for p in at.get("Parent", "").split(","))
            if ok:
                fo.write(line)

    # proteins (longest CDS transcript per gene; Helixer emits one per gene)
    qc = Counter()
    for label, gset in (("all", set(genes)), ("TEfilt", keep)):
        with open(out / f"{a.name}.helixer.{label}.pep.fa", "w") as fo:
            for gid in sorted(gset):
                best = max(genes[gid]["tx"], key=lambda t: sum(e - s + 1 for s, e, _ in tx[t]["cds"]),
                           default=None)
                if best is None or not tx[best]["cds"]:
                    qc[f"{label}_no_cds"] += 1
                    continue
                t = tx[best]
                seq = "".join(genome[t["seqid"]][s - 1:e] for s, e, _ in t["cds"])
                if t["strand"] == "-":
                    seq = seq.translate(COMP)[::-1]
                    first_phase = t["cds"][-1][2]
                else:
                    first_phase = t["cds"][0][2]
                off = int(first_phase) if first_phase in ("0", "1", "2") else 0
                pep = translate(seq[off:])
                if label == "TEfilt":
                    qc["len_mod3_ne0"] += (len(seq) - off) % 3 != 0
                    qc["internal_stop"] += "*" in pep.rstrip("*")
                    qc["starts_M"] += pep.startswith("M")
                    qc["ends_stop"] += pep.endswith("*")
                fo.write(f">{best} gene={gid}\n{pep.rstrip('*')}\n")

    by_chrom = Counter((r[2], r[3]) for r in rows)
    by_chrom_keep = Counter((r[2], r[3]) for r in rows if r[0] in keep)
    by_sub = Counter(r[3] for r in rows)
    by_sub_keep = Counter(r[3] for r in rows if r[0] in keep)
    summary = dict(
        name=a.name, gff=a.gff, genome=a.genome, rm_out=a.rm_out, threshold=a.threshold,
        te_definition="RepeatMasker hits with class prefix in " + ",".join(TE_CLASS_PREFIXES),
        rm_hits=dict(rmn), seqids_with_genes_but_no_TE_hits=missing_rm[:50],
        n_seqids_with_genes_but_no_TE_hits=len(missing_rm),
        genes_total=len(genes), transcripts_total=len(tx), genes_with_multiple_tx=multi_tx,
        genes_no_cds=sum(r[13] for r in rows),
        genes_te_ge_thr=sum(r[11] for r in rows), genes_te_gt_thr=sum(r[12] for r in rows),
        genes_kept=len(keep), transcripts_kept=len(keep_tx),
        by_subgenome_all=dict(by_sub), by_subgenome_kept=dict(by_sub_keep),
        by_chrom_all={f"{c}": n for (c, _), n in sorted(by_chrom.items())},
        by_chrom_kept={f"{c}": n for (c, _), n in sorted(by_chrom_keep.items())},
        protein_qc_TEfilt=dict(qc),
    )
    (out / f"{a.name}.summary.json").write_text(json.dumps(summary, indent=1))
    print(json.dumps({k: summary[k] for k in ("genes_total", "genes_te_ge_thr", "genes_kept",
                                                "by_subgenome_kept", "protein_qc_TEfilt")}))


if __name__ == "__main__":
    sys.exit(main())
