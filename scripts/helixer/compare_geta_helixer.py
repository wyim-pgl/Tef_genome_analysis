#!/usr/bin/env python3
"""GETA (original hap1 annotation, read-only) vs Helixer hap1: gene-level and intron-chain concordance,
and classification of the structurally flagged GETA transcripts (exon path vs CDS path).

Definitions
- Coordinates: GETA seqids (Teff1H10A, un1h...) ; Helixer seqids carry the FASTA prefix "HAP1_", stripped here.
- Helixer partner of a GETA gene: a Helixer gene on the same strand whose CDS overlaps the GETA CDS by >= 1 bp.
- CDS intron chain: ordered introns between consecutive CDS segments.  Exact match = identical tuple.
- Exon-path introns of a flagged transcript: introns between its exons that overlap its CDS span.
  CDS-path introns: introns between its CDS segments.  Discriminating introns: D_cds = CDS-path minus exon-path,
  D_exon = exon-path minus CDS-path (both within the CDS span).
- Per flagged transcript and each partner Helixer transcript H (H introns = exon introns of H):
    supports CDS path  : every D_cds intron is an H intron and no D_exon intron is.
    supports exon path : no D_cds intron is an H intron, and every D_exon intron is an H intron;
                         if D_exon is empty (exon path simply retains the CDS-defined intron) every D_cds
                         interval must lie inside one H exon.
  Transcript class = cds_path / exon_path if any partner supports only that path, conflicting if partners
  support both, neither if a partner exists but supports neither, no_helixer_model if no partner.
  Gene class: the single class shared by all its flagged transcripts, otherwise "mixed".
Stdlib only.
"""
import argparse
import json
from collections import Counter, defaultdict
from pathlib import Path

from helixer_postprocess import read_gff


def introns(segs):
    segs = sorted((s, e) for s, e, *_ in segs)
    return tuple((segs[i][1] + 1, segs[i + 1][0] - 1) for i in range(len(segs) - 1))


def parse_iv(s):
    return [tuple(map(int, x.split("-"))) for x in s.split(",") if x]


class Index:
    """Same-strand interval index of Helixer genes by CDS span, 100 kb bins."""

    def __init__(self, genes, tx, strip=""):
        self.bins = defaultdict(list)
        self.genes, self.tx = genes, tx
        for gid, g in genes.items():
            cds = [(s, e) for t in g["tx"] for s, e, _ in tx[t]["cds"]]
            if not cds:
                continue
            seq = g["seqid"][len(strip):] if strip and g["seqid"].startswith(strip) else g["seqid"]
            s, e = min(c[0] for c in cds), max(c[1] for c in cds)
            g["cds_iv"] = sorted(cds)
            g["key"] = (seq, g["strand"])
            for b in range(s // 100000, e // 100000 + 1):
                self.bins[(seq, g["strand"], b)].append((s, e, gid))

    def partners(self, seq, strand, cds):
        s, e = min(c[0] for c in cds), max(c[1] for c in cds)
        hits = set()
        for b in range(s // 100000, e // 100000 + 1):
            for hs, he, gid in self.bins.get((seq, strand, b), ()):
                if hs <= e and he >= s and gid not in hits:
                    if any(a <= d and b2 >= c for a, b2 in self.genes[gid]["cds_iv"] for c, d in cds):
                        hits.add(gid)
        return sorted(hits)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--geta-gff", required=True)
    ap.add_argument("--helixer-gff", required=True, help="TE-filtered Helixer GFF3 (primary)")
    ap.add_argument("--helixer-all-gff", help="unfiltered Helixer GFF3 (for no-model sensitivity)")
    ap.add_argument("--flags", required=True, help="affected_transcripts.tsv")
    ap.add_argument("--housekeeping", required=True)
    ap.add_argument("--busco-table", required=True, help="GETA hap1 proteins BUSCO full_table.tsv")
    ap.add_argument("--strip", default="HAP1_")
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)

    gg, gt = read_gff(a.geta_gff)
    hap1 = {k: v for k, v in gg.items() if v["seqid"].startswith(("Teff1H", "un1h"))}
    hg, ht = read_gff(a.helixer_gff)
    idx = Index(hg, ht, a.strip)
    idx_all = None
    if a.helixer_all_gff:
        ag, at = read_gff(a.helixer_all_gff)
        idx_all = Index(ag, at, a.strip)

    def h_introns(gid, index):
        return [introns(index.tx[t]["exons"]) for t in index.genes[gid]["tx"]]

    def h_cds_chains(gid, index):
        return [introns(index.tx[t]["cds"]) for t in index.genes[gid]["tx"]]

    # ---- gene-level concordance over all hap1 GETA genes
    gene_rows = []
    c = Counter()
    for gid, g in hap1.items():
        tids = [t for t in g["tx"] if gt[t]["cds"]]
        if not tids:
            c["geta_no_cds"] += 1
            continue
        cds_all = sorted({(s, e) for t in tids for s, e, _ in gt[t]["cds"]})
        p = idx.partners(g["seqid"], g["strand"], cds_all)
        geta_chains = {introns(gt[t]["cds"]) for t in tids}
        geta_ex_chains = {introns(gt[t]["exons"]) for t in tids}
        hchains = {ch for h in p for ch in h_cds_chains(h, idx)}
        hex_chains = {ch for h in p for ch in h_introns(h, idx)}
        cds_exact = bool(geta_chains & hchains)
        ex_exact = bool(geta_ex_chains & hex_chains)
        single_exon = all(len(gt[t]["cds"]) == 1 for t in tids)
        c["genes"] += 1
        c["with_partner"] += bool(p)
        c["one_partner"] += len(p) == 1
        c["multi_partner_merge_or_split"] += len(p) > 1
        c["cds_chain_exact_any_tx"] += cds_exact
        c["exon_chain_exact_any_tx"] += ex_exact
        c["multi_cds_exon_genes"] += not single_exon
        c["multi_cds_exon_genes_cds_chain_exact"] += (not single_exon) and cds_exact
        gene_rows.append((gid, g["seqid"], g["strand"], len(p), ",".join(p), int(cds_exact), int(ex_exact),
                          int(single_exon)))
    with open(out / "geta_hap1_gene_concordance.tsv", "w") as fh:
        fh.write("geta_gene\tseqid\tstrand\tn_helixer_partners\thelixer_partners\tcds_intron_chain_exact\t"
                 "exon_intron_chain_exact\tgeta_single_cds_segment\n")
        for r in gene_rows:
            fh.write("\t".join(map(str, r)) + "\n")
    # Helixer genes with no GETA partner (reverse direction)
    geta_index = Index(hap1, gt)
    h_no_geta = sum(1 for h, v in hg.items() if "cds_iv" in v and
                    not geta_index.partners(v["key"][0], v["key"][1], v["cds_iv"]))

    # ---- flagged transcripts
    flag_rows, tclass = [], {}
    import csv
    with open(a.flags) as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        flagged = [r for r in rd if r["assembly"] == "PI494237_hap1"]

    def classify(r, index):
        cds = parse_iv(r["CDS_intervals"])
        exons = parse_iv(r["exon_intervals"])
        cs, ce = min(x[0] for x in cds), max(x[1] for x in cds)
        cint = set(introns(cds))
        eint = {i for i in introns(exons) if i[0] <= ce and i[1] >= cs}
        d_cds, d_exon = cint - eint, eint - cint
        p = index.partners(r["seqid"], r["strand"], cds)
        sup = set()
        detail = []
        for h in p:
            for t in index.genes[h]["tx"]:
                hi = set(introns(index.tx[t]["exons"]))
                hex_ = index.tx[t]["exons"]
                cds_hit = len(d_cds & hi)
                ex_hit = len(d_exon & hi)
                s_cds = bool(d_cds) and cds_hit == len(d_cds) and ex_hit == 0
                if d_exon:
                    s_ex = cds_hit == 0 and ex_hit == len(d_exon)
                else:
                    s_ex = cds_hit == 0 and all(any(a <= i0 and i1 <= b for a, b, _ in hex_) for i0, i1 in d_cds)
                if s_cds:
                    sup.add("cds_path")
                if s_ex:
                    sup.add("exon_path")
                hchain = introns(index.tx[t]["cds"])
                detail.append(f"{t}:dcds{cds_hit}/{len(d_cds)}:dexon{ex_hit}/{len(d_exon)}"
                              f":cds_chain_eq_geta_cds={int(hchain == tuple(sorted(cint)))}")
        if not p:
            cl = "no_helixer_model"
        elif sup == {"cds_path"}:
            cl = "cds_path"
        elif sup == {"exon_path"}:
            cl = "exon_path"
        elif sup:
            cl = "conflicting"
        else:
            cl = "neither"
        return cl, p, len(d_cds), len(d_exon), ";".join(detail)

    for r in flagged:
        cl, p, ndc, nde, det = classify(r, idx)
        cl_all = classify(r, idx_all)[0] if idx_all else ""
        tclass[r["transcript"]] = (r["gene"], cl)
        flag_rows.append((r["gene"], r["transcript"], r["classification"], ndc, nde, cl, cl_all,
                          ",".join(p), det))
    with open(out / "flagged_hap1_transcripts_helixer.tsv", "w") as fh:
        fh.write("gene\ttranscript\tflag_classification\tn_discriminating_cds_introns\t"
                 "n_discriminating_exon_introns\thelixer_class\thelixer_class_unfiltered\thelixer_partners\tdetail\n")
        for r in flag_rows:
            fh.write("\t".join(map(str, r)) + "\n")
    by_gene = defaultdict(set)
    for g, cl in tclass.values():
        by_gene[g].add(cl)
    gclass = Counter(next(iter(v)) if len(v) == 1 else "mixed" for v in by_gene.values())
    tcount = Counter(cl for _, cl in tclass.values())
    tcount_by_flag = Counter((r[2], r[5]) for r in flag_rows)

    # baseline: same Helixer-partner / exact CDS chain rates for non-flagged multi-segment genes
    flagged_genes = set(by_gene)
    base = Counter()
    for row in gene_rows:
        if row[0] in flagged_genes:
            base["flagged_genes"] += 1
            base["flagged_cds_chain_exact_any_tx"] += row[5]
            base["flagged_with_partner"] += row[3] > 0
        elif not row[7]:
            base["nonflagged_multi_segment_genes"] += 1
            base["nonflagged_multi_segment_cds_chain_exact"] += row[5]
            base["nonflagged_multi_segment_with_partner"] += row[3] > 0

    # housekeeping and BUSCO-complete GETA genes
    hk = [l.rstrip("\n").split("\t") for l in open(a.housekeeping) if l.strip()]
    rowmap = {r[0]: r for r in gene_rows}
    hk_rows = [(g, d, rowmap[g][3] if g in rowmap else "NA", rowmap[g][5] if g in rowmap else "NA")
               for g, d in hk]
    busco_genes = set()
    for l in open(a.busco_table):
        if l.startswith("#"):
            continue
        f = l.rstrip("\n").split("\t")
        if len(f) > 2 and f[1] in ("Complete", "Duplicated") and f[2]:
            busco_genes.add(f[2].rsplit(".t", 1)[0])
    busco_hit = sum(1 for g in busco_genes if g in rowmap and rowmap[g][3] > 0)
    busco_exact = sum(1 for g in busco_genes if g in rowmap and rowmap[g][5])

    summary = dict(
        geta_hap1_genes=len(hap1), helixer_genes=len(hg), gene_level=dict(c),
        helixer_genes_without_geta_partner=h_no_geta,
        flagged_hap1_transcripts=len(flagged), flagged_hap1_genes=len(by_gene),
        flagged_transcript_class=dict(tcount),
        flagged_transcript_class_unfiltered=dict(Counter(r[6] for r in flag_rows)) if idx_all else None,
        flagged_transcript_class_by_flag={f"{k[0]}|{k[1]}": v for k, v in sorted(tcount_by_flag.items())},
        flagged_gene_class=dict(gclass), baseline=dict(base),
        housekeeping=[dict(gene=g, desc=d, n_partners=n, cds_chain_exact=e) for g, d, n, e in hk_rows],
        busco_geta_complete_genes=len(busco_genes), busco_genes_with_helixer_partner=busco_hit,
        busco_genes_cds_chain_exact=busco_exact,
    )
    (out / "compare_summary.json").write_text(json.dumps(summary, indent=1))
    print(json.dumps({k: summary[k] for k in ("gene_level", "flagged_transcript_class", "flagged_gene_class",
                                                "baseline")}, indent=1))


if __name__ == "__main__":
    main()
