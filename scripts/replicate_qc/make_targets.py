#!/usr/bin/env python3
"""Bounded SNP / gene-body target set: top-N expressed nuclear genes (median CPM over the 72 tef
libraries, chromosome-anchored HAP1_Teff1H* contigs only).

Usage: make_targets.py COUNTS GTF N OUTDIR
Writes OUTDIR/targets_genes.tsv, targets_exons.bed (merged exons of all transcripts, BED 0-based)
and genebody_bins.bed (10 transcript-length bins of each gene's longest transcript, 5'->3').
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rqc  # noqa: E402

NBINS = 10


def main(counts, gtf, n, outdir):
    out = Path(outdir); out.mkdir(parents=True, exist_ok=True)
    cts = pd.read_csv(counts, sep="\t", index_col=0)
    cpm = cts / cts.sum() * 1e6
    tx = rqc.parse_gtf_exons(open(gtf))
    lt = rqc.longest_transcript(tx)
    nuclear = [g for g in cpm.index if g in lt and lt[g]["chrom"].startswith("HAP1_Teff1H")]
    med = cpm.loc[nuclear].median(axis=1).sort_values(ascending=False)
    top = med.index[: int(n)]
    rows, exons, bins = [], [], []
    by_gene = {}
    for t, d in tx.items():
        by_gene.setdefault(d["gene"], []).append(d)
    for g in top:
        d = lt[g]
        rows.append(dict(gene=g, chrom=d["chrom"], strand=d["strand"], tid=d["tid"],
                         tx_len=sum(e - s + 1 for s, e in d["exons"]), median_cpm=round(med[g], 2)))
        allex = rqc.merge_intervals([e for dd in by_gene[g] for e in dd["exons"]])
        exons += [(d["chrom"], s - 1, e, g) for s, e in allex]
        if rows[-1]["tx_len"] >= 300:
            for b, s, e in rqc.transcript_bins(d["exons"], d["strand"], NBINS):
                bins.append((d["chrom"], s - 1, e, f"{g}|{b}"))
    pd.DataFrame(rows).to_csv(out / "targets_genes.tsv", sep="\t", index=False)
    pd.DataFrame(sorted(exons)).to_csv(out / "targets_exons.bed", sep="\t", header=False, index=False)
    pd.DataFrame(sorted(bins)).to_csv(out / "genebody_bins.bed", sep="\t", header=False, index=False)
    print(f"genes {len(rows)}; exonic bp {sum(e - s for _, s, e, _ in exons):,}; "
          f"median CPM range {med[top].min():.1f}-{med[top].max():.1f}; bins {len(bins)}")


if __name__ == "__main__":
    main(*sys.argv[1:5])
