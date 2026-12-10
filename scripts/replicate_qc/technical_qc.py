#!/usr/bin/env python3
"""Per-library technical QC for the 72 tef libraries (run on pronghorn).

Usage: technical_qc.py QUANT_DIR WORK_DIR MULTIQC_HTML RUN_IDS MITO_EVIDENCE OUT_TSV
  QUANT_DIR  ~/scratch/data/Teff/hap1_quant (qc/*.Log.final.out, counts/*.s{0,1,2}.txt.summary,
             teff_hap1_counts_s0.tsv)
  WORK_DIR   audit workdir (contigs/<S>.tsv, kmer/<S>.tsv, genebody_counts.tsv)
"""
import io
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rqc  # noqa: E402


def multiqc_general(html):
    """MultiQC general-stats table -> per-library %dups, %GC, FastQC %failed (mean of R1/R2)."""
    h = Path(html).read_text()
    m = re.search(r'<table[^>]*id="general_stats_table".*?</table>', h, re.S)
    t = pd.read_html(io.StringIO(m.group(0)))[0]
    t = t[t["Sample Name"].str.match(r".*_R[12]$")].copy()
    t["sample"] = t["Sample Name"].str.replace(r"_R[12]$", "", regex=True)
    for c in ["% Dups", "% GC", "% Failed"]:
        t[c] = t[c].astype(str).str.rstrip("%").astype(float)
    return t.groupby("sample")[["% Dups", "% GC", "% Failed"]].mean().rename(
        columns={"% Dups": "fastqc_dup_pct", "% GC": "fastqc_gc_pct", "% Failed": "fastqc_failed_pct"})


def genebody(fc_counts):
    """featureCounts table over 10 transcript bins per gene (Geneid 'gene|bin', 0 = 5' end) ->
    per library 3'/5' ratio of read density (bins 8-9 over bins 0-1, +1 pseudo-density per kb,
    median over genes with >= 200 reads) and the median density profile (normalised to bin mean)."""
    d = pd.read_csv(fc_counts, sep="\t", comment="#")
    libs = [c for c in d.columns[6:]]
    d = d.rename(columns={c: Path(c).stem for c in libs})
    names = [Path(c).stem for c in libs]
    d[["gene", "bin"]] = d["Geneid"].str.split("|", expand=True)
    d["bin"] = d["bin"].astype(int)
    dens = d.set_index(["gene", "bin"])[names].div(d.set_index(["gene", "bin"])["Length"] / 1000, axis=0)
    out, prof = {}, {}
    for n in names:
        cnt = d.pivot(index="gene", columns="bin", values=n)
        m = dens[n].unstack()
        m = m[cnt.sum(axis=1) >= 200]
        r = (m[[8, 9]].mean(axis=1) + 1) / (m[[0, 1]].mean(axis=1) + 1)
        out[n] = dict(genebody_3to5_ratio=round(float(np.median(r)), 3), genebody_genes=int(len(m)))
        prof[n] = m.div(m.mean(axis=1), axis=0).median()
    return pd.DataFrame(out).T, pd.DataFrame(prof)


def main(quant, work, mqc, run_ids, mito, out_tsv):
    quant, work = Path(quant), Path(work)
    samples = (quant / "samples.txt").read_text().split()
    mito_ctg = set(pd.read_csv(mito, sep="\t", comment="#").query("`class` == 'MITO'")["seqid"])
    cts = pd.read_csv(quant / "teff_hap1_counts_s0.tsv", sep="\t", index_col=0)
    rows = []
    for s in samples:
        st = rqc.parse_star_log((quant / f"qc/{s}.Log.final.out").read_text())
        fc = {k: rqc.parse_fc_summary((quant / f"counts/{s}.s{k}.txt.summary").read_text()) for k in (0, 1, 2)}
        ctg = pd.read_csv(work / f"contigs/{s}.tsv", sep="\t", header=None, index_col=0)[1]
        ctg.index = ctg.index.str.replace("^HAP1_", "", regex=True)
        tot = ctg.sum()
        km = pd.read_csv(work / f"kmer/{s}.tsv", sep="\t").iloc[0]
        c = cts[s]
        a0 = fc[0]["Assigned"]
        rows.append(dict(
            sample=s, **rqc.parse_sample(s),
            input_read_pairs=int(st["Number of input reads"]),
            star_unique_pct=st["Uniquely mapped reads %"],
            star_multi_pct=st["% of reads mapped to multiple loci"],
            star_too_many_pct=st["% of reads mapped to too many loci"],
            star_unmapped_short_pct=st["% of reads unmapped: too short"],
            star_unmapped_other_pct=st["% of reads unmapped: other"],
            star_mismatch_pct=st["Mismatch rate per base, %"],
            fc_assigned_pairs=a0,
            fc_assigned_pct_of_input=round(100 * a0 / st["Number of input reads"], 2),
            fc_nofeature_pct=round(100 * fc[0]["Unassigned_NoFeatures"] / sum(fc[0].values()), 2),
            fc_ambiguity_pct=round(100 * fc[0]["Unassigned_Ambiguity"] / sum(fc[0].values()), 2),
            strand_s1_over_s2=round(fc[1]["Assigned"] / max(fc[2]["Assigned"], 1), 3),
            mito_contig_pct=round(100 * ctg[ctg.index.str.replace("_.*", "", regex=True).isin(mito_ctg)].sum() / tot, 3),
            unplaced_contig_pct=round(100 * ctg[~ctg.index.str.startswith("Teff1H")].sum() / tot, 3),
            rrna_kmer_per_1e4=round(1e4 * km["rrna_kmer_reads"] / km["reads"], 2),
            plastid_kmer_per_1e4=round(1e4 * km["plastid_kmer_reads"] / km["reads"], 2),
            genes_ge10=int((c >= 10).sum()),
            top100_gene_share_pct=round(100 * c.sort_values(ascending=False).iloc[:100].sum() / c.sum(), 2)))
    qc = pd.DataFrame(rows).set_index("sample")
    qc = qc.join(multiqc_general(mqc))
    fcell = pd.read_csv(run_ids, sep="\t").set_index("sample")[["flowcell", "lane"]]
    qc = qc.join(fcell)
    if (work / "genebody_counts.tsv").exists():
        gb, prof = genebody(work / "genebody_counts.tsv")
        qc = qc.join(gb)
        prof.to_csv(Path(out_tsv).with_name("technical_qc_genebody_profile.tsv"), sep="\t")
    else:
        print("genebody_counts.tsv not found: gene-body columns omitted")
    qc.to_csv(out_tsv, sep="\t")
    print(qc.shape)


if __name__ == "__main__":
    main(*sys.argv[1:7])
