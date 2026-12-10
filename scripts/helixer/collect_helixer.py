#!/usr/bin/env python3
"""Render Markdown result tables from collected Helixer outputs (run locally after copying results).

Expects, under --dir (default analysis/helixer/collected):
  own_hap1_full.summary.json, Dabbi_full.summary.json   (helixer_postprocess.py)
  own_hap1_full.busco.txt, Dabbi_full.busco.txt          (BUSCO short_summary)
  compare_summary.json, gffcmp_exon.stats, gffcmp_cds.stats (own_hap1_full/compare)
Prints Markdown to stdout; paste into analysis/helixer/README.md.
"""
import argparse
import json
import re
from pathlib import Path

PANGENOME = {"Dabbi_full": 72911}  # pangenome Table 1, Helixer v0.3.6 on Dabbi (genes after TE filter)


def busco_line(p):
    if not p.exists():
        return "pending"
    m = re.search(r"C:[^\n]+", p.read_text())
    return m.group(0).strip() if m else "unparsed"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default="analysis/helixer/collected")
    d = Path(ap.parse_args().dir)
    print("| assembly | Helixer genes (all) | CDS >=80% TE | kept | A | B | unplaced | BUSCO poales_odb10 (kept) | pangenome Helixer |")
    print("|---|---|---|---|---|---|---|---|---|")
    chrom_tables = {}
    for name in ("own_hap1_full", "Dabbi_full"):
        p = d / f"{name}.summary.json"
        if not p.exists():
            print(f"| {name} | pending | | | | | | | |")
            continue
        s = json.loads(p.read_text())
        k = s["by_subgenome_kept"]
        print(f"| {name} | {s['genes_total']:,} | {s['genes_te_ge_thr']:,} | {s['genes_kept']:,} | "
              f"{k.get('A', 0):,} | {k.get('B', 0):,} | {k.get('unplaced', 0):,} | "
              f"{busco_line(d / f'{name}.busco.txt')} | {PANGENOME.get(name, 'mean 73,402')} |")
        chrom_tables[name] = (s["by_chrom_all"], s["by_chrom_kept"])
    for name, (allc, kept) in chrom_tables.items():
        print(f"\n**{name} per chromosome (all / kept)**\n")
        print("| chr | A all | A kept | B all | B kept |")
        print("|---|---|---|---|---|")
        for n in range(1, 11):
            a, b = f"{n}A", f"{n}B"
            print(f"| {n} | {allc.get(a, 0):,} | {kept.get(a, 0):,} | {allc.get(b, 0):,} | {kept.get(b, 0):,} |")
    c = d / "compare_summary.json"
    if c.exists():
        s = json.loads(c.read_text())
        print("\n**GETA hap1 vs Helixer (TE-filtered)**\n")
        print("```\n" + json.dumps({k: s[k] for k in ("gene_level", "helixer_genes_without_geta_partner",
                                                     "baseline", "busco_geta_complete_genes",
                                                     "busco_genes_with_helixer_partner",
                                                     "busco_genes_cds_chain_exact")}, indent=1) + "\n```")
        print("\n**Flagged hap1 transcripts / genes**\n")
        print("```\n" + json.dumps({k: s[k] for k in ("flagged_hap1_transcripts", "flagged_hap1_genes",
                                                     "flagged_transcript_class",
                                                     "flagged_transcript_class_unfiltered",
                                                     "flagged_gene_class",
                                                     "flagged_transcript_class_by_flag")}, indent=1) + "\n```")
    for f in ("gffcmp_exon.stats", "gffcmp_cds.stats"):
        p = d / f
        if p.exists():
            lines = [l for l in p.read_text().splitlines() if re.search(r"level:|Matching|Missed|Novel", l)]
            print(f"\n`{f}`\n```\n" + "\n".join(lines) + "\n```")


if __name__ == "__main__":
    main()
