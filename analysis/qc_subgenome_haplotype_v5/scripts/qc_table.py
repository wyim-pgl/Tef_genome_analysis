#!/usr/bin/env python3
"""QC per subgenome (A/B) x haplotype (hap1 v2, hap2 v2.2) from existing files.

Run from the repository root:
    python3 analysis/qc_subgenome_haplotype_v5/scripts/qc_table.py

Inputs (repository paths; sha256 recorded in the README):
  per-chromosome structure table  analysis/assembly_freeze/v2_2/structure/per_chromosome.tsv
  hap1 AGP                        analysis/assembly_v2/hap1/PI494237_hap1.v2.agp
  hap2 AGP                        analysis/assembly_freeze/v2_2/hap2/PI494237_hap2.v2_2.agp
  BUSCO genome-mode full tables   analysis/genome_busco_v2/collected/own_hap1_v2_full/run_poales_odb10/full_table.tsv
                                  analysis/genome_busco_v2/hap2_v2_2/own_hap2_v2_2_full/run_poales_odb10/full_table.tsv
  LAI (-mono A/B, existing)       analysis/assembly_freeze/v2_2/structure/summary.json
  Merqury (per subgenome)         results/merqury_by_subgenome.tsv if present (pronghorn job output)

BUSCO definitions per subgenome (only the 10 chromosomes of that subgenome; unplaced contigs ignored):
  n = number of Complete/Duplicated full_table rows of a BUSCO located on that subgenome's chromosomes.
  S = n == 1; D = n >= 2; F = n == 0 and >= 1 Fragmented row on that subgenome; M = otherwise.
  BUSCO reports Fragmented rows only for BUSCOs that are not Complete anywhere in the haplotype, so a
  BUSCO that is complete on A and only fragmentary on B counts as Missing for B (documented limitation).
Haplotype-level counts are recomputed from the same tables (one status per BUSCO id) and checked against
the short summary (hap1: C 98.9 / S 6.1 / D 92.7 / F 0.1 / M 1.0, n = 4,896).
"""
import json
import os
import re
import sys
from collections import defaultdict

import pandas as pd

ROOT = os.getcwd()
OUT = "analysis/qc_subgenome_haplotype_v5/results"
PER_CHROM = "analysis/assembly_freeze/v2_2/structure/per_chromosome.tsv"
SUMMARY = "analysis/assembly_freeze/v2_2/structure/summary.json"
AGP = {"hap1": "analysis/assembly_v2/hap1/PI494237_hap1.v2.agp",
       "hap2": "analysis/assembly_freeze/v2_2/hap2/PI494237_hap2.v2_2.agp"}
BUSCO = {"hap1": "analysis/genome_busco_v2/collected/own_hap1_v2_full/run_poales_odb10/full_table.tsv",
         "hap2": "analysis/genome_busco_v2/hap2_v2_2/own_hap2_v2_2_full/run_poales_odb10/full_table.tsv"}
ASM = {"hap1": "PI494237_hap1", "hap2": "PI494237_hap2"}
CHR_PREFIX = {"hap1": "Teff1H", "hap2": "Teff2H"}   # AGP / FASTA / BUSCO seqids
MERQURY = f"{OUT}/merqury_by_subgenome.tsv"
# Dabbi (Salk_teff_dabbi_3.0, GCA_024500355.1): same structure caller / LAI run as hap1 v2 in
# analysis/genome_structure_v2 (v2 reruns); BUSCO genome mode from genome_publication.
DB_PER_CHROM = "analysis/genome_structure_v2/per_chromosome.tsv"
DB_SUMMARY = "analysis/genome_structure_v2/summary.json"
DB_BUSCO = "analysis/genome_publication/genome_busco/collected/Dabbi_full/run_poales_odb10/full_table.tsv"
DB_SEGMENTS = f"{OUT}/dabbi/db.n_segments.tsv"   # scripts/n_segments.py on the db.fa used by the LAI run
DB_MERQURY_NA = ("NA: no raw reads deposited for Salk_teff_dabbi_3.0 (BioProject PRJNA841677, BioSample "
                 "SAMN28611010; ENA/SRA checked 2026-11-23); own PI-494237 HiFi k-mers would score genotype "
                 "difference, not assembly accuracy")
N_BUSCO = 4896


def subgenome_of(seqid, hap):
    if hap == "dabbi":   # Salk_teff_dabbi_3.0 chromosome names 1A..10B; JAMPTX* scaffolds unplaced
        return seqid[-1] if re.fullmatch(r"\d+[AB]", seqid) else None
    p = CHR_PREFIX[hap]
    if seqid.startswith(p) and seqid[-1] in "AB":
        return seqid[-1]
    return None


def n50(lengths):
    s = sorted(lengths, reverse=True)
    half, acc = sum(s) / 2, 0
    for x in s:
        acc += x
        if acc >= half:
            return x
    return 0


def agp_stats(path, hap):
    """W components and gap-delimited segments per subgenome (chromosomes only)."""
    comps = defaultdict(list)
    segs = defaultdict(list)
    cur = {}
    with open(path) as fh:
        rows = [l.rstrip("\n").split("\t") for l in fh if l.strip() and not l.startswith("#")]
    for f in rows:
        obj = f[0]
        g = subgenome_of(obj, hap)
        if g is None:
            continue
        if f[4] in ("N", "U"):
            if cur.get(obj):
                segs[g].append(cur[obj])
            cur[obj] = 0
        else:
            ln = int(f[2]) - int(f[1]) + 1
            comps[g].append(ln)
            cur[obj] = cur.get(obj, 0) + ln
    for obj, v in cur.items():
        if v:
            segs[subgenome_of(obj, hap)].append(v)
    return comps, segs


def busco_tables(path, hap):
    rows = defaultdict(list)   # id -> [(status, seqid)]
    with open(path) as fh:
        for l in fh:
            if l.startswith("#"):
                continue
            f = l.rstrip("\n").split("\t")
            rows[f[0]].append((f[1], f[2] if len(f) > 2 else ""))
    assert len(rows) == N_BUSCO, (path, len(rows))
    # haplotype level: one status per id
    hap_counts = {"S": 0, "D": 0, "F": 0, "M": 0}
    code = {"Complete": "S", "Duplicated": "D", "Fragmented": "F", "Missing": "M"}
    for bid, r in rows.items():
        sts = {s for s, _ in r}
        assert len(sts) == 1, (bid, sts)
        hap_counts[code[sts.pop()]] += 1
    sub = {}
    for g in ("A", "B"):
        c = {"S": 0, "D": 0, "F": 0, "M": 0}
        for bid, r in rows.items():
            n = sum(1 for s, q in r if s in ("Complete", "Duplicated") and subgenome_of(q, hap) == g)
            nf = sum(1 for s, q in r if s == "Fragmented" and subgenome_of(q, hap) == g)
            c["S" if n == 1 else "D" if n >= 2 else "F" if nf else "M"] += 1
        sub[g] = c
    # chromosomes only, A or B pooled: copies anywhere on the 20 chromosomes
    c = {"S": 0, "D": 0, "F": 0, "M": 0}
    for bid, r in rows.items():
        n = sum(1 for s, q in r if s in ("Complete", "Duplicated") and subgenome_of(q, hap))
        nf = sum(1 for s, q in r if s == "Fragmented" and subgenome_of(q, hap))
        c["S" if n == 1 else "D" if n >= 2 else "F" if nf else "M"] += 1
    sub["AB_chromosomes"] = c
    return hap_counts, sub


def pct(x):
    return round(100 * x / N_BUSCO, 1)


def main():
    pc = pd.read_csv(PER_CHROM, sep="\t")
    pc["subgenome"] = pc["chrom"].str[-1]
    summ = json.load(open(SUMMARY))["assemblies"]
    merq = pd.read_csv(MERQURY, sep="\t") if os.path.exists(MERQURY) else None
    out, hap_rows = [], []
    for hap in ("hap1", "hap2"):
        d = pc[pc["assembly"] == ASM[hap]]
        assert len(d) == 20, (hap, len(d))
        comps, segs = agp_stats(AGP[hap], hap)
        hap_busco, sub_busco = busco_tables(BUSCO[hap], hap)
        hap_rows.append({"haplotype": hap, "scope": "whole assembly (BUSCO short summary scope)",
                         **{f"BUSCO_{k}_n": v for k, v in hap_busco.items()},
                         "BUSCO_C_pct": pct(hap_busco["S"] + hap_busco["D"]),
                         **{f"BUSCO_{k}_pct": pct(v) for k, v in hap_busco.items()}})
        b = sub_busco["AB_chromosomes"]
        hap_rows.append({"haplotype": hap, "scope": "20 chromosomes only (A+B pooled)",
                         **{f"BUSCO_{k}_n": v for k, v in b.items()},
                         "BUSCO_C_pct": pct(b["S"] + b["D"]),
                         **{f"BUSCO_{k}_pct": pct(v) for k, v in b.items()}})
        for g in ("A", "B"):
            s = d[d["subgenome"] == g]
            assert len(s) == 10
            bb = sub_busco[g]
            lai = summ[ASM[hap]][f"LAI_mono{g}"]
            row = {"haplotype": hap, "subgenome": g, "n_chromosomes": len(s),
                   "total_length_bp": int(s["length_bp"].sum()),
                   "gap_runs_n": int(s["gaps_n_runs"].sum()),
                   "gap_bp": int(s["gaps_n_bp"].sum()),
                   "telomere_ends_positive_primary": int(s["telo5_pos"].sum() + s["telo3_pos"].sum()),
                   "telomere_ends_possible": 2 * len(s),
                   "chromosomes_both_ends_telomere": int(((s["telo5_pos"] == 1) & (s["telo3_pos"] == 1)).sum()),
                   "agp_W_components_n": len(comps[g]), "agp_W_component_N50_bp": n50(comps[g]),
                   "gap_delimited_segments_n": len(segs[g]), "gap_delimited_segment_N50_bp": n50(segs[g]),
                   **{f"BUSCO_{k}_n": v for k, v in bb.items()},
                   "BUSCO_C_pct": pct(bb["S"] + bb["D"]),
                   **{f"BUSCO_{k}_pct": pct(v) for k, v in bb.items()},
                   "LAI_mono": lai["LAI"], "LAI_mono_raw": lai["raw_LAI"]}
            assert sum(segs[g]) + row["gap_bp"] == row["total_length_bp"], (hap, g)
            if merq is not None:
                m = merq[(merq["haplotype"] == hap) & (merq["subgenome"] == g)]
                if len(m) == 1:
                    for col in ("QV", "kmer_completeness_pct"):
                        row[f"merqury_{col}"] = float(m.iloc[0][col])
            out.append(row)
        # whole-haplotype consistency with summary.json
        a = summ[ASM[hap]]
        assert int(d["length_bp"].sum()) == a["total_chrom_bp"]
        assert int(d["gaps_n_runs"].sum()) == a["total_gaps"]
        assert int(d["telo5_pos"].sum() + d["telo3_pos"].sum()) == a["telomere_ends_positive_primary"]
    # Dabbi
    dpc = pd.read_csv(DB_PER_CHROM, sep="\t")
    dpc = dpc[dpc["assembly"] == "Dabbi"].copy()
    assert len(dpc) == 20
    dpc["subgenome"] = dpc["chrom"].str[-1]
    dsum = json.load(open(DB_SUMMARY))["assemblies"]["Dabbi"]
    seg = pd.read_csv(DB_SEGMENTS, sep="\t", header=None, names=["seqid", "length", "n_runs", "n_bp", "segs"])
    seg["subgenome"] = seg["seqid"].str[-1]
    db_busco, db_sub = busco_tables(DB_BUSCO, "dabbi")
    hap_rows.append({"haplotype": "dabbi", "scope": "whole assembly (BUSCO short summary scope)",
                     **{f"BUSCO_{k}_n": v for k, v in db_busco.items()},
                     "BUSCO_C_pct": pct(db_busco["S"] + db_busco["D"]),
                     **{f"BUSCO_{k}_pct": pct(v) for k, v in db_busco.items()}})
    b = db_sub["AB_chromosomes"]
    hap_rows.append({"haplotype": "dabbi", "scope": "20 chromosomes only (A+B pooled)",
                     **{f"BUSCO_{k}_n": v for k, v in b.items()},
                     "BUSCO_C_pct": pct(b["S"] + b["D"]),
                     **{f"BUSCO_{k}_pct": pct(v) for k, v in b.items()}})
    for g in ("A", "B"):
        s = dpc[dpc["subgenome"] == g]
        sg = seg[seg["subgenome"] == g]
        assert len(s) == 10 and len(sg) == 10
        segs = [int(x) for v in sg["segs"] for x in v.split(",")]
        assert int(sg["n_runs"].sum()) == int(s["gaps_n_runs"].sum())
        assert int(sg["length"].sum()) == int(s["length_bp"].sum())
        bb = db_sub[g]
        lai = dsum[f"LAI_mono{g}"]
        out.append({"haplotype": "dabbi", "subgenome": g, "n_chromosomes": len(s),
                    "total_length_bp": int(s["length_bp"].sum()),
                    "gap_runs_n": int(s["gaps_n_runs"].sum()),
                    "gap_bp": int(s["gaps_n_bp"].sum()),
                    "telomere_ends_positive_primary": int(s["telo5_pos"].sum() + s["telo3_pos"].sum()),
                    "telomere_ends_possible": 2 * len(s),
                    "chromosomes_both_ends_telomere": int(((s["telo5_pos"] == 1) & (s["telo3_pos"] == 1)).sum()),
                    "agp_W_components_n": None, "agp_W_component_N50_bp": None,
                    "gap_delimited_segments_n": len(segs), "gap_delimited_segment_N50_bp": n50(segs),
                    **{f"BUSCO_{k}_n": v for k, v in bb.items()},
                    "BUSCO_C_pct": pct(bb["S"] + bb["D"]),
                    **{f"BUSCO_{k}_pct": pct(v) for k, v in bb.items()},
                    "LAI_mono": lai["LAI"], "LAI_mono_raw": lai["raw_LAI"],
                    "merqury_QV": None, "merqury_kmer_completeness_pct": None,
                    "merqury_note": DB_MERQURY_NA})
    assert int(dpc["gaps_n_runs"].sum()) == dsum["total_gaps"] == 667
    assert int(dpc["telo5_pos"].sum() + dpc["telo3_pos"].sum()) == dsum["telomere_ends_positive_primary"]
    for r in out:
        if r["haplotype"] != "dabbi":
            r["merqury_note"] = ("Merqury 88f37c0, own HiFi k=21 db; completeness = share of all solid read "
                                 "k-mers (both subgenomes and haplotypes) found in this chromosome set")
    pd.DataFrame(out).to_csv(f"{OUT}/qc_by_subgenome_haplotype.tsv", sep="\t", index=False)
    pd.DataFrame(hap_rows).to_csv(f"{OUT}/busco_haplotype_level.tsv", sep="\t", index=False)
    print(pd.DataFrame(out).T.to_string())
    print(pd.DataFrame(hap_rows).T.to_string())


if __name__ == "__main__":
    sys.exit(main())
