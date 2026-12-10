#!/usr/bin/env python3
"""Summarise collected assembly_v2 results into analysis/assembly_v2/.

Usage: summarize_v2.py <collected_dir> <out_dir>
<collected_dir>/hap{1,2}/ holds: *.validation.json, *.crosswalk.tsv, *.names.tsv, gene_changes.tsv,
check/{cds_identity,gffread_identity}.json, lift/*.failed, gtf_genes.tsv (gene_id per GTF, v1/v2/removed)."""
import json
import sys
from bisect import bisect_right
from collections import Counter, defaultdict
from pathlib import Path


def tsv(path):
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        return [dict(zip(hdr, l.rstrip("\n").split("\t"))) for l in fh if l.strip()]


def part_index(cw):
    idx = defaultdict(list)
    for r in cw:
        if r["kind"] == "W":
            idx[r["v1_seq"]].append((int(r["v1_start"]), int(r["v1_end"]), r))
    for v in idx.values():
        v.sort(key=lambda t: t[0])
    return {k: ([t[0] for t in v], v) for k, v in idx.items()}


def actions_for(idx, seq, s, e):
    """Set of crosswalk actions of the W parts overlapped by [s, e]."""
    if seq not in idx:
        return set()
    starts, v = idx[seq]
    i = max(bisect_right(starts, s) - 1, 0)
    out = set()
    while i < len(v) and v[i][0] <= e:
        if v[i][1] >= s:
            out.add(v[i][2]["action"] if v[i][2]["action"] != "none" else v[i][2]["status"])
        i += 1
    return out


def main():
    src, out = Path(sys.argv[1]), Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    summary = {}
    changed_rows = []
    for hap in (1, 2):
        d = src / f"hap{hap}"
        P = f"PI494237_hap{hap}.v2"
        val = json.load(open(d / f"{P}.validation.json"))
        cds = json.load(open(d / "check/cds_identity.json"))
        gfr = json.load(open(d / "check/gffread_identity.json"))
        cw = tsv(d / f"{P}.crosswalk.tsv")
        idx = part_index(cw)
        genes = tsv(d / "gene_changes.tsv")
        by_action = Counter()
        for g in genes:
            acts = actions_for(idx, g["v1_seq"], int(g["v1_start"]), int(g["v1_end"]))
            g["v1_piece_action"] = ",".join(sorted(acts))
            key = "|".join(sorted(a for a in acts if a not in ("kept", "shifted"))) or "unmoved_piece"
            by_action[key] += 1
            if g["change"] != "unchanged":
                changed_rows.append(dict(hap=hap, **g))
        bases = Counter()
        for r in cw:
            bases[f"{r['kind']}:{r['status']}:{r['action']}"] += int(r["length"])
        failed = {}
        for f in sorted((d / "lift").glob("*.failed")):
            failed[f.name] = sum(1 for _ in open(f))
        gtf = tsv(d / "gtf_genes.tsv")
        gtf_cnt = Counter(r["where"] for r in gtf)
        summary[f"hap{hap}"] = dict(
            validation_pass=val["pass"], v1_bases=val["v1_bases"], accounted_bases=val["accounted_bases"],
            bases_by_kind_status_action=dict(sorted(bases.items())),
            v1_records=val["v1_records"], v2_records=val["v2_records"], removed_records=val["removed_records"],
            v1_chromosomes=val["v1_chromosomes"], v2_chromosomes=val["v2_chromosomes"],
            v1_bp=val["v1_bp"], v2_bp=val["v2_bp"], removed_bp=val["removed_bp"],
            gaps_chrom_v1=val["v1_gaps_chrom"], gaps_chrom_v2=val["v2_gaps_chrom"],
            v2_agp_gaps=val["v2_agp_U_gaps"], new_gaps=val["new_gaps"], masked_N_runs=val["v2_masked_N_runs"],
            new_unplaced=val["new_unplaced"], chrom_lengths=val["chrom_lengths"], sha256=val["sha256"],
            cds_check=dict((k, v if not isinstance(v, list) else len(v)) for k, v in cds.items()),
            withheld_split_models=cds["withheld_split_models"],
            gffread_check=dict(pass_=gfr["pass"], cds_identical=gfr["cds"]["identical"], cds_v1=gfr["cds"]["v1"],
                               pep_identical=gfr["pep"]["identical"], pep_v1=gfr["pep"]["v1"],
                               withheld=gfr.get("withheld_transcripts", [])),
            gene_change_classes=dict(Counter(g["change"] for g in genes)),
            gene_class_moves=dict(Counter(g["class_change"] for g in genes if g["class_change"])),
            genes_by_piece_action=dict(by_action),
            lift_failed_lines=failed,
            rna_gtf_genes=dict(gtf_cnt),
        )
    json.dump(summary, open(out / "summary.json", "w"), indent=1)
    cols = ["hap", "gene_id", "v1_seq", "v1_start", "v1_end", "v1_strand", "v2_file", "v2_seq", "v2_start",
            "v2_end", "v2_strand", "change", "v1_class", "v2_class", "class_change", "v1_piece_action"]
    with open(out / "genes_changed.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in changed_rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    print(json.dumps({h: {k: summary[h][k] for k in ("validation_pass", "gene_change_classes",
                                                     "genes_by_piece_action", "rna_gtf_genes")}
                      for h in summary}, indent=1))


if __name__ == "__main__":
    main()
