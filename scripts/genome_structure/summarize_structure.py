#!/usr/bin/env python3
"""Collect gap, telomere, centromeric-satellite and LAI results per chromosome.

Input layout (pulled from pronghorn genome_structure_20261003/):
  <base>/inputs/{asm}.idmap.tsv
  <base>/struct/{asm}/gaps.tsv, tidk_TTTAGGG_w10000_telomeric_repeat_windows.tsv, trf/*.ngs
  <base>/struct_pg/{asm}/tidk_find_Poales_w100000_telomeric_repeat_windows.tsv, trf/*.ngs
  <base>/lai/{asm}/{asm}.default.LAI, {asm}.perchr.LAI, {asm}.mono{A,B}.LAI   (optional)

Pre-specified rules (fixed before inspecting per-chromosome results):
  Telomere (primary): sum of TTTAGGG + CCCTAAA copies in the tidk 10-kb windows
    overlapping the terminal 50 kb of an end >= 100 copies (>= 700 bp of repeat).
    Sensitivity: >= 30 and >= 300 copies.
  Telomere (pangenome-parallel): tidk find -c Poales -w 100000, terminal 100-kb
    window, same copy thresholds.
  Gap: any run of >= 1 N.  T2T = both ends telomere-positive AND zero gaps.
  Satellite family: TRF arrays (consensus 100-2000 bp) whose canonical 8-mer set
    is >= 50% contained in a family reference; families = single-linkage clusters
    (Jaccard >= 0.2) of the longest 155-175-bp array consensus per chromosome of
    own hap1, two largest clusters kept; references are the k-mer unions of those
    seed consensuses and are reused unchanged for hap2 and Dabbi.
  Centromeric array (putative): family intervals unioned, merged when <= 100 kb
    apart; the merged block with the most satellite bp is reported per chromosome.
"""
import argparse
import glob
import json
import os
import re
from collections import defaultdict

ASMS = ["h1", "h2", "db"]
ASM_LABEL = {"h1": "PI494237_hap1", "h2": "PI494237_hap2", "db": "Dabbi"}
K = 8
TELO_THRESH = [30, 100, 300]
TELO_PRIMARY = 100
MERGE_GAP = 100_000
CONTAIN_MIN = 0.5


def rc(s):
    return s[::-1].translate(str.maketrans("ACGTN", "TGCAN"))


def kset(seq):
    seq = seq.upper()
    s2 = seq + seq[:K - 1]  # circular: rotation-invariant
    out = set()
    for i in range(len(seq)):
        km = s2[i:i + K]
        if "N" not in km:
            out.add(min(km, rc(km)))
    return out


def chrom_key(name):
    m = re.match(r"^\w\w_(\d+)([AB])$", name)
    return (int(m.group(1)), m.group(2))


def read_idmap(base, asm):
    rows = {}
    with open(f"{base}/inputs/{asm}.idmap.tsv") as fh:
        next(fh)
        for line in fh:
            sid, orig, ln = line.rstrip("\n").split("\t")
            rows[sid] = {"original_id": orig, "length_bp": int(ln)}
    return rows


def read_gaps(path):
    out = {}
    with open(path) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            starts = [int(x) for x in f[5].split(",")] if f[5] != "." else []
            out[f[0]] = {"n_bp": int(f[2]), "n_runs": int(f[3]), "starts": starts}
    return out


def telomere_ends(path, lengths, terminal_bp, window_bp):
    """Copies (both strands) in windows overlapping the terminal `terminal_bp` of each end."""
    res = defaultdict(lambda: {"5p": [0, 0], "3p": [0, 0]})
    with open(path) as fh:
        next(fh)
        for line in fh:
            sid, wend, fwd, rev, _ = line.rstrip("\n").split("\t")
            wend, fwd, rev = int(wend), int(fwd), int(rev)
            L = lengths[sid]
            wstart = wend - window_bp if wend % window_bp == 0 else (wend // window_bp) * window_bp
            if wstart < terminal_bp:
                res[sid]["5p"][0] += fwd
                res[sid]["5p"][1] += rev
            if wend > L - terminal_bp:
                res[sid]["3p"][0] += fwd
                res[sid]["3p"][1] += rev
    return res


def end_detail(path, lengths, gaps, window_bp=10_000, min_copies=TELO_PRIMARY, reach=500_000):
    """Per end: distance (kb) from the end to the nearest 10-kb window with >= min_copies
    within `reach`, whether its dominant strand is the expected one (5' CCCTAAA, 3' TTTAGGG),
    and the number of gaps lying between that window and the end."""
    hits = defaultdict(list)
    with open(path) as fh:
        next(fh)
        for line in fh:
            sid, wend, fwd, rev, _ = line.rstrip("\n").split("\t")
            wend, fwd, rev = int(wend), int(fwd), int(rev)
            if fwd + rev >= min_copies:
                wstart = wend - window_bp if wend % window_bp == 0 else (wend // window_bp) * window_bp
                hits[sid].append((wstart, wend, fwd, rev))
    res = {}
    for sid, L in lengths.items():
        d = {}
        h5 = [h for h in hits[sid] if h[0] < reach]
        h3 = [h for h in hits[sid] if h[1] > L - reach]
        if h5:
            w = min(h5, key=lambda h: h[0])
            d["5p"] = (round(w[0] / 1000), int(w[3] > w[2]),
                       sum(1 for g in gaps[sid]["starts"] if g < w[0]))
        else:
            d["5p"] = ("NA", "NA", "NA")
        if h3:
            w = max(h3, key=lambda h: h[1])
            d["3p"] = (round((L - w[1]) / 1000), int(w[2] > w[3]),
                       sum(1 for g in gaps[sid]["starts"] if g > w[1]))
        else:
            d["3p"] = ("NA", "NA", "NA")
        res[sid] = d
    return res


def read_trf(trf_dir):
    """Return {chrom: [(start, end, consensus_size, consensus)]} for consensus 100-2000 bp."""
    arrays = defaultdict(list)
    for f in sorted(glob.glob(f"{trf_dir}/*.ngs")):
        chrom = None
        with open(f) as fh:
            for line in fh:
                if line.startswith("@"):
                    chrom = line[1:].strip()
                    continue
                x = line.split()
                cs = int(x[4])
                if 100 <= cs <= 2000:
                    arrays[chrom].append((int(x[0]), int(x[1]), cs, x[13]))
    return arrays


def build_families(arrays):
    seeds = {}
    for chrom, arr in arrays.items():
        cand = [a for a in arr if 155 <= a[2] <= 175]
        if cand:
            seeds[chrom] = max(cand, key=lambda a: a[1] - a[0])
    names = sorted(seeds, key=chrom_key)
    ks = {n: kset(seeds[n][3]) for n in names}
    parent = {n: n for n in names}

    def find(x):
        while parent[x] != x:
            x = parent[x]
        return x
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            if len(ks[a] & ks[b]) / len(ks[a] | ks[b]) >= 0.2:
                parent[find(a)] = find(b)
    clusters = defaultdict(list)
    for n in names:
        clusters[find(n)].append(n)
    top = sorted(clusters.values(), key=len, reverse=True)[:2]
    fams = {}
    for members in top:
        sub = [chrom_key(m)[1] for m in members]
        major = max("AB", key=sub.count)
        ref = set().union(*(ks[m] for m in members))
        fams[f"Sat169_{major}"] = {"members": members, "ref": ref,
                                   "seed_consensus": {m: seeds[m][3] for m in members}}
    singletons = [n for n in names if not any(n in v["members"] for v in fams.values())]
    return fams, singletons


def union_len(ivs):
    tot, cur_s, cur_e = 0, None, None
    for s, e in sorted(ivs):
        if cur_e is None or s > cur_e + 1:
            if cur_e is not None:
                tot += cur_e - cur_s + 1
            cur_s, cur_e = s, e
        else:
            cur_e = max(cur_e, e)
    if cur_e is not None:
        tot += cur_e - cur_s + 1
    return tot


def centromere_blocks(arr, fams):
    """Classify arrays to families; return per-family bp and the best merged block."""
    fam_ivs = defaultdict(list)
    for s, e, cs, seq in arr:
        k = kset(seq)
        if not k:
            continue
        best, bestc = None, 0.0
        for fname, f in fams.items():
            c = len(k & f["ref"]) / len(k)
            if c > bestc:
                best, bestc = fname, c
        if bestc >= CONTAIN_MIN:
            fam_ivs[best].append((s, e))
    all_ivs = sorted((s, e, f) for f, ivs in fam_ivs.items() for s, e in ivs)
    blocks = []
    for s, e, f in all_ivs:
        if blocks and s <= blocks[-1]["end"] + MERGE_GAP:
            blocks[-1]["end"] = max(blocks[-1]["end"], e)
            blocks[-1]["ivs"].append((s, e, f))
        else:
            blocks.append({"start": s, "end": e, "ivs": [(s, e, f)]})
    for b in blocks:
        b["sat_bp"] = union_len([(s, e) for s, e, _ in b["ivs"]])
        perfam = defaultdict(list)
        for s, e, f in b["ivs"]:
            perfam[f].append((s, e))
        b["fam_bp"] = {f: union_len(v) for f, v in perfam.items()}
    fam_bp = {f: union_len(v) for f, v in fam_ivs.items()}
    best = max(blocks, key=lambda b: b["sat_bp"]) if blocks else None
    return fam_bp, best, len(blocks)


def read_lai(path):
    out = {}
    if not os.path.exists(path):
        return out
    with open(path) as fh:
        for line in fh:
            f = line.split()
            if not f or f[0] == "Chr":
                continue
            try:
                out[f[0]] = {"intact": float(f[3]), "total": float(f[4]),
                             "raw_LAI": float(f[5]), "LAI": float(f[6])}
            except (ValueError, IndexError):
                continue
    return out


def _tel(copies, pos, nearest):
    if pos:
        return f"+ ({copies})"
    if nearest != "NA":
        return f"sub {nearest} kb"
    return "-"


def write_markdown(rows, path):
    """Compact per-chromosome x assembly table (same chromosome order for all assemblies)."""
    by = defaultdict(dict)
    for r in rows:
        by[chrom_key(r["chrom"])][r["assembly"]] = r
    hdr = ["Chr"]
    for a in ASMS:
        lab = ASM_LABEL[a]
        hdr += [f"{lab} Mb", "gaps", "tel 5'", "tel 3'", "cen block Mb (sat kb, family)", "LAI"]
    lines = ["| " + " | ".join(hdr) + " |", "|" + "---|" * len(hdr)]
    for key in sorted(by):
        cells = [f"{key[0]}{key[1]}"]
        for a in ASMS:
            r = by[key][ASM_LABEL[a]]
            fam = r["dominant_family"].replace("Sat169_", "")
            cen = (f"{int(r['cen_block_start'])/1e6:.2f}-{int(r['cen_block_end'])/1e6:.2f} "
                   f"({r['cen_block_sat_bp']/1000:.0f}, {fam})") if r["cen_block_start"] != "" else "none"
            lai = f"{r['LAI']:.1f}" if r["LAI"] != "" else "pending"
            cells += [f"{r['length_bp']/1e6:.2f}", str(r["gaps_n_runs"]),
                      _tel(r["telo5_copies"], r["telo5_pos"], r["telo5_nearest_kb"]),
                      _tel(r["telo3_copies"], r["telo3_pos"], r["telo3_nearest_kb"]), cen, lai]
        lines.append("| " + " | ".join(cells) + " |")
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")


def per_chrom_lai(chrom_row, genome_row):
    """LAI's windowed output scales raw_LAI by (sequence length / window), so with one
    100-Mb window per chromosome the reported values are too low. Recompute
    raw_LAI = 100 * Intact / Total and apply the genome-wide identity correction
    (genome LAI - genome raw_LAI, i.e. 2.8138 * (94 - whole-genome LTR identity))."""
    if not chrom_row or not genome_row or chrom_row["total"] == 0:
        return "", ""
    raw = 100 * chrom_row["intact"] / chrom_row["total"]
    return round(raw, 2), round(raw + genome_row["LAI"] - genome_row["raw_LAI"], 2)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    B, O = args.base, args.out
    os.makedirs(O, exist_ok=True)

    h1_arrays = read_trf(f"{B}/struct/h1/trf")
    fams, singletons = build_families(h1_arrays)
    with open(f"{O}/satellite_families.tsv", "w") as fh:
        fh.write("family\tseed_chromosome\tconsensus_len\tconsensus\n")
        for fname, f in fams.items():
            for m, seq in f["seed_consensus"].items():
                fh.write(f"{fname}\t{m}\t{len(seq)}\t{seq}\n")
    fam_names = list(fams)

    rows, telo_rows, summary = [], [], {"families": {f: fams[f]["members"] for f in fams},
                                        "family_seed_outliers_h1": singletons, "assemblies": {}}
    for asm in ASMS:
        idm = read_idmap(B, asm)
        lengths = {k: v["length_bp"] for k, v in idm.items()}
        gaps = read_gaps(f"{B}/struct/{asm}/gaps.tsv")
        tel = telomere_ends(f"{B}/struct/{asm}/tidk_TTTAGGG_w10000_telomeric_repeat_windows.tsv",
                            lengths, 50_000, 10_000)
        tel_pg = telomere_ends(f"{B}/struct_pg/{asm}/tidk_find_Poales_w100000_telomeric_repeat_windows.tsv",
                               lengths, 100_000, 100_000)
        trf = read_trf(f"{B}/struct/{asm}/trf")
        ends = end_detail(f"{B}/struct/{asm}/tidk_TTTAGGG_w10000_telomeric_repeat_windows.tsv",
                          lengths, gaps)
        trf_pg = read_trf(f"{B}/struct_pg/{asm}/trf") if os.path.isdir(f"{B}/struct_pg/{asm}/trf") else {}
        lai_chr = read_lai(f"{B}/lai/{asm}/{asm}.perchr.LAI")
        # whole-genome LAI from the standalone LAI run (standard-mode identity estimate);
        # LTR_retriever's built-in run ({asm}.default.LAI) uses quick mode and is kept as a note
        lai_def = read_lai(f"{B}/lai/{asm}/{asm}.perchr.LAI")
        lai_quick = read_lai(f"{B}/lai/{asm}/{asm}.default.LAI")
        lai_mono = {g: read_lai(f"{B}/lai/{asm}/{asm}.mono{g}.LAI") for g in "AB"}
        n_t2t = {t: 0 for t in TELO_THRESH}
        n_t2t_pg = 0
        for sid in sorted(idm, key=chrom_key):
            L = lengths[sid]
            t5, t3 = tel[sid]["5p"], tel[sid]["3p"]
            c5, c3 = sum(t5), sum(t3)
            p5, p3 = sum(tel_pg[sid]["5p"]), sum(tel_pg[sid]["3p"])
            for t in TELO_THRESH:
                telo_rows.append([ASM_LABEL[asm], sid, t, int(c5 >= t), int(c3 >= t),
                                  int(c5 >= t and c3 >= t and gaps[sid]["n_runs"] == 0)])
                if c5 >= t and c3 >= t and gaps[sid]["n_runs"] == 0:
                    n_t2t[t] += 1
            if p5 >= TELO_PRIMARY and p3 >= TELO_PRIMARY and gaps[sid]["n_runs"] == 0:
                n_t2t_pg += 1
            fam_bp, blk, nblk = centromere_blocks(trf.get(sid, []), fams)
            _, blk_pg, _ = centromere_blocks(trf_pg.get(sid, []), fams) if trf_pg else ({}, None, 0)
            dom = max(fam_bp, key=fam_bp.get) if fam_bp else "none"
            sub = chrom_key(sid)[1]
            row = {
                "assembly": ASM_LABEL[asm], "chrom": sid, "original_id": idm[sid]["original_id"],
                "length_bp": L, "gaps_n_runs": gaps[sid]["n_runs"], "gaps_n_bp": gaps[sid]["n_bp"],
                "telo5_copies": c5, "telo5_CCCTAAA": t5[1], "telo3_copies": c3, "telo3_TTTAGGG": t3[0],
                "telo5_pos": int(c5 >= TELO_PRIMARY), "telo3_pos": int(c3 >= TELO_PRIMARY),
                "T2T": int(c5 >= TELO_PRIMARY and c3 >= TELO_PRIMARY and gaps[sid]["n_runs"] == 0),
                "telo5_nearest_kb": ends[sid]["5p"][0], "telo5_orient_ok": ends[sid]["5p"][1],
                "telo5_gaps_distal": ends[sid]["5p"][2],
                "telo3_nearest_kb": ends[sid]["3p"][0], "telo3_orient_ok": ends[sid]["3p"][1],
                "telo3_gaps_distal": ends[sid]["3p"][2],
                "pg_telo5_copies_100kb": p5, "pg_telo3_copies_100kb": p3,
                "cen_block_family_bp": ";".join(f"{f}:{v}" for f, v in sorted(blk["fam_bp"].items())) if blk else "",
                "cen_block_start": blk["start"] if blk else "", "cen_block_end": blk["end"] if blk else "",
                "cen_block_span_bp": blk["end"] - blk["start"] + 1 if blk else 0,
                "cen_block_sat_bp": blk["sat_bp"] if blk else 0,
                "cen_block_mid_frac": round((blk["start"] + blk["end"]) / 2 / L, 3) if blk else "",
                "cen_n_blocks": nblk,
                "pg_cen_block_sat_bp": blk_pg["sat_bp"] if blk_pg else 0,
                "pg_cen_block_span_bp": blk_pg["end"] - blk_pg["start"] + 1 if blk_pg else 0,
                "dominant_family": dom,
                "family_matches_subgenome": int(dom.endswith("_" + sub)),
            }
            for f in fam_names:
                row[f"{f}_bp_chrom"] = fam_bp.get(f, 0)
            row["raw_LAI"], row["LAI"] = per_chrom_lai(lai_chr.get(sid), lai_def.get("whole_genome"))
            rows.append(row)
        sa = {"n_chromosomes": len(idm), "total_chrom_bp": sum(lengths.values()),
              "gap_free_chromosomes": sum(1 for s in idm if gaps[s]["n_runs"] == 0),
              "total_gaps": sum(gaps[s]["n_runs"] for s in idm),
              "telomere_ends_positive_primary": sum(r["telo5_pos"] + r["telo3_pos"] for r in rows if r["assembly"] == ASM_LABEL[asm]),
              "ends_with_telomere_within_500kb": sum((r["telo5_nearest_kb"] != "NA") + (r["telo3_nearest_kb"] != "NA") for r in rows if r["assembly"] == ASM_LABEL[asm]),
              "chroms_both_ends_telomere_primary": sum(r["telo5_pos"] * r["telo3_pos"] for r in rows if r["assembly"] == ASM_LABEL[asm]),
              "telomere_ends_positive_by_threshold": {t: sum(x[3] + x[4] for x in telo_rows if x[0] == ASM_LABEL[asm] and x[2] == t) for t in TELO_THRESH},
              "telomere_ends_positive_pangenome_params": sum(int(r["pg_telo5_copies_100kb"] >= TELO_PRIMARY) + int(r["pg_telo3_copies_100kb"] >= TELO_PRIMARY) for r in rows if r["assembly"] == ASM_LABEL[asm]),
              "T2T_by_threshold": n_t2t, "T2T_pangenome_params": n_t2t_pg,
              "chroms_dominant_family_matches_subgenome": sum(r["family_matches_subgenome"] for r in rows if r["assembly"] == ASM_LABEL[asm]),
              "LAI_whole_genome": lai_def.get("whole_genome", {}),
              "LAI_whole_genome_quick_identity": lai_quick.get("whole_genome", {}),
              "LAI_monoA": lai_mono["A"].get("whole_genome", {}),
              "LAI_monoB": lai_mono["B"].get("whole_genome", {})}
        summary["assemblies"][ASM_LABEL[asm]] = sa

    cols = list(rows[0].keys())
    with open(f"{O}/per_chromosome.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    with open(f"{O}/telomere_threshold_sensitivity.tsv", "w") as fh:
        fh.write("assembly\tchrom\tmin_copies\ttelo5_pos\ttelo3_pos\tT2T\n")
        for r in telo_rows:
            fh.write("\t".join(map(str, r)) + "\n")
    write_markdown(rows, f"{O}/per_chromosome_table.md")
    with open(f"{O}/summary.json", "w") as fh:
        json.dump(summary, fh, indent=2)
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
