#!/usr/bin/env python3
"""Term-level concordance: our conserved tef A/B x E. curvula triplet enrichment vs Pardo et al. 2020 PNAS SI GO sets.
Inputs: ../ecurv/conserved_enrich_T{2,3}_{up,down}_{all,noHarvestFlag}.csv ; pardo_GO_sets_long.tsv (flattened Datasets S2-S4).
Output: concordance_table.tsv. Our status: '+' padj<0.05, '(+)' 0.05<=padj<0.1, '.' tested n.s., 'NT' not tested (K<min)."""
import csv, os
H = os.path.dirname(os.path.abspath(__file__))
SETS = [f"T{t}_{d}_{s}" for t in (2, 3) for d in ("up", "down") for s in ("all", "noHarvestFlag")]
ours = {}
for s in SETS:
    for r in csv.DictReader(open(f"{H}/../ecurv/conserved_enrich_{s}.csv")):
        ours.setdefault(r["id"], {})[s] = (int(r["k"]), int(r["K"]), float(r["padj"]))
P = list(csv.DictReader(open(f"{H}/pardo_GO_sets_long.tsv"), delimiter="\t"))

def our_status(ids, s):
    best = None
    for i in ids:
        v = ours.get(i, {}).get(s)
        if v and (best is None or v[2] < best[2]): best = (i, *v)
    if best is None: return "NT"
    i, k, K, p = best
    tag = "+" if p < 0.05 else "(+)" if p < 0.1 else "."
    return f"{tag} {k}/{K} padj={p:.2g}"

def pardo_status(go_ids, species, cond_prefix):
    hits = [r for r in P if r["GO_ID"] in go_ids and r["species"] == species and r["condition"].startswith(cond_prefix)]
    if not hits: return "not enriched"
    return "; ".join(sorted({f"{r['direction'].upper()} {r['GO_ID']} fdr={float(r['fdr']):.1g}" for r in hits}))

# (row label, our ids, mapping type, Pardo GO ids, mapping note)
ROWS = [
 ("PPM-type phosphatase / PP2C", ["IPR001932", "GO:0016791"], "none (no phosphatase BP term in Pardo sets)", [], "Pardo GO tables are BP-only; no dephosphorylation/phosphatase term enriched in any set"),
 ("PPM/PP2C -> ABA signalling (pathway proxy)", ["IPR001932"], "approximate (pathway-level, clade A PP2C membership not verified)", ["GO:0009738", "GO:0009737", "GO:0009788", "GO:0009789", "GO:1901527"], "ABA terms are not a PP2C family test"),
 ("HSF DNA-binding domain -> heat response", ["IPR000232"], "approximate (TF family -> BP)", ["GO:0009408", "GO:0034605", "GO:0010286"], ""),
 ("HSP20 / HSP70 / HSP90 -> heat response", ["IPR002068", "IPR013126", "IPR001404"], "approximate", ["GO:0009408", "GO:0034605", "GO:0010286"], ""),
 ("WRKY domain", ["IPR003657"], "approximate (-> GO:0006355 regulation of transcription)", ["GO:0006355", "GO:0045893", "GO:0045892"], "no WRKY in Pardo Table S3 desiccation-specific TFs"),
 ("regulation of transcription, DNA-templated", ["GO:0006355"], "exact GO ID", ["GO:0006355"], ""),
 ("DNA-binding TF activity (MF)", ["GO:0003700", "GO:0043565"], "none (MF; Pardo BP only)", [], ""),
 ("NAC domain", ["IPR003441"], "family in Pardo Table S3 (desiccation-specific orthogroups OG0000004, OG0001862)", [], "Table S3 is a list, not an enrichment"),
 ("bZIP", ["IPR004827"], "family in Pardo Table S3 (HY5, bZIP23)", [], ""),
 ("AP2/ERF", ["IPR001471"], "family in Pardo Table S3 (DEAR3/ERF, PLT2/ANT)", [], ""),
 ("Myb domain", ["IPR017930"], "family in Pardo Table S3 (Myb/SANT-like OG0002549)", [], ""),
 ("GATA / Dof / CCCH zinc fingers", ["IPR000679", "IPR003851", "IPR000571"], "family in Pardo Table S3", [], ""),
 ("photosynthesis", ["GO:0015979"], "exact GO ID", ["GO:0015979"], ""),
 ("PSII (GO:0009523 CC, OEC GO:0009654, PsbP IPR002683)", ["GO:0009523", "GO:0009654", "IPR002683"], "approximate (CC/domain -> PSII BP terms)", ["GO:0010207", "GO:0010206", "GO:0042549", "GO:0010270", "GO:0009773"], ""),
 ("Chlorophyll A-B binding (LHC; includes ELIP)", ["IPR022796"], "approximate (LHC+ELIP share domain)", ["GO:0009768", "GO:0009769"], "Pardo ELIPs: 23/27 E. nindensis ELIPs up in desiccation/rehydration (SI Fig. S11) - gene-family, not GO"),
 ("transmembrane transport", ["GO:0055085"], "exact GO ID", ["GO:0055085"], ""),
 ("carbohydrate metabolic process", ["GO:0005975"], "exact GO ID", ["GO:0005975"], "direction differs"),
 ("LEA_2 subgroup", ["IPR004864"], "approximate (Pardo used 8 PFAM LEA subfamilies; LEA5/LEA6 desiccation-specific)", ["GO:0009269"], "GO:0009269 response to desiccation as BP proxy"),
 ("Cytochrome P450 / monooxygenase / heme / iron binding (MF)", ["IPR001128", "GO:0004497", "GO:0020037", "GO:0005506"], "none", [], ""),
 ("UspA", ["IPR006016"], "none", [], ""),
 ("Hydrophobic seed protein / LTP (seed-related proxy)", ["IPR027923", "IPR016140"], "approximate (-> seed-related GO)", ["GO:0009793"], "Pardo seed-related set is orthogroup-based"),
]
out = open(f"{H}/concordance_table.tsv", "w", newline="")
w = csv.writer(out, delimiter="\t")
w.writerow(["term_family", "our_ids", "mapping", *SETS, "Pardo_GO_ids", "Pardo_Etef_drought(D1+D2 pooled)", "Pardo_Enin_drought+desiccation(D1-D3 pooled)", "Pardo_Enin_rehydration", "note"])
for lab, ids, mp, gos, note in ROWS:
    w.writerow([lab, ",".join(ids), mp, *[our_status(ids, s) for s in SETS], ",".join(gos) or "-",
                pardo_status(gos, "E_tef", "drought") if gos else "n/a",
                pardo_status(gos, "E_nindensis", "drought") if gos else "n/a",
                pardo_status(gos, "E_nindensis", "rehyd") if gos else "n/a", note])
out.close()
print(open(f"{H}/concordance_table.tsv").read())
