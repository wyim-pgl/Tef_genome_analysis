#!/usr/bin/env python3
"""hap1 <-> hap2 gene-content reconciliation on the final assembly (hap1 v2 + hap2 v2.2).

Subcommands
  align-stats <wd> <dir>          per-chromosome aligned/unaligned bp + paftools call stats
  prep <wd> <dir>                 per-gene alignment coverage + liftover; writes miniprot candidates
  final <wd> <dir>                classify genes after miniprot
  defA <wd>                       v1 "no hap2 hit" definition on the final gene universe
dir = h1 (hap1 genes vs hap2) or h2 (hap2 genes vs hap1).
Inputs are read from <wd>/inputs (symlinks made by run_hap_pav.sbatch). Read-only on assemblies.
"""
import sys, os, re, json, collections, bisect

MINLEN, MINQ = 10000, 5          # same as paftools call -l / -q defaults
SEG3B = ("Teff1H3B", 7789564 - 1, 11305756)   # 0-based half-open; dips/README.md
COVPRES = 0.9                     # CDS fraction aligned to call "allelic sequence present"
MP_ID, MP_COV = 0.97, 0.8         # miniprot allelic rescue thresholds
WIN = 1_000_000                   # allelic window padding around flanking lifted genes
LOCAL = 50_000                    # unaligned run <= LOCAL inside aligned sequence = local PAV


def other(c):
    return c.replace("Teff1", "@").replace("Teff2", "Teff1").replace("@", "Teff2")


def merge(iv):
    iv = sorted(iv); out = []
    for s, e in iv:
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def subtract(a, b):
    """a, b merged lists; return a minus b."""
    out = []; j = 0
    for s, e in a:
        cur = s
        while j < len(b) and b[j][1] <= cur:
            j += 1
        k = j
        while k < len(b) and b[k][0] < e:
            if b[k][0] > cur:
                out.append([cur, b[k][0]])
            cur = max(cur, b[k][1])
            k += 1
        if cur < e:
            out.append([cur, e])
    return out


def total(iv):
    return sum(e - s for s, e in iv)


def intersect(a, b):
    out = []; i = j = 0
    while i < len(a) and j < len(b):
        s = max(a[i][0], b[j][0]); e = min(a[i][1], b[j][1])
        if s < e:
            out.append([s, e])
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return out


def read_paf(path):
    """Primary alignments >= MINLEN, mapq >= MINQ. Returns list of dicts with M blocks."""
    alns = []
    with open(path) as f:
        for ln in f:
            p = ln.rstrip("\n").split("\t")
            qn, ql, qs, qe, st, tn, tl, ts, te, nm, bl, mq = p[:12]
            tags = dict((x[:2], x[5:]) for x in p[12:])
            if tags.get("tp") != "P" or int(bl) < MINLEN or int(mq) < MINQ:
                continue
            qs, qe, ts, te = int(qs), int(qe), int(ts), int(te)
            blocks = []  # (tstart, tend, qpos_at_tstart) ; q increasing if +, decreasing if -
            t = ts; q = qs if st == "+" else qe
            for op, seq in re.findall(r"([=*+\-~:])([A-Za-z0-9]+)", tags["cs"]):
                if op == "=":
                    n = len(seq)
                elif op == ":":
                    n = int(seq)
                elif op == "*":
                    n = 1
                elif op == "+":
                    q += len(seq) if st == "+" else -len(seq); continue
                elif op == "-":
                    t += len(seq); continue
                else:
                    raise ValueError("unexpected cs op " + op)
                blocks.append([t, t + n, q, q])
                t += n; q += n if st == "+" else -n
            # collapse contiguous blocks
            mb = []
            for b in blocks:
                if mb and mb[-1][1] == b[0] and ((st == "+" and mb[-1][2] + (mb[-1][1] - mb[-1][0]) == b[2]) or (st == "-" and mb[-1][2] - (mb[-1][1] - mb[-1][0]) == b[2])):
                    mb[-1][1] = b[1]
                else:
                    mb.append([b[0], b[1], b[2]])
            alns.append(dict(q=qn, t=tn, ts=ts, te=te, qs=qs, qe=qe, st=st, mq=int(mq), blocks=mb))
    return alns


def t2q(a, pos):
    for s, e, q in a["blocks"]:
        if s <= pos < e:
            return q + (pos - s) if a["st"] == "+" else q - (pos - s) - 1
    return None


def load_bed(path):
    g = {}
    with open(path) as f:
        for ln in f:
            c, s, e, n = ln.split("\t")[:4]
            g[n] = (c, int(s), int(e))
    return g


def load_cds(gff, genes):
    cds = collections.defaultdict(list)
    with open(gff) as f:
        for ln in f:
            if ln.startswith("#"):
                continue
            p = ln.rstrip("\n").split("\t")
            if len(p) < 9 or p[2] != "CDS":
                continue
            m = re.search(r"Parent=([^;]+)", p[8])
            par = m.group(1)
            if not par.endswith(".t1"):
                continue
            gid = par[:-3]
            if gid in genes:
                cds[gid].append([int(p[3]) - 1, int(p[4])])
    return {k: merge(v) for k, v in cds.items()}


def fasta_lengths_and_N(path, wanted):
    lens, ns = {}, {}
    name = None; buf = []
    def flush():
        if name in wanted:
            s = "".join(buf)
            lens[name] = len(s)
            ns[name] = [[m.start(), m.end()] for m in re.finditer(r"[Nn]+", s)]
    with open(path) as f:
        for ln in f:
            if ln.startswith(">"):
                if name is not None:
                    flush()
                name = ln[1:].split()[0]; buf = []
            else:
                buf.append(ln.strip())
    if name is not None:
        flush()
    return lens, ns


def cfg(wd, d):
    I = os.path.join(wd, "inputs")
    me, ot = ("1", "2") if d == "h1" else ("2", "1")
    return dict(
        fa=f"{I}/hap{me}.fa", ofa=f"{I}/hap{ot}.fa", bed=f"{I}/hap{me}.bed", obed=f"{I}/hap{ot}.bed",
        gff=f"{I}/hap{me}.gff3", idmap=f"{I}/h{me}.idmap.tsv", trf=f"{I}/trf_h{me}", rm=f"{I}/h{me}.fa.out",
        busco=f"{I}/busco_h{me}.tsv", me=me, out=os.path.join(wd, d))


def chroms(lensfile_fa):
    out = []
    with open(lensfile_fa + ".fai") as f:
        for ln in f:
            n = ln.split("\t")[0]
            if re.match(r"Teff[12]H\d+[AB]$", n):
                out.append(n)
    return out


def repeat_tracks(c, idmap_path, trf_dir, rm_path, chroms_):
    idmap = {}
    with open(idmap_path) as f:
        next(f)
        for ln in f:
            s, o, L = ln.split("\t")
            idmap[s] = (re.sub(r"^HAP[12]_", "", o), int(L))
    rev = {v[0]: k for k, v in idmap.items()}
    trf = collections.defaultdict(list)
    for c_ in chroms_:
        p = f"{trf_dir}/{rev[c_]}.ngs"
        with open(p) as f:
            for ln in f:
                if ln.startswith("@"):
                    continue
                x = ln.split()
                trf[c_].append([int(x[0]) - 1, int(x[1])])
    rm = collections.defaultdict(list)
    with open(rm_path) as f:
        for i, ln in enumerate(f):
            x = ln.split()
            if i < 3 or len(x) < 11:
                continue
            if x[4] in idmap:
                rm[idmap[x[4]][0]].append([int(x[5]) - 1, int(x[6])])
    return idmap, {k: merge(v) for k, v in trf.items()}, {k: merge(v) for k, v in rm.items()}


def align_stats(wd, d):
    C = cfg(wd, d); os.makedirs(C["out"], exist_ok=True)
    chs = chroms(C["fa"])
    lens, ns = fasta_lengths_and_N(C["fa"], set(chs))
    idmap, trf, rm = repeat_tracks(None, C["idmap"], C["trf"], C["rm"], chs)
    for c in chs:
        assert idmap_len_ok(idmap, c, lens[c]), f"idmap length mismatch {c}"
    rows = []; unal_all = {}
    for c in chs:
        alns = read_paf(f"{wd}/aln/{d}_{c}.paf")
        cov = merge([[a["ts"], a["te"]] for a in alns if a["q"] == other(c)])
        un = subtract([[0, lens[c]]], cov)
        unal_all[c] = un
        rest = un
        cat = collections.OrderedDict()
        cat["N_gap"] = intersect(rest, merge(ns[c])); rest = subtract(rest, cat["N_gap"])
        seg = [[SEG3B[1], SEG3B[2]]] if c == SEG3B[0] else []
        cat["3B_segment"] = intersect(rest, seg); rest = subtract(rest, cat["3B_segment"])
        tr = trf.get(c, []); sat = [iv for iv in tr if iv[1] - iv[0] >= 10000]
        cat["TRF_array_ge10kb"] = intersect(rest, sat); rest = subtract(rest, cat["TRF_array_ge10kb"])
        cat["TRF_other"] = intersect(rest, tr); rest = subtract(rest, cat["TRF_other"])
        cat["LTR_RT_RepeatMasker"] = intersect(rest, rm.get(c, [])); rest = subtract(rest, cat["LTR_RT_RepeatMasker"])
        cat["unannotated"] = rest
        runs = [e - s for s, e in un]
        # paftools call log + vcf
        log = open(f"{wd}/aln/{d}_{c}.log").read()
        def grab(pat):
            m = re.search(r"^(\d+)\s+" + pat, log, re.M); return int(m.group(1)) if m else None
        snv = ind = indbp = ind1 = 0
        with open(f"{wd}/aln/{d}_{c}.vcf") as f:
            for ln in f:
                if ln.startswith("#"):
                    continue
                x = ln.split("\t"); r, a = x[3], x[4]
                if len(r) == 1 and len(a) == 1:
                    snv += 1
                else:
                    ind += 1; L = abs(len(r) - len(a)); indbp += L; ind1 += (L == 1)
        sc = grab("reference bases covered by exactly one contig")
        rows.append(dict(chrom=c, length=lens[c], aligned_bp=total(cov), unaligned_bp=total(un),
                         unaligned_pct=round(100 * total(un) / lens[c], 3), n_unaligned_runs=len(runs),
                         largest_unaligned_run=max(runs) if runs else 0,
                         **{f"un_{k}": total(v) for k, v in cat.items()},
                         single_cov_bp=sc, call_subs=grab("substitutions"), vcf_snv=snv, vcf_indel=ind,
                         vcf_indel_1bp=ind1, vcf_indel_bp=indbp,
                         snv_per_Mb=round(snv / (sc / 1e6), 4) if sc else None,
                         indel_per_Mb=round(ind / (sc / 1e6), 4) if sc else None))
    write_tsv(f"{C['out']}/align_stats.tsv", rows)
    with open(f"{C['out']}/unaligned_runs.bed", "w") as f:
        for c in chs:
            for s, e in unal_all[c]:
                f.write(f"{c}\t{s}\t{e}\t{e-s}\n")


def idmap_len_ok(idmap, c, L):
    for k, (o, l) in idmap.items():
        if o == c:
            return l == L
    return False


def write_tsv(path, rows):
    keys = list(rows[0].keys()) if rows else []
    with open(path, "w") as f:
        f.write("\t".join(keys) + "\n")
        for r in rows:
            f.write("\t".join("" if r[k] is None else str(r[k]) for k in keys) + "\n")


def read_tsv(path):
    with open(path) as f:
        h = next(f).rstrip("\n").split("\t")
        return [dict(zip(h, ln.rstrip("\n").split("\t"))) for ln in f]


def prep(wd, d):
    C = cfg(wd, d)
    genes = load_bed(C["bed"])
    cds = load_cds(C["gff"], genes)
    ogenes = load_bed(C["obed"])
    obychr = collections.defaultdict(list)
    for n, (c, s, e) in ogenes.items():
        obychr[c].append((s, e, n))
    unal = collections.defaultdict(list)
    with open(f"{C['out']}/unaligned_runs.bed") as f:
        for ln in f:
            c, s, e, _ = ln.split("\t"); unal[c].append([int(s), int(e)])
    alns_by = {}
    rows = []
    for n, (c, s, e) in sorted(genes.items(), key=lambda kv: (kv[1][0], kv[1][1])):
        r = dict(gene=n, chrom=c, start=s, end=e, cds_bp=0, cds_aligned_frac="", lift_chrom="", lift_start="",
                 lift_end="", other_gene_overlap="", unaligned_run_bp="", in_3B_segment=int(c == SEG3B[0] and s < SEG3B[2] and e > SEG3B[1]))
        if not re.match(r"Teff[12]H\d+[AB]$", c):
            r["status_aln"] = "unplaced"; rows.append(r); continue
        if c not in alns_by:
            alns_by[c] = [a for a in read_paf(f"{wd}/aln/{d}_{c}.paf") if a["q"] == other(c)]
        alns = alns_by[c]
        iv = cds.get(n) or [[s, e]]
        r["cds_bp"] = total(iv)
        mb = merge([[b[0], b[1]] for a in alns if a["ts"] < e and a["te"] > s for b in a["blocks"] if b[0] < e and b[1] > s])
        fr = total(intersect(iv, mb)) / r["cds_bp"]
        r["cds_aligned_frac"] = round(fr, 4)
        pts = []
        for a in alns:
            if a["ts"] < e and a["te"] > s:
                for x0, x1 in iv:
                    for pos in (x0, x1 - 1):
                        q = t2q(a, pos)
                        if q is not None:
                            pts.append(q)
        if pts:
            ls, le = min(pts), max(pts) + 1
            r.update(lift_chrom=other(c), lift_start=ls, lift_end=le)
            ov = [g for (gs, ge, g) in obychr[other(c)] if gs < le and ge > ls]
            r["other_gene_overlap"] = ",".join(ov)
        u = [x for x in unal[c] if x[0] < e and x[1] > s]
        r["unaligned_run_bp"] = max([x[1] - x[0] for x in u]) if u else 0
        if fr >= COVPRES and pts:
            r["status_aln"] = "aligned_present"
        elif fr > 0:
            r["status_aln"] = "partial"
        else:
            r["status_aln"] = "not_aligned"
        rows.append(r)
    write_tsv(f"{C['out']}/genes_prep.tsv", rows)
    with open(f"{C['out']}/miniprot_candidates.txt", "w") as f:
        for r in rows:
            if r["status_aln"] != "aligned_present":
                f.write(r["gene"] + ".t1\n")
    print(d, collections.Counter(r["status_aln"] for r in rows))


def parse_miniprot(path):
    best = collections.defaultdict(list)
    paf = None
    with open(path) as f:
        for ln in f:
            if ln.startswith("##PAF"):
                x = ln.rstrip("\n").split("\t")
                paf = dict(q=x[1], ql=int(x[2]), qs=int(x[3]), qe=int(x[4]), t=x[6], ts=int(x[8]), te=int(x[9]))
            elif paf and "\tmRNA\t" in ln:
                m = re.search(r"Identity=([0-9.]+)", ln)
                paf["id"] = float(m.group(1)); paf["cov"] = (paf["qe"] - paf["qs"]) / paf["ql"]
                best[re.sub(r"\.t1$", "", paf["q"])].append(paf); paf = None
    return best


def final(wd, d):
    C = cfg(wd, d)
    rows = read_tsv(f"{C['out']}/genes_prep.tsv")
    mp = parse_miniprot(f"{C['out']}/miniprot.gff")
    busco = {}
    with open(C["busco"]) as f:
        for ln in f:
            if ln.startswith("#"):
                continue
            x = ln.split("\t")
            if len(x) > 2 and x[1] in ("Complete", "Duplicated"):
                busco[re.sub(r"\.t1$", "", x[2])] = x[1]
    bychr = collections.defaultdict(list)
    for r in rows:
        bychr[r["chrom"]].append(r)
    for c, rs in bychr.items():
        rs.sort(key=lambda r: int(r["start"]))
        pres = [(i, int(r["lift_start"])) for i, r in enumerate(rs) if r["status_aln"] == "aligned_present"]
        idx = [i for i, _ in pres]
        for i, r in enumerate(rs):
            r["busco"] = busco.get(r["gene"], "")
            hits = sorted(mp.get(r["gene"], []), key=lambda h: (-h["id"] * h["cov"]))
            hb = hits[0] if hits else None
            r["mp_best"] = f"{hb['t']}:{hb['ts']}-{hb['te']} id={hb['id']:.3f} cov={hb['cov']:.2f}" if hb else ""
            if r["status_aln"] in ("aligned_present", "unplaced"):
                r["mp_allelic"] = ""
            else:
                k = bisect.bisect_left(idx, i)
                flank = [pres[k - 1][1]] if k > 0 else []
                if k < len(pres):
                    flank.append(pres[k][1])
                lo, hi = (min(flank) - WIN, max(flank) + WIN) if flank else (0, 10**12)
                if len(flank) == 1:
                    lo, hi = lo - WIN, hi + WIN
                good = [h for h in hits if h["id"] >= MP_ID and h["cov"] >= MP_COV]
                al = [h for h in good if h["t"] == other(c) and lo <= h["ts"] <= hi]
                r["mp_allelic"] = "allelic_hit" if al else ("hit_elsewhere" if good else "no_good_hit")
            # final class
            sa = r["status_aln"]
            if sa == "unplaced":
                cls = "unplaced_contig"
            elif sa == "aligned_present":
                cls = "present_annotated" if r["other_gene_overlap"] else "present_sequence_no_model"
            elif r["mp_allelic"] == "allelic_hit":
                cls = "present_protein_rescue"
            elif r["in_3B_segment"] == "1":
                cls = "absent_3B_segment"
            elif int(r["unaligned_run_bp"] or 0) > LOCAL:
                cls = "absent_other_unaligned_region"
            else:
                cls = "absent_within_aligned_sequence"
            r["class"] = cls
    out = [r for c in bychr for r in bychr[c]]
    write_tsv(f"{C['out']}/genes_final.tsv", out)
    cnt = collections.Counter(r["class"] for r in out)
    print(d, dict(cnt))


def defA(wd):
    I = os.path.join(wd, "inputs")
    h1 = set(load_bed(f"{I}/hap1.bed")); h2 = set(load_bed(f"{I}/hap2.bed"))
    v1h1 = set(load_bed(f"{I}/v1_HAP1.bed"))
    hit_any, hit_final = set(), set()
    with open(f"{I}/HAP1.HAP2.last") as f:
        for ln in f:
            if ln.startswith("#"):
                continue
            a, b = ln.split("\t", 2)[:2]
            hit_any.add(a)
            if b in h2:
                hit_final.add(a)
    v1_312 = set(x.strip() for x in open(f"{I}/v1_hap1_no_hit.txt"))
    assert v1_312 == v1h1 - hit_any, "cannot reproduce v1 312 from LAST file"
    fin = h1 - hit_final
    res = dict(v1_universe=len(v1h1), v1_no_hit=len(v1_312), reproduced_v1=len(v1h1 - hit_any),
               final_universe=len(h1), final_no_hit=len(fin), v1_312_in_final_universe=len(v1_312 & h1),
               final_no_hit_new=len(fin - v1_312), v1_312_dropped_from_universe=len(v1_312 - h1))
    with open(f"{wd}/defA_final_no_hit.txt", "w") as f:
        f.write("\n".join(sorted(fin)) + "\n")
    json.dump(res, open(f"{wd}/defA.json", "w"), indent=1)
    print(res)


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "align-stats":
        align_stats(sys.argv[2], sys.argv[3])
    elif cmd == "prep":
        prep(sys.argv[2], sys.argv[3])
    elif cmd == "final":
        final(sys.argv[2], sys.argv[3])
    elif cmd == "defA":
        defA(sys.argv[2])
