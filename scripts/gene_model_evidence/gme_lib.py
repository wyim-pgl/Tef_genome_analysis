"""Shared helpers for the gene-model evidence ledger (standard library only).

Coordinates are 1-based inclusive throughout. An intron is (first_base, last_base),
the same convention as STAR SJ.out.tab columns 2-3.
"""
import gzip
import re

STOPS = {"TAA", "TAG", "TGA"}
_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def opener(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def revcomp(s):
    return s.translate(_COMP)[::-1]


def merge(intervals):
    """Sort and merge overlapping or abutting intervals."""
    out = []
    for s, e in sorted(intervals):
        if out and s <= out[-1][1] + 1:
            out[-1] = (out[-1][0], max(out[-1][1], e))
        else:
            out.append((s, e))
    return out


def introns(intervals):
    """Gaps between consecutive merged intervals."""
    m = merge(intervals)
    return [(m[i][1] + 1, m[i + 1][0] - 1) for i in range(len(m) - 1)]


def bp(intervals):
    return sum(e - s + 1 for s, e in merge(intervals))


def overlap_bp(a, b):
    a, b = merge(a), merge(b)
    i = j = tot = 0
    while i < len(a) and j < len(b):
        lo, hi = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
        if lo <= hi:
            tot += hi - lo + 1
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return tot


def chain_match(model_cds, other_cds, tol):
    """True if the CDS introns of both models inside their shared CDS span pair up
    one-to-one, in order, with both ends within tol bp."""
    m, o = merge(model_cds), merge(other_cds)
    lo, hi = max(m[0][0], o[0][0]), min(m[-1][1], o[-1][1])
    if lo > hi:
        return False
    mi = [x for x in introns(m) if x[0] >= lo and x[1] <= hi]
    oi = [x for x in introns(o) if x[0] >= lo and x[1] <= hi]
    if len(mi) != len(oi):
        return False
    return all(abs(a[0] - b[0]) <= tol and abs(a[1] - b[1]) <= tol for a, b in zip(mi, oi))


def coding(seq):
    """Coding integrity of a CDS given 5'->3' on the coding strand."""
    s = seq.upper()
    codons = [s[i:i + 3] for i in range(0, len(s) - len(s) % 3, 3)]
    internal = any(c in STOPS for c in codons[:-1])
    return {
        "cds_len": len(s),
        "frame_ok": len(s) % 3 == 0,
        "start_ok": s[:3] == "ATG",
        "stop_ok": bool(codons) and codons[-1] in STOPS,
        "internal_stop": internal,
    }


_ATTR = re.compile(r'(\S+) "([^"]*)"')


def parse_gtf(path):
    """genes[gene] = {seqid, strand, tx: {tid: {'exon': [...], 'CDS': [...]}}}"""
    genes = {}
    with opener(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] not in ("exon", "CDS"):
                continue
            at = dict(_ATTR.findall(f[8]))
            g = genes.setdefault(at["gene_id"], {"seqid": f[0], "strand": f[6], "tx": {}})
            t = g["tx"].setdefault(at["transcript_id"], {"exon": [], "CDS": []})
            t[f[2]].append((int(f[3]), int(f[4])))
    return genes


def representative(gene):
    """Longest CDS transcript, ties by transcript id; transcripts without CDS last."""
    return sorted(gene["tx"].items(), key=lambda kv: (-bp(kv[1]["CDS"]) if kv[1]["CDS"] else 1, kv[0]))[0][0]


SAMPLE = re.compile(r"^(D|P37|P55)(C?)_([0-3])_Rep([123])$")


def cell_of(sample):
    m = SAMPLE.match(sample)
    if not m:
        raise ValueError(f"unexpected sample name {sample}")
    return m.group(1), ("control" if m.group(2) else "drought"), m.group(3)


def passes(counts, samples, genotype, thr, min_reps=2):
    """counts: per-sample unique reads (aligned with samples). True if some
    condition x time cell of the genotype has >= min_reps replicates with >= thr."""
    cells = {}
    for c, s in zip(counts, samples):
        g, cond, t = cell_of(s)
        if g == genotype and c >= thr:
            cells[(cond, t)] = cells.get((cond, t), 0) + 1
    return any(v >= min_reps for v in cells.values())


def wgsim_source(qname):
    """wgsim read name <ref>_<p1>_<p2>_<e>:<e>:<e>_<e>:<e>:<e>_<idx>[/1] -> ref."""
    return qname.split("/")[0].rsplit("_", 5)[0]


class BinIndex:
    """Interval index keyed by seqid with fixed bins."""

    def __init__(self, size=100000):
        self.size, self.bins = size, {}

    def add(self, seqid, s, e, item):
        for b in range(s // self.size, e // self.size + 1):
            self.bins.setdefault((seqid, b), []).append((s, e, item))

    def query(self, seqid, s, e):
        seen, out = set(), []
        for b in range(s // self.size, e // self.size + 1):
            for x in self.bins.get((seqid, b), ()):
                if x[0] <= e and x[1] >= s and id(x) not in seen:
                    seen.add(id(x))
                    out.append(x)
        return out
