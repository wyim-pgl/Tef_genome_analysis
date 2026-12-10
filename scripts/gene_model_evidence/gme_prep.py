#!/usr/bin/env python3
"""Per-gene model table, coding integrity and simulation FASTA from v1 HAP1.gtf/HAP1.fa.

Usage: gme_prep.py <HAP1.gtf> <HAP1.fa> <outdir>
Writes models.tsv and transcripts.fa (spliced representative transcript, named by gene).
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from gme_lib import BinIndex, coding, introns, merge, opener, parse_gtf, representative, revcomp  # noqa: E402


def read_fasta(path):
    seqs, name, buf = {}, None, []
    with opener(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name:
        seqs[name] = "".join(buf)
    return seqs


def fmt(iv):
    return ",".join(f"{s}-{e}" for s, e in iv)


def main():
    gtf, fa, out = sys.argv[1], sys.argv[2], Path(sys.argv[3])
    genes = parse_gtf(gtf)
    seqs = read_fasta(fa)
    print("seqid sample GTF:", sorted({g["seqid"] for g in genes.values()})[:3], "FASTA:", list(seqs)[:3])
    missing = {g["seqid"] for g in genes.values()} - seqs.keys()
    if missing:
        sys.exit(f"GTF seqids absent from FASTA: {sorted(missing)[:5]}")
    idx = BinIndex()
    unions = {}
    for gid, g in genes.items():
        u = merge([iv for t in g["tx"].values() for iv in t["exon"]])
        unions[gid] = u
        for s, e in u:
            idx.add(g["seqid"], s, e, gid)
    with open(out / "models.tsv", "w") as mo, open(out / "transcripts.fa", "w") as fo:
        mo.write("gene\trep_tx\tseqid\tstrand\tgene_start\tgene_end\tn_tx\tn_exons\texons\tcds\tcds_len\t"
                 "frame_ok\tstart_ok\tstop_ok\tinternal_stop\tall_exon_introns\tother_gene_exon_overlap\n")
        for gid in sorted(genes):
            g = genes[gid]
            tid = representative(g)
            t = g["tx"][tid]
            ex, cds = merge(t["exon"]), merge(t["CDS"])
            chrom = seqs[g["seqid"]]
            if cds:
                s = "".join(chrom[a - 1:b] for a, b in cds)
                c = coding(revcomp(s) if g["strand"] == "-" else s)
            else:
                c = {"cds_len": 0, "frame_ok": False, "start_ok": False, "stop_ok": False, "internal_stop": False}
            allint = sorted({iv for tt in g["tx"].values() for iv in introns(tt["exon"])})
            others = sorted({x[2] for s_, e_ in unions[gid] for x in idx.query(g["seqid"], s_, e_) if x[2] != gid})
            span = (min(s_ for s_, _ in unions[gid]), max(e_ for _, e_ in unions[gid]))
            mo.write("\t".join(map(str, [gid, tid, g["seqid"], g["strand"], span[0], span[1], len(g["tx"]), len(ex),
                                         fmt(ex), fmt(cds), c["cds_len"], int(c["frame_ok"]), int(c["start_ok"]),
                                         int(c["stop_ok"]), int(c["internal_stop"]),
                                         ";".join(f"{a}-{b}" for a, b in allint), ",".join(others)])) + "\n")
            tx = "".join(chrom[a - 1:b] for a, b in ex)
            fo.write(f">{gid}\n{revcomp(tx) if g['strand'] == '-' else tx}\n")
    print(f"genes {len(genes)}")


if __name__ == "__main__":
    main()
