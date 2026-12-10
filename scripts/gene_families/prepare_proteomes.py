#!/usr/bin/env python3
"""Build one-protein-per-gene proteomes for the OrthoFinder gene-family run.

Sets written to <outdir>/proteomes/<set>.fa (headers = gene IDs):
  EtefOwnA / EtefOwnB   PI-494237 hap1 screened catalogue, split by chromosome
                        suffix (Teff1H<n>A / Teff1H<n>B). Unplaced genes are
                        excluded and counted.
  EtefDabbiA / EtefDabbiB  Ensembl 63 Salk_teff_dabbi_3.0 pep.all, longest
                        peptide per gene, chromosome <n>A / <n>B.
  ecu oth zjn sbi sit osa  PLAZA Monocots 5.0 selected-transcript proteomes,
                        renamed to the PLAZA gene ID (second header field).
Sequences: terminal '*' removed, internal '*' or '.' replaced by 'X'.
Also writes gene_map.tsv (set, gene, transcript, chrom, length).
"""
import argparse
import gzip
import os
import re
import sys

OWN_CHR = re.compile(r"^Teff1H(\d+)([AB])$")
DABBI_CHR = re.compile(r"^(\d+)([AB])$")


def read_fasta(path):
    opener = gzip.open if path.endswith(".gz") else open
    header, chunks = None, []
    with opener(path, "rt") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(chunks)
                header, chunks = line[1:], []
            elif line:
                chunks.append(line.strip())
    if header is not None:
        yield header, "".join(chunks)


def clean(seq):
    seq = seq.upper().rstrip("*")
    return seq.replace("*", "X").replace(".", "X")


def write_set(outdir, name, records, gmap):
    path = os.path.join(outdir, "proteomes", f"{name}.fa")
    with open(path, "w") as out:
        for gene, tx, chrom, seq in records:
            out.write(f">{gene}\n")
            for i in range(0, len(seq), 60):
                out.write(seq[i:i + 60] + "\n")
            gmap.write(f"{name}\t{gene}\t{tx}\t{chrom}\t{len(seq)}\n")
    return len(records)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--own", required=True, help="hap1 screened catalogue (fa.gz)")
    ap.add_argument("--dabbi", required=True, help="Dabbi Ensembl pep.all (fa.gz)")
    ap.add_argument("--plaza-dir", required=True)
    ap.add_argument("--plaza", default="ecu,oth,zjn,sbi,sit,osa")
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    os.makedirs(os.path.join(a.outdir, "proteomes"), exist_ok=True)
    gmap = open(os.path.join(a.outdir, "gene_map.tsv"), "w")
    gmap.write("set\tgene\ttranscript\tchrom\tlength\n")
    log = []

    # own hap1
    sets = {"A": [], "B": []}
    unplaced, seen = 0, set()
    for h, s in read_fasta(a.own):
        gene = h.split()[0]
        m = re.search(r"transcript=(\S+)", h)
        tx = m.group(1) if m else gene
        if gene in seen:
            sys.exit(f"duplicate gene in catalogue: {gene}")
        seen.add(gene)
        chrom = gene.rsplit("_", 1)[0]
        mm = OWN_CHR.match(chrom)
        if not mm:
            unplaced += 1
            continue
        sets[mm.group(2)].append((gene, tx, chrom, clean(s)))
    for sg in "AB":
        n = write_set(a.outdir, f"EtefOwn{sg}", sets[sg], gmap)
        log.append(f"EtefOwn{sg}\t{n}")
    log.append(f"EtefOwn_unplaced_excluded\t{unplaced}")
    log.append(f"EtefOwn_catalogue_total\t{len(seen)}")

    # Dabbi longest per gene
    best = {}
    for h, s in read_fasta(a.dabbi):
        f = h.split()
        gene = next(x[5:] for x in f if x.startswith("gene:"))
        tx = next((x[11:] for x in f if x.startswith("transcript:")), f[0])
        chrom = f[2].split(":")[2]
        s = clean(s)
        if gene not in best or len(s) > len(best[gene][3]):
            best[gene] = (gene, tx, chrom, s)
    sets = {"A": [], "B": []}
    other = 0
    for rec in best.values():
        mm = DABBI_CHR.match(rec[2])
        if not mm:
            other += 1
            continue
        sets[mm.group(2)].append(rec)
    for sg in "AB":
        n = write_set(a.outdir, f"EtefDabbi{sg}", sets[sg], gmap)
        log.append(f"EtefDabbi{sg}\t{n}")
    log.append(f"EtefDabbi_nonchromosomal_excluded\t{other}")
    log.append(f"EtefDabbi_genes_total\t{len(best)}")

    for sp in a.plaza.split(","):
        path = os.path.join(a.plaza_dir, sp, f"proteome.selected_transcript.{sp}.fasta.gz")
        recs, seen = [], set()
        for h, s in read_fasta(path):
            parts = [x.strip() for x in h.split("|")]
            tx = parts[0]
            gene = parts[1] if len(parts) > 1 and parts[1] else tx
            if gene in seen:
                sys.exit(f"{sp}: duplicate gene {gene}")
            seen.add(gene)
            recs.append((gene, tx, "NA", clean(s)))
        log.append(f"{sp}\t{write_set(a.outdir, sp, recs, gmap)}")
    gmap.close()
    with open(os.path.join(a.outdir, "proteome_counts.tsv"), "w") as out:
        out.write("set\tn_genes\n" + "\n".join(log) + "\n")
    print("\n".join(log))


if __name__ == "__main__":
    main()
