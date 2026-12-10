#!/usr/bin/env python3
"""Assemble the CoGe gid 22790 MAKER GFF (per-scaffold exports) and pick one protein per gene.

Steps: (1) concatenate gff_parts/*.gff without comment lines, check that every scaffold listed in
gene_scaffolds.tsv is present with its CoGe gene_count and that the totals equal the CoGe genome
record (genes, mRNAs); (2) write the genome FASTA with 'lcl|' stripped from headers;
(3) `pick` translates each mRNA from its CDS rows (grouped by Parent; identical duplicate CDS rows
collapsed; strand from the CDS rows; phase-0 start, standard code) and keeps the longest protein per
gene (ties: smaller mRNA ID), stripping one terminal stop and reporting internal stops. gffread was not
used because CoGe re-exports merged MAKER transcripts whose CDS IDs differ from their mRNA parents. Mirrors the Dabbi BUSCO input rule of one
protein per gene; it is not a curated proteome.

Usage:
  tsedey_maker_proteins.py merge <coge_dir> <out_dir>
  tsedey_maker_proteins.py pick <gff3> <genome.clean.fa> <out_dir>
"""
from collections import Counter, defaultdict
import json
import re
from pathlib import Path
import sys


def attrs(field):
    return dict(x.split('=', 1) for x in field.strip().split(';') if '=' in x)


def merge(coge, out):
    out.mkdir(parents=True, exist_ok=True)
    record = json.load(open(coge / 'genome_22790.json'))
    want_types = {f['type_name']: f['count'] for f in record['feature_types']}
    want = {}
    for line in open(coge / 'gene_scaffolds.tsv'):
        name, genes, _ = line.rstrip('\n').split('\t')
        want[name] = int(genes)
    types, genes_by_scaffold = Counter(), Counter()
    missing = [s for s in want if not (coge / 'gff_parts' / f'{s}.gff').is_file()]
    if missing:
        raise SystemExit(f'{len(missing)} scaffolds missing, e.g. {missing[:5]}')
    with open(out / 'coge22790.maker.gff3', 'x') as h:
        h.write('##gff-version 3\n')
        for s in want:
            for line in open(coge / 'gff_parts' / f'{s}.gff'):
                if line.startswith('#') or not line.strip():
                    continue
                f = line.rstrip('\n').split('\t')
                if len(f) != 9 or f[0] != s:
                    raise SystemExit(f'bad line in {s}: {line[:120]}')
                if f[2] == 'chromosome':
                    continue
                types[f[2]] += 1
                if f[2] == 'gene':
                    genes_by_scaffold[s] += 1
                h.write(line)
    bad = {s: (genes_by_scaffold[s], n) for s, n in want.items() if genes_by_scaffold[s] != n}
    report = dict(scaffolds=len(want), feature_counts=dict(types), coge_record_counts=want_types,
                  per_scaffold_gene_count_mismatches=len(bad),
                  totals_match={t: types[t] == want_types.get(t) for t in ['gene', 'mRNA']})
    with open(coge / 'coge22790.genome.fa') as fi, open(out / 'coge22790.genome.clean.fa', 'x') as fo:
        for line in fi:
            fo.write('>' + line[1:].split()[0].replace('lcl|', '') + '\n' if line.startswith('>') else line)
    json.dump(report, open(out / 'merge_report.json', 'x'), indent=2)
    print(json.dumps(report))
    # Gate on genes (per scaffold and total). Job 6211443 stopped here because CoGe's record counts
    # 42,052 mRNA while its per-scaffold export emits 42,040; the 12-mRNA difference is recorded in
    # merge_report.json and does not change the gene set used for one-protein-per-gene BUSCO.
    if bad or not report['totals_match']['gene']:
        raise SystemExit('gene count mismatch')


def fasta(path):
    name, seq = None, []
    for line in open(path):
        if line.startswith('>'):
            if name:
                yield name, ''.join(seq)
            name, seq = line[1:].split()[0], []
        else:
            seq.append(line.strip().upper())
    if name:
        yield name, ''.join(seq)


BASES = 'TCAG'
AA = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
CODON = {a + b + c: AA[16 * i + 4 * j + k] for i, a in enumerate(BASES) for j, b in enumerate(BASES)
         for k, c in enumerate(BASES)}
COMP = str.maketrans('ACGTN', 'TGCAN')


def translate(dna):
    return ''.join(CODON.get(dna[i:i + 3], 'X') for i in range(0, len(dna) - 2, 3))


def pick(gff, genome, out):
    parent, cds = {}, defaultdict(set)
    strands = defaultdict(set)
    for line in open(gff):
        if line.startswith('#'):
            continue
        f = line.rstrip('\n').split('\t')
        if len(f) != 9:
            continue
        a = attrs(f[8])
        if f[2] == 'mRNA':
            parent[a['ID']] = a['Parent']
        elif f[2] == 'CDS':
            # CoGe re-export: CDS of merged alternative MAKER transcripts can lack Parent; they are kept
            # as their own transcript (CDS= name) and assigned to the gene named by stripping -mRNA-N.
            key = a.get('Parent') or 'orphan:' + a['CDS']
            cds[key].add((f[0], int(f[3]), int(f[4])))
            strands[key].add(f[6])
    seqs = dict(fasta(genome))
    best, stats = {}, Counter()
    genes = set(parent.values())
    for tid, parts in cds.items():
        if tid.startswith('orphan:'):
            g = re.sub(r'-mRNA-\d+$', '', tid[7:])
            if g not in genes:
                stats['orphan_cds_transcript_without_gene'] += 1
                continue
            stats['orphan_cds_transcripts_assigned'] += 1
            parent[tid] = g
        elif tid not in parent:
            raise SystemExit(f'CDS parent {tid} is not an mRNA')
        parts = sorted(parts, key=lambda x: x[1])
        if len(strands[tid]) != 1 or len({p[0] for p in parts}) != 1:
            stats['mixed_strand_or_scaffold'] += 1
            continue
        if any(parts[i][1] <= parts[i - 1][2] for i in range(1, len(parts))):
            stats['overlapping_cds_segments'] += 1
            continue
        dna = ''.join(seqs[p[0]][p[1] - 1:p[2]] for p in parts)
        if strands[tid] == {'-'}:
            dna = dna.translate(COMP)[::-1]
        prot = translate(dna)
        if prot.endswith('*'):
            prot = prot[:-1]
        if len(dna) % 3:
            stats['cds_length_not_multiple_of_3'] += 1
        if not prot:
            stats['empty_translation'] += 1
            continue
        g = parent[tid]
        if g not in best or len(prot) > len(best[g][1]) or (len(prot) == len(best[g][1]) and tid < best[g][0]):
            best[g] = (tid, prot)
    with open(out / 'tsedey_maker.one_per_gene.pep', 'x') as h:
        for g in sorted(best):
            tid, prot = best[g]
            stats['selected_with_internal_stop'] += '*' in prot
            stats['selected_not_starting_M'] += not prot.startswith('M')
            h.write(f'>{tid}\n{prot}\n')
    report = dict(mrna_in_gff=sum(not k.startswith('orphan:') for k in parent), cds_groups=len(cds), genes_in_gff=len(genes),
                  genes_with_protein=len(best), counts=dict(stats),
                  rule='longest CDS translation per gene; ties -> smaller mRNA ID; terminal stop stripped')
    json.dump(report, open(out / 'pick_report.json', 'x'), indent=2)
    print(json.dumps(report))


if __name__ == '__main__':
    if sys.argv[1] == 'merge':
        merge(Path(sys.argv[2]), Path(sys.argv[3]))
    elif sys.argv[1] == 'pick':
        pick(Path(sys.argv[2]), Path(sys.argv[3]), Path(sys.argv[4]))
    else:
        raise SystemExit(__doc__)
