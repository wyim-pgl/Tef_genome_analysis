#!/usr/bin/env python3
"""Recompute input-scoped sequence/GFF metrics without conflating haplotypes and A/B."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
from urllib.parse import unquote

TRANSCRIPTS = frozenset({'mRNA', 'transcript', 'ncRNA', 'lnc_RNA', 'lncRNA',
    'tRNA', 'rRNA', 'miRNA', 'pre_miRNA', 'snRNA', 'snoRNA', 'scRNA', 'SRP_RNA',
    'RNase_MRP_RNA', 'RNase_P_RNA', 'telomerase_RNA', 'antisense_RNA',
    'pseudogenic_transcript', 'pseudogenic_tRNA', 'pseudogenic_rRNA',
    'primary_transcript', 'guide_RNA', 'siRNA', 'piRNA'})
SUM_FIELDS = ['length_bp', 'n_bp', 'gc_bp', 'acgt_bp', 'gap10_segments', 'genes', 'transcripts']
SEQ_FIELDS = ['assembly', 'seqid', 'chromosome', 'subgenome', 'length_bp', 'n_bp',
              'gc_bp', 'acgt_bp', 'gap10_segments', 'gap10_segment_n50', 'genes', 'transcripts']


def text_open(path):
    return gzip.open(path, 'rt', encoding='ascii') if str(path).endswith('.gz') else open(path, encoding='ascii')


def classify(seqid, kind):
    if kind == 'own':
        match = re.fullmatch(r'Teff([12])H(10|[1-9])([AB])', seqid)
        if match:
            hap, chrom, sub = match.groups()
            return f'PI494237_hap{hap}', chrom + sub, sub
        match = re.fullmatch(r'un([12])h\d+[lc](?:_\d+_\d+)?', seqid)
        if match:
            return f'PI494237_hap{match[1]}', '', ''
    elif kind == 'dabbi':
        match = re.fullmatch(r'(10|[1-9])([AB])', seqid)
        if match:
            return 'Dabbi', seqid, match[2]
        if re.fullmatch(r'JAMPTX01\d{7}\.1', seqid):
            return 'Dabbi', '', ''
    raise ValueError(f'Unknown sequence ID for {kind}: {seqid}')


def fasta_records(path):
    """Hold at most one sequence record, including arbitrarily long FASTA lines."""
    name, pieces = None, []
    with text_open(path) as handle:
        for line in handle:
            if line.startswith('>'):
                if name is not None:
                    yield name, ''.join(pieces)
                header = line[1:].split()
                if not header:
                    raise ValueError('Empty FASTA identifier')
                name, pieces = header[0], []
            elif line.strip():
                if name is None:
                    raise ValueError('FASTA sequence before header')
                pieces.append(''.join(line.split()).upper())
    if name is not None:
        yield name, ''.join(pieces)


def n50(lengths):
    lengths = sorted((x for x in lengths if x > 0), reverse=True)
    total, cumulative = sum(lengths), 0
    for count, length in enumerate(lengths, 1):
        cumulative += length
        if 2 * cumulative >= total:
            return length, count
    return 0, 0


def sequence_stats(path, kind):
    records = {}
    for seqid, seq in fasta_records(path):
        if seqid in records:
            raise ValueError(f'Duplicate FASTA ID: {seqid}')
        assembly, chromosome, subgenome = classify(seqid, kind)
        if not seq or re.search(r'[^ACGTRYSWKMBDHVN]', seq):
            raise ValueError(f'Empty or non-IUPAC DNA sequence: {seqid}')
        segments, start = [], 0
        for gap in re.finditer(r'N{10,}', seq):
            if gap.start() > start:
                segments.append(gap.start() - start)
            start = gap.end()
        if start < len(seq):
            segments.append(len(seq) - start)
        records[seqid] = dict(assembly=assembly, seqid=seqid, chromosome=chromosome,
            subgenome=subgenome, length_bp=len(seq), n_bp=seq.count('N'),
            gc_bp=seq.count('G') + seq.count('C'), acgt_bp=sum(seq.count(x) for x in 'ACGT'),
            gap10_segments=len(segments), gap10_segment_n50=n50(segments)[0],
            genes=0, transcripts=0, _segments=segments)
    if not records:
        raise ValueError('No FASTA records')
    return records


def annotation_stats(path, records):
    types, by_assembly, ids = Counter(), defaultdict(Counter), set()
    with text_open(path) as handle:
        for line_no, line in enumerate(handle, 1):
            if line.startswith('##FASTA'):
                break
            if line.startswith('#') or not line.strip():
                continue
            fields = line.rstrip('\r\n').split('\t')
            if len(fields) != 9:
                raise ValueError(f'GFF line {line_no}: expected 9 fields')
            seqid, _, typ, start, end, _, _, _, attributes = fields
            if seqid not in records:
                raise ValueError(f'GFF line {line_no}: sequence absent from FASTA: {seqid}')
            rec = records[seqid]
            try:
                start, end = int(start), int(end)
            except ValueError:
                raise ValueError(f'GFF line {line_no}: invalid coordinate') from None
            if not 1 <= start <= end <= rec['length_bp']:
                raise ValueError(f'GFF line {line_no}: coordinate outside sequence bounds')
            types[typ] += 1
            by_assembly[rec['assembly']][typ] += 1
            alternate_gene = typ.endswith('_gene') or typ == 'pseudogene'
            if typ == 'gene' or typ in TRANSCRIPTS or alternate_gene:
                id_values = [unquote(a[3:]) for a in attributes.split(';') if a.startswith('ID=')]
                if len(id_values) != 1 or not id_values[0]:
                    raise ValueError(f'GFF line {line_no}: expected one nonempty ID for {typ}')
                ident = id_values[0]
                if ident in ids:
                    raise ValueError(f'Duplicate gene/transcript ID: {ident}')
                ids.add(ident)
            if typ == 'gene':
                rec['genes'] += 1
            elif typ in TRANSCRIPTS:
                rec['transcripts'] += 1
    return types, by_assembly


def summaries(records, kind):
    assemblies = ['PI494237_hap1', 'PI494237_hap2'] if kind == 'own' else ['Dabbi']
    for assembly in assemblies:
        for scope in ('all', 'chromosomes', 'A', 'B', 'unplaced'):
            rows = [r for r in records.values() if r['assembly'] == assembly and
                    (scope == 'all' or (scope == 'chromosomes' and r['chromosome']) or
                     (scope in ('A','B') and r['subgenome'] == scope) or
                     (scope == 'unplaced' and not r['chromosome']))]
            row = dict(assembly=assembly, scope=scope, n_sequences=len(rows))
            row.update({key: sum(r[key] for r in rows) for key in SUM_FIELDS})
            row['sequence_n50'], row['sequence_l50'] = n50(r['length_bp'] for r in rows)
            row['gap10_segment_n50'] = n50(x for r in rows for x in r['_segments'])[0]
            yield row


def fingerprint(path):
    sha = hashlib.sha256()
    with open(path, 'rb') as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b''):
            sha.update(chunk)
    return dict(path=str(Path(path).resolve()), size_bytes=Path(path).stat().st_size, sha256=sha.hexdigest())


def write_table(path, fields, rows):
    with path.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t', extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fasta', required=True, type=Path)
    parser.add_argument('--gff', required=True, type=Path)
    parser.add_argument('--kind', required=True, choices=['own', 'dabbi'])
    parser.add_argument('--out', required=True, type=Path)
    args = parser.parse_args()
    records = sequence_stats(args.fasta, args.kind)
    types, by_assembly = annotation_stats(args.gff, records)
    metadata = dict(kind=args.kind, inputs={'fasta':fingerprint(args.fasta), 'gff':fingerprint(args.gff)},
        feature_type_counts=dict(sorted(types.items())),
        feature_type_counts_by_assembly={a:dict(sorted(c.items())) for a,c in sorted(by_assembly.items())},
        alternate_gene_feature_counts={t:c for t,c in types.items() if t.endswith('_gene') or t == 'pseudogene'},
        transcript_feature_types=sorted(TRANSCRIPTS),
        uncounted_rna_feature_counts={t:c for t,c in types.items() if 'rna' in t.lower() and t not in TRANSCRIPTS},
        definitions={
            'scope': 'all means all sequences available in this FASTA, not an assumed complete published release; chromosomes is A+B; unplaced lacks chromosome assignment.',
            'assembly': 'PI494237_hap1 and PI494237_hap2 each contain A and B subgenomes. Do not compare their doubled total with Dabbi.',
            'sequence_n50': 'Length at which descending sequence lengths reach at least half of total sequence bases; sequence_l50 is the number needed. Empty scopes are zero.',
            'gap10_segments': 'Positive-length segments remaining after splitting at runs of at least 10 consecutive Ns, across line wraps. Shorter N runs and other IUPAC bases remain within segments.',
            'gap10_segment_n50': 'Base-weighted N50 of pooled gap-defined segment lengths, not original assembler contigs and not contig N50.',
            'bases': 'Case-insensitive. length_bp includes all IUPAC DNA bases; n_bp counts N; gc_bp counts G+C; acgt_bp counts A+C+G+T. GC fraction, if calculated, uses gc_bp/acgt_bp.',
            'genes': 'Exact GFF gene feature records with unique IDs. Alternate gene types are reported separately, not added. Zero means no supplied annotation records, not biological absence of genes.',
            'transcripts': 'Exact feature types in transcript_feature_types, unique IDs. CDS, exon and UTR records are not transcripts.',
            'validation': 'All GFF features require known FASTA seqids and 1-based inclusive bounds. Gene, alternate gene and selected transcript IDs must be present and jointly unique. Multipart CDS IDs may repeat.',
            'hashes': 'SHA256 and sizes refer to input file bytes, compressed bytes for .gz inputs.'})
    args.out.mkdir(parents=True, exist_ok=True)
    write_table(args.out/'sequence_stats.tsv', SEQ_FIELDS, records.values())
    write_table(args.out/'summary.tsv', ['assembly','scope','n_sequences'] + SUM_FIELDS +
                ['sequence_n50','sequence_l50','gap10_segment_n50'], summaries(records,args.kind))
    (args.out/'metadata.json').write_text(json.dumps(metadata, indent=2, sort_keys=True)+'\n')
    print(f'Validated {len(records)} sequences; gene={types["gene"]}; transcripts={sum(types[t] for t in TRANSCRIPTS)}; output={args.out}')


if __name__ == '__main__':
    try:
        main()
    except (ValueError, OSError) as error:
        sys.exit(str(error))
