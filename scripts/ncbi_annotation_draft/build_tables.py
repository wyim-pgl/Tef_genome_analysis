#!/usr/bin/env python3
"""Per-transcript side table for the NCBI annotation draft (runs locally; read-only on all inputs).

Columns: transcript, gene, assembly, product, product_source, internal_stops, terminal_stop,
frame_flag, struct_class, evidence_class.

* product: NCBI-style name from the 2022 GETA InterProScan run (Pfam only;
  ``box_data/Reference  Genome/teff.pep.interpro.interpro_kegg``). Best hit = lowest e-value
  <= 1e-5, preferring hits integrated in InterPro. Name = "<InterPro or Pfam description> domain-containing
  protein" (UniProt/NCBI domain-naming convention); no hit -> "hypothetical protein".
  Frame-flagged transcripts get "hypothetical protein" because their Pfam hits were computed on the
  frame-offset release peptide, not on the CDS translation.
* internal_stops / terminal_stop / frame_flag: ``gene_model_integrity_v2/transcript_audit.tsv``
  (declared-phase translation of the genomic CDS; v2/v2.2 CDS are identical to v1 for every kept transcript).
* struct_class: exon/CDS path inconsistency class (``transcript_structure_followup/affected_transcripts.tsv``).
* evidence_class: R2 gene-model evidence ledger (hap1 genes only; ``gene_evidence_all.tsv.gz``).
"""
import argparse
import csv
import gzip
import re
import sys

EVALUE_MAX = 1e-5
MAX_LEN = 100

DUF_RE = re.compile(r'^(?:Domain|Protein|Family) of unknown function,? \(?((?:DUF|UPF)\d+)\)?', re.I)
STRIP_TAIL = re.compile(r'(?:[ ,-]+(?:domain|domains|region|motif|family|superfamily|protein|containing protein))+$', re.I)
BANNED = re.compile(r'\b(putative|probable|possible|potential|predicted|hypothetical|uncharacteri[sz]ed)\b', re.I)
# British -> US spellings that table2asn otherwise rewrites itself (seen in its .fixedproducts output)
US_SPELLING = [(re.compile(r'\b([Hh])aem(?=[a-z])'), r'\1em'), (re.compile(r'\b([Hh])aem\b'), r'\1eme'),
               (re.compile(r'([a-z])isation\b'), r'\1ization'), (re.compile(r'([a-z])ising\b'), r'\1izing'),
               (re.compile(r'([a-z]{3})ised\b'), r'\1ized'), (re.compile(r'([Ss])ulph'), r'\1ulf'),
               (re.compile(r'([Cc])olour'), r'\1olor')]


def americanize(d):
    for pat, rep in US_SPELLING:
        d = pat.sub(rep, d)
    return d


def product_name(desc):
    """Convert an InterPro/Pfam description into an NCBI-acceptable domain-based product name."""
    if not desc or desc == '-':
        return None
    d = re.sub(r'\s+', ' ', desc.strip()).rstrip('.;, ')
    m = DUF_RE.match(d)
    if m:
        return f'{m.group(1).upper()} domain-containing protein'
    d = BANNED.sub('', d)
    d = americanize(d).replace('_', '-')
    # table2asn discrepancy rules: 'partial' in a product is FATAL; ortholog/paralog/homolog wording is flagged
    d = re.sub(r'^partial\s+', '', d, flags=re.I)
    d = re.sub(r'\s*\b(?:paralogue and orthologue|homologue|orthologue|paralogue)\b,?', '', d, flags=re.I)
    d = re.sub(r'\s+', ' ', d).strip(' ,;-')
    d = re.sub(r'\s+', ' ', d).strip(' ,;-')
    base = STRIP_TAIL.sub('', d).strip(' ,;-')
    if not base:
        return None
    # lowercase an initial capital only for ordinary words (Protein, Zinc); keep F-box, Myb, NAC, ...
    first = base.split(' ')[0]
    if len(first) >= 4 and first.isalpha() and first[0].isupper() and first[1:].islower():
        base = base[0].lower() + base[1:]
    name = f'{base} domain-containing protein'
    return name if len(name) <= MAX_LEN else None


def best_pfam(path):
    best = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip('\n').split('\t')
            if len(f) < 9 or f[3] != 'Pfam':
                continue
            try:
                ev = float(f[8])
            except ValueError:
                continue
            if ev > EVALUE_MAX:
                continue
            ipr_desc = f[12] if len(f) > 12 and f[11] not in ('', '-') else ''
            key = (0 if ipr_desc else 1, ev)
            cur = best.get(f[0])
            if cur is None or key < cur[0]:
                best[f[0]] = (key, f[4], ipr_desc or f[5], f[11] if len(f) > 11 else '-')
    return best


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--interpro', required=True)
    ap.add_argument('--audit', required=True)
    ap.add_argument('--structure', required=True)
    ap.add_argument('--evidence', required=True)
    ap.add_argument('--out', required=True)
    a = ap.parse_args(argv)

    pf = best_pfam(a.interpro)
    struct = {}
    with open(a.structure) as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            struct[r['transcript']] = r['classification']
    evid = {}
    with gzip.open(a.evidence, 'rt') as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            evid[r['gene']] = r['class']

    n = 0
    with open(a.audit) as fh, gzip.open(a.out, 'wt') as out:
        w = csv.writer(out, delimiter='\t', lineterminator='\n')
        w.writerow(['transcript', 'gene', 'assembly', 'product', 'product_source', 'internal_stops',
                    'terminal_stop', 'frame_flag', 'struct_class', 'evidence_class'])
        for r in csv.DictReader(fh, delimiter='\t'):
            tx = r['transcript']
            frame = r['protein_match'] == 'undeclared_frame_only_match'
            prod, src = 'hypothetical protein', 'none'
            hit = pf.get(tx)
            if hit and not frame:
                name = product_name(hit[2])
                if name:
                    prod, src = name, f'{hit[1]}|{hit[3]}'
                else:
                    src = f'{hit[1]}|unusable_name'
            elif hit and frame:
                src = f'{hit[1]}|frame_flag_ignored'
            hap = 'hap1' if r['assembly'].endswith('hap1') else 'hap2'
            w.writerow([tx, r['gene'], hap, prod, src, r['internal_stops'], r['terminal_stop'], int(frame),
                        struct.get(tx, ''), evid.get(r['gene'], 'not_assessed') if hap == 'hap1' else 'not_assessed'])
            n += 1
    print(f'{n} transcripts written to {a.out}', file=sys.stderr)


if __name__ == '__main__':
    main()
