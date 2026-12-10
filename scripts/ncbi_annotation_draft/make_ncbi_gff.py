#!/usr/bin/env python3
"""Write a derived, NCBI-style GFF3 (table2asn input) from a lifted GETA GFF3. The source file is only read.

Python >= 3.7 (runs inside GA.sif on pronghorn). Changes relative to the source:
  * keeps gene / mRNA / exon / CDS; drops intron and UTR rows (table2asn derives them) and the GETA-specific
    attributes (augustus_*, integrity, intronSupport, source, score column);
  * gene: placeholder ``locus_tag`` (<PREFIX>_NNNNNN, step 10, in FASTA-order x start order); Note carries the
    GETA ID and the R2 gene-model evidence class;
  * mRNA / CDS: ``product`` (from build_tables.py), ``transcript_id`` / ``protein_id`` as gnl|<PREFIX>|<id>;
  * transcripts whose declared-phase CDS translation has internal stops (incl. all 77 frame-flagged ones):
    mRNA and CDS ``pseudo=true`` with a Note; the gene is ``pseudo=true`` when none of its transcripts is coding;
  * transcripts without a terminal stop: 3' partial (end_range / start_range) on CDS and mRNA;
  * exon/CDS path inconsistency (1,965-gene structural flag): Note on the mRNA only.
"""
import argparse
import collections
import csv
import gzip
import json
from urllib.parse import quote

KEEP = ('gene', 'mRNA', 'exon', 'CDS')


def enc(v):
    return quote(str(v), safe=" /:|()[]'+.-_>*<")


def attrs_str(pairs):
    # start_range / end_range are GFF3 multi-value attributes: their comma must stay literal
    return ';'.join('%s=%s' % (k, v if k in ('start_range', 'end_range') else enc(v))
                    for k, v in pairs if v not in (None, ''))


def parse_attrs(s):
    out = {}
    for kv in s.strip().split(';'):
        if '=' in kv:
            k, v = kv.split('=', 1)
            out[k] = v
    return out


def load_side(path, hap):
    side = {}
    with gzip.open(path, 'rt') as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            if r['assembly'] == hap:
                side[r['transcript']] = r
    return side


def read_gff(path):
    genes = collections.OrderedDict()   # gene_id -> dict(row, txs: OrderedDict tx -> {row, exon, CDS})
    tx2gene = {}
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith('#'):
                continue
            f = line.rstrip('\n').split('\t')
            if f[2] not in KEEP:
                continue
            a = parse_attrs(f[8])
            if f[2] == 'gene':
                genes[a['ID']] = {'row': f, 'txs': collections.OrderedDict()}
            elif f[2] == 'mRNA':
                tx2gene[a['ID']] = a['Parent']
                genes[a['Parent']]['txs'][a['ID']] = {'row': f, 'exon': [], 'CDS': []}
            else:
                for p in a['Parent'].split(','):
                    genes[tx2gene[p]]['txs'][p][f[2]].append(f)
    return genes


def fai_order(path):
    order = {}
    with open(path) as fh:
        for i, line in enumerate(fh):
            order[line.split('\t')[0]] = i
    return order


def row(f, ftype, pairs, phase='.'):
    return '\t'.join([f[0], 'GETA', ftype, f[3], f[4], '.', f[6], phase, attrs_str(pairs)])


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--gff', required=True)
    ap.add_argument('--fai', required=True)
    ap.add_argument('--side', required=True)
    ap.add_argument('--hap', required=True, choices=['hap1', 'hap2'])
    ap.add_argument('--prefix', required=True, help='placeholder locus_tag prefix, e.g. PLACEHOLDH1')
    ap.add_argument('--out-gff', required=True)
    ap.add_argument('--out-xwalk', required=True)
    ap.add_argument('--out-src', required=True)
    ap.add_argument('--out-stats', required=True)
    a = ap.parse_args(argv)

    side = load_side(a.side, a.hap)
    genes = read_gff(a.gff)
    order = fai_order(a.fai)
    ordered = sorted(genes, key=lambda g: (order[genes[g]['row'][0]], int(genes[g]['row'][3]), g))

    st = collections.Counter()
    missing = []
    with open(a.out_gff, 'w') as out, open(a.out_xwalk, 'w') as xw:
        out.write('##gff-version 3\n')
        xw.write('geta_gene_id\tlocus_tag\tseqid\tstart\tend\tstrand\tn_mRNA\tn_pseudo_mRNA\tgene_pseudo\t'
                  'evidence_class\tproducts\n')
        for i, gid in enumerate(ordered, 1):
            g = genes[gid]
            lt = '%s_%06d' % (a.prefix, i * 10)
            info = {}
            for tid in g['txs']:
                s = side.get(tid)
                if s is None:
                    missing.append(tid)
                    s = {'product': 'hypothetical protein', 'internal_stops': '0', 'terminal_stop': '1',
                         'frame_flag': '0', 'struct_class': '', 'evidence_class': 'not_assessed'}
                info[tid] = s
            pseudo_tx = {t for t, s in info.items() if s['internal_stops'] != '0'}
            gene_pseudo = len(pseudo_tx) == len(info)
            evc = next(iter(info.values()))['evidence_class'] if info else 'not_assessed'
            gnote = ['GETA model ID %s' % gid,
                     'gene-model evidence class (RNA-seq junctions/homology/Helixer ledger, hap1 only): %s' % evc]
            gpairs = [('ID', gid), ('locus_tag', lt)]
            if gene_pseudo:
                gpairs.append(('pseudo', 'true'))
                gnote.append('all annotated CDS have internal stop codons in the declared frame')
            single = len(info) == 1
            partial3 = [t for t, s in info.items() if s['terminal_stop'] == '0' and t not in pseudo_tx]
            fg = list(g['row'])
            # mechanical: gene / mRNA spans = extent of their exon+CDS children (table2asn derives the mRNA
            # location from exons; GETA gene/mRNA rows sometimes extend beyond every child -> FEATURE_LOCATION_CONFLICT)
            ext = []
            for tid, t in g['txs'].items():
                kids = t['exon'] + t['CDS']
                if kids:
                    lo, hi = min(int(k[3]) for k in kids), max(int(k[4]) for k in kids)
                    if (str(lo), str(hi)) != (t['row'][3], t['row'][4]):
                        st['mRNA_span_trimmed'] += 1
                        t['row'] = t['row'][:3] + [str(lo), str(hi)] + t['row'][5:]
                    ext.append((lo, hi))
            if ext:
                lo, hi = min(e[0] for e in ext), max(e[1] for e in ext)
                if (str(lo), str(hi)) != (fg[3], fg[4]):
                    st['gene_span_trimmed'] += 1
                    fg[3], fg[4] = str(lo), str(hi)
            if single and partial3:
                gpairs.append(('end_range', '%s,.' % fg[4]) if fg[6] == '+' else ('start_range', '.,%s' % fg[3]))
            gpairs.append(('Note', '; '.join(gnote)))
            out.write(row(fg, 'gene', gpairs) + '\n')
            st['genes'] += 1
            st['genes_pseudo'] += gene_pseudo
            st['evidence_' + evc] += 1
            for tid, t in g['txs'].items():
                s = info[tid]
                tf = t['row']
                is_pseudo = tid in pseudo_tx
                notes = []
                if s['frame_flag'] == '1':
                    notes.append('release peptide matched an undeclared reading frame (QC frame flag)')
                if is_pseudo:
                    notes.append('declared-frame CDS translation has %s internal stop codon(s)' % s['internal_stops'])
                if s['struct_class']:
                    notes.append('exon structure and CDS path disagree (%s)' % s['struct_class'])
                tpairs = [('ID', tid), ('Parent', gid)]
                cpairs_extra = []
                if is_pseudo:
                    tpairs.append(('pseudo', 'true'))
                    cpairs_extra.append(('pseudo', 'true'))
                    st['mRNA_pseudo'] += 1
                else:
                    tpairs += [('product', s['product']), ('transcript_id', 'gnl|%s|%s' % (a.prefix, tid)),
                               ('protein_id', 'gnl|%s|%s.p' % (a.prefix, tid))]
                part = None
                if tid in partial3:
                    part = ('end_range', '%s,.' % tf[4]) if tf[6] == '+' else ('start_range', '.,%s' % tf[3])
                    st['mRNA_partial3'] += 1
                if part:
                    tpairs.append(part)
                if notes:
                    tpairs.append(('Note', '; '.join(notes)))
                out.write(row(tf, 'mRNA', tpairs) + '\n')
                st['mRNA'] += 1
                st['mRNA_struct_flag'] += bool(s['struct_class'])
                st['mRNA_frame_flag'] += s['frame_flag'] == '1'
                st['mRNA_hypothetical'] += (s['product'] == 'hypothetical protein' and not is_pseudo)
                for k, e in enumerate(sorted(t['exon'], key=lambda r: int(r[3])), 1):
                    out.write(row(e, 'exon', [('ID', '%s.exon%d' % (tid, k)), ('Parent', tid)]) + '\n')
                cds = sorted(t['CDS'], key=lambda r: int(r[3]))
                for k, c in enumerate(cds, 1):
                    cp = [('ID', '%s.cds' % tid), ('Parent', tid)]
                    if is_pseudo:
                        cp += cpairs_extra
                        if notes:
                            cp.append(('Note', '; '.join(notes)))
                    else:
                        cp += [('product', s['product']), ('protein_id', 'gnl|%s|%s.p' % (a.prefix, tid)),
                               ('transcript_id', 'gnl|%s|%s' % (a.prefix, tid))]
                    if part and ((tf[6] == '+' and k == len(cds)) or (tf[6] == '-' and k == 1)):
                        cp.append(('end_range', '%s,.' % c[4]) if tf[6] == '+' else ('start_range', '.,%s' % c[3]))
                    out.write(row(c, 'CDS', cp, phase=c[7]) + '\n')
            prods = sorted({info[t]['product'] for t in info if t not in pseudo_tx})
            xw.write('\t'.join(map(str, [gid, lt, fg[0], fg[3], fg[4], fg[6], len(info), len(pseudo_tx),
                                         int(gene_pseudo), evc, ' | '.join(prods)])) + '\n')

    with open(a.out_src, 'w') as fh:
        fh.write('Sequence_ID\tchromosome\n')
        for seq in sorted(order, key=order.get):
            if seq.startswith('Teff'):
                fh.write('%s\t%s\n' % (seq, seq[6:]))
    st['side_missing'] = len(missing)
    with open(a.out_stats, 'w') as fh:
        json.dump({'counts': dict(st), 'missing_examples': missing[:20], 'prefix': a.prefix,
                   'source_gff': a.gff}, fh, indent=1, sort_keys=True)
    print(json.dumps(dict(st), sort_keys=True))


if __name__ == '__main__':
    main()
