#!/usr/bin/env python3
"""Exact gene / transcript counts per candidate G3 release policy on the final assembly (hap1 v2, hap2 v2.2).

Every count is given twice: with and without the 31 MITO unplaced contigs (hap1 30, hap2 1;
analysis/mito_contigs/contig_evidence.tsv class MITO, quarantine Q24.8) that are to be removed at release.
Inputs: analysis/ncbi_annotation_draft/{hap1,hap2}/mrna_ids.tsv.gz (mRNA -> gene, from the derived GFF, i.e. the
final lifted annotation with organellar and withheld models already absent), inputs/tx_annotation.tsv.gz and the
v2 DESeq2 tables (analysis/rna_v2/de_simple_v2). Writes policy_counts.tsv and de_exposure.tsv.
Transcript flags: pseudo = declared-frame internal stop (incl. all frame-flagged), struct = exon/CDS path
inconsistency; clean = neither. Evidence class (hap1 only) from the R2 ledger.
"""
import collections
import csv
import gzip
from pathlib import Path

R = Path(__file__).resolve().parents[2]
D = R / 'analysis/ncbi_annotation_draft'


def load():
    side = {}
    with gzip.open(D / 'inputs/tx_annotation.tsv.gz', 'rt') as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            side[r['transcript']] = r
    out = {}
    for hap in ('hap1', 'hap2'):
        genes = collections.defaultdict(list)
        with gzip.open(D / hap / 'mrna_ids.tsv.gz', 'rt') as fh:
            for line in fh:
                tx, g = line.rstrip('\n').split('\t')
                genes[g].append(side[tx])
        out[hap] = genes
    return out


def mito_genes():
    mito = set()
    with open(R / 'analysis/mito_contigs/contig_evidence.tsv') as fh:
        rows = csv.DictReader((line for line in fh if not line.startswith('#')), delimiter='\t')
        for r in rows:
            if r['class'] == 'MITO':
                mito.add(r['seqid'].split('_', 1)[1] if r['seqid'].startswith('HAP') else r['seqid'])
    genes = set()
    for hap in ('hap1', 'hap2'):
        with gzip.open(D / hap / 'locus_tag_crosswalk.tsv.gz', 'rt') as fh:
            for r in csv.DictReader(fh, delimiter='\t'):
                if r['seqid'] in mito:
                    genes.add(r['geta_gene_id'])
    return genes


def classify(txs):
    pseudo = [t['internal_stops'] != '0' for t in txs]
    struct = [bool(t['struct_class']) for t in txs]
    frame = [t['frame_flag'] == '1' for t in txs]
    clean = [not p and not s for p, s in zip(pseudo, struct)]
    return {'n_tx': len(txs), 'n_pseudo': sum(pseudo), 'n_struct': sum(struct), 'n_frame': sum(frame),
            'n_clean': sum(clean), 'n_coding': sum(not p for p in pseudo),
            'evidence': txs[0]['evidence_class']}


def main():
    data = load()
    rows = []
    gene_cls = {}
    mito = mito_genes()
    for (hap, genes), scope in [(kv, sc) for kv in data.items() for sc in ('with_mito', 'without_mito')]:
        c = {g: classify(t) for g, t in genes.items() if scope == 'with_mito' or g not in mito}
        if scope == 'with_mito':
            gene_cls.update(c)
        G = len(c)
        T = sum(v['n_tx'] for v in c.values())
        coding_g = [g for g, v in c.items() if v['n_coding'] > 0]
        clean_g = [g for g, v in c.items() if v['n_clean'] > 0]
        contra = {g for g, v in c.items() if v['evidence'] == 'contradicted'}

        def add(policy, metric, value):
            rows.append([hap, scope, policy, metric, value])
        add('all', 'genes', G)
        add('all', 'mRNA', T)
        add('all', 'genes_all_tx_pseudo', sum(1 for v in c.values() if v['n_coding'] == 0))
        add('all', 'genes_any_tx_pseudo', sum(1 for v in c.values() if v['n_pseudo'] > 0))
        add('all', 'mRNA_pseudo_internal_stop', sum(v['n_pseudo'] for v in c.values()))
        add('all', 'mRNA_frame_flag', sum(v['n_frame'] for v in c.values()))
        add('all', 'genes_frame_flag', sum(1 for v in c.values() if v['n_frame'] > 0))
        add('all', 'mRNA_struct_flag', sum(v['n_struct'] for v in c.values()))
        add('all', 'genes_struct_flag', sum(1 for v in c.values() if v['n_struct'] > 0))
        add('all', 'genes_struct_flag_no_clean_alternative',
            sum(1 for v in c.values() if v['n_struct'] > 0 and v['n_clean'] == 0 and v['n_coding'] > 0))
        for cls in ('supported', 'unresolved', 'contradicted', 'not_assessed'):
            add('all', 'genes_evidence_' + cls, sum(1 for v in c.values() if v['evidence'] == cls))
        # P1 full flagged set: every gene; proteins only from non-pseudo CDS
        add('P1_full_flagged', 'genes', G)
        add('P1_full_flagged', 'genes_with_protein', len(coding_g))
        add('P1_full_flagged', 'mRNA', T)
        add('P1_full_flagged', 'proteins', sum(v['n_coding'] for v in c.values()))
        # catalogue v1 rule (no structural filter), re-counted on the final assembly
        add('v1_rule_on_final', 'genes', len(coding_g))
        # P2 screened: clean transcripts only
        add('P2_screened', 'genes', len(clean_g))
        add('P2_screened', 'mRNA', sum(v['n_clean'] for v in c.values()))
        add('P2_screened', 'genes_removed', G - len(clean_g))
        if hap == 'hap1':
            p2b = [g for g in clean_g if g not in contra]
            add('P2b_screened_minus_contradicted', 'genes', len(p2b))
            add('P2b_screened_minus_contradicted', 'mRNA', sum(c[g]['n_clean'] for g in p2b))
            add('P2b_screened_minus_contradicted', 'genes_removed', G - len(p2b))
    with open(D / 'policy_counts.tsv', 'w') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(['assembly', 'scope', 'policy', 'metric', 'value'])
        w.writerows(rows)

    # RNA-seq exposure: T3 DE (padj < 0.05, |LFC| >= 1) and tested genes, v2 DESeq2 tables (hap1 genes)
    ex = []
    for geno in ('D', 'P37', 'P55'):
        tested, de = set(), set()
        with open(R / f'analysis/rna_v2/de_simple_v2/DE_simple_{geno}.csv') as fh:
            for r in csv.DictReader(fh):
                tested.add(r['gene'])
                if r['padj_T3'] not in ('NA', '') and float(r['padj_T3']) < 0.05 and abs(float(r['lfc_T3'])) >= 1:
                    de.add(r['gene'])
        cats = {
            'all_tx_pseudo': lambda v: v['n_coding'] == 0,
            'not_in_P2_screened': lambda v: v['n_clean'] == 0,
            'contradicted': lambda v: v['evidence'] == 'contradicted',
            'not_in_P2b': lambda v: v['n_clean'] == 0 or v['evidence'] == 'contradicted',
        }
        for g in mito:
            if g in gene_cls:
                gene_cls[g]['mito'] = True
        cats['on_MITO_contig'] = lambda v: v.get('mito', False)
        missing = sum(1 for g in tested if g not in gene_cls)
        for name, f in cats.items():
            ex.append([geno, name, sum(1 for g in tested if g in gene_cls and f(gene_cls[g])), len(tested),
                       sum(1 for g in de if g in gene_cls and f(gene_cls[g])), len(de), missing])
    with open(D / 'de_exposure.tsv', 'w') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(['genotype', 'category', 'tested_in_category', 'tested_total', 'T3_DE_in_category',
                    'T3_DE_total', 'tested_not_in_final_gff'])
        w.writerows(ex)
    for r in rows:
        print(*r, sep='\t')
    for r in ex:
        print(*r, sep='\t')


if __name__ == '__main__':
    main()
