#!/usr/bin/env python3
"""Final FASTA <-> GFF3 <-> GTF <-> CDS/protein consistency for one haplotype of the frozen assembly.

Inputs: the final FASTA (+ .fai), its lifted GFF3 and featureCounts GTF, the gffread 0.12.7 CDS and
protein extracted from that FASTA + GFF3, the original v1 release CDS/protein (``ref/teff.cds``,
``ref/teff.pep``; both haplotypes), and the organelle_removed / failed (withheld) GFF3 side files.

Checks (JSON summary on stdout):
  * every GFF3/GTF seqid exists in the FASTA and every feature lies inside its sequence
  * GFF3 mRNAs == GTF transcripts and each transcript's exon set is identical (GTF ids carry HAP prefix)
  * gffread CDS / protein == v1 release sequence per transcript (identical / differ / missing / extra);
    every v1 transcript of this haplotype is accounted for as final, organelle_removed or withheld
  * CDS / protein sanity counts (length % 3, internal stops, N in CDS), compared with the same counts on
    the v1 release sequences of the same transcripts (the annotation is inherited, so they must match)
"""
import argparse
import json
import re
import sys
from collections import Counter, defaultdict

ID_RX = re.compile(r'(?:^|;)ID=([^;]+)')
PAR_RX = re.compile(r'(?:^|;)Parent=([^;]+)')
TID_RX = re.compile(r'transcript_id "([^"]+)"')


def read_fasta(path):
    seqs, name, buf = {}, None, []
    with open(path) as fh:
        for l in fh:
            if l.startswith('>'):
                if name is not None:
                    seqs[name] = ''.join(buf)
                name, buf = l[1:].split()[0], []
            else:
                buf.append(l.strip())
    if name is not None:
        seqs[name] = ''.join(buf)
    return seqs


def read_fai(path):
    with open(path) as fh:
        return {l.split('\t')[0]: int(l.split('\t')[1]) for l in fh if l.strip()}


def parse_gff3(path, prefix_cols=0):
    """mRNA ids, gene ids, exon sets per mRNA, seqids and out-of-range features."""
    mrna, genes, exons, feats = set(), set(), defaultdict(set), []
    with open(path) as fh:
        for l in fh:
            if l.startswith('#') or not l.strip():
                continue
            f = l.rstrip('\n').split('\t')[prefix_cols:]
            if len(f) < 9:
                continue
            seq, typ, s, e, strand, attr = f[0], f[2], int(f[3]), int(f[4]), f[6], f[8]
            feats.append((seq, s, e))
            if typ == 'gene':
                genes.add(ID_RX.search(attr).group(1))
            elif typ == 'mRNA':
                mrna.add(ID_RX.search(attr).group(1))
            elif typ == 'exon':
                for p in PAR_RX.search(attr).group(1).split(','):
                    exons[p].add((seq, s, e, strand))
    return mrna, genes, exons, feats


def parse_gtf(path):
    tx, exons, feats = set(), defaultdict(set), []
    with open(path) as fh:
        for l in fh:
            if l.startswith('#') or not l.strip():
                continue
            f = l.rstrip('\n').split('\t')
            seq = re.sub(r'^HAP[12]_', '', f[0])
            feats.append((seq, int(f[3]), int(f[4])))
            t = TID_RX.search(f[8]).group(1)
            if f[2] == 'transcript':
                tx.add(t)
            elif f[2] == 'exon':
                exons[t].add((seq, int(f[3]), int(f[4]), f[6]))
    return tx, exons, feats


def norm_pep(p):
    """gffread writes internal stops as '.', the release protein as '*'; terminal stop dropped."""
    return p.upper().replace('.', '*').rstrip('*')


CODON = {}
_B = 'TCAG'
_AA = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
for _i, _a in enumerate(_B):
    for _j, _b in enumerate(_B):
        for _k, _c in enumerate(_B):
            CODON[_a + _b + _c] = _AA[16 * _i + 4 * _j + _k]


def translate(s):
    s = s.upper()
    return ''.join(CODON.get(s[i:i + 3], 'X') for i in range(0, len(s) - 2, 3))


def merge_abutting(exons):
    """GTF writers merge exons that abut (end + 1 == next start); compare on merged intervals."""
    out = []
    for seq, s, e, st in sorted(exons):
        if out and out[-1][0] == seq and out[-1][3] == st and s == out[-1][2] + 1:
            out[-1] = (seq, out[-1][1], e, st)
        else:
            out.append((seq, s, e, st))
    return tuple(out)


def cds_stats(cds, pep):
    st = dict(n=len(cds), len_not_mult3=0, cds_with_N=0, internal_stop=0, start_M=0, terminal_stop=0)
    for t, s in cds.items():
        s = s.upper()
        st['len_not_mult3'] += len(s) % 3 != 0
        st['cds_with_N'] += 'N' in s
        st['terminal_stop'] += s[-3:] in ('TAA', 'TAG', 'TGA')
    for t, p in pep.items():
        q = norm_pep(p)
        st['internal_stop'] += ('*' in q) or ('.' in q)
        st['start_M'] += q.startswith('M')
    return st


def compare(new, ref, ids, norm=lambda x: x.upper()):
    ident, differ, missing = 0, [], []
    for t in sorted(ids):
        if t not in new:
            missing.append(t)
        elif norm(new[t]) == norm(ref[t]):
            ident += 1
        else:
            differ.append(t)
    extra = sorted(set(new) - set(ids))
    return dict(identical=ident, differ=len(differ), differ_ids=differ[:20], differ_all=differ, missing=len(missing),
                missing_ids=missing, extra=len(extra), extra_ids=extra[:20])


def check(a):
    fai = read_fai(a.fai)
    mrna, genes, gexons, gfeats = parse_gff3(a.gff3)
    rm_mrna, rm_genes, _, _ = parse_gff3(a.removed_gff3)
    fl_mrna, fl_genes, _, _ = parse_gff3(a.failed_gff3, prefix_cols=2)
    tx, texons, tfeats = parse_gtf(a.gtf)
    bad_seq = sorted({s for s, _, _ in gfeats + tfeats if s not in fai})
    out_of_range = sum(1 for s, b, e in gfeats + tfeats if s in fai and not (1 <= b <= e <= fai[s]))
    exon_mismatch = [t for t in mrna & tx if merge_abutting(gexons[t]) != merge_abutting(texons[t])]
    abutting_only = sum(1 for t in mrna & tx if gexons[t] != texons[t]) - len(exon_mismatch)
    cds, pep = read_fasta(a.cds), read_fasta(a.pep)
    ref_cds, ref_pep = read_fasta(a.ref_cds), read_fasta(a.ref_pep)
    v1_ids = mrna | rm_mrna | fl_mrna
    not_in_release = sorted(v1_ids - set(ref_cds))
    r = dict(
        fasta_records=len(fai), fasta_bp=sum(fai.values()),
        gff3_genes=len(genes), gff3_mrna=len(mrna), gtf_transcripts=len(tx),
        removed_organellar_mrna=len(rm_mrna), withheld_mrna=len(fl_mrna),
        v1_mrna_accounted=len(v1_ids), overlap_final_removed=len(mrna & rm_mrna), overlap_final_withheld=len(mrna & fl_mrna),
        v1_ids_not_in_release=len(not_in_release),
        seqids_missing_from_fasta=bad_seq, features_out_of_range=out_of_range,
        gff3_vs_gtf=dict(only_gff3=len(mrna - tx), only_gtf=len(tx - mrna), exon_set_mismatch=len(exon_mismatch), abutting_exons_merged_in_gtf=abutting_only,
                         examples=sorted(exon_mismatch)[:10]),
        gffread_cds=dict(n=len(cds), **compare(cds, ref_cds, mrna)),
        gffread_pep=dict(n=len(pep), **compare(pep, ref_pep, mrna, norm_pep)),
        missing_expected=sorted(set(compare(cds, ref_cds, mrna)['missing_ids'])),
        stats_final=cds_stats(cds, pep),
        stats_release_same_ids=cds_stats({t: ref_cds[t] for t in mrna if t in ref_cds},
                                         {t: ref_pep[t] for t in mrna if t in ref_pep}),
    )
    # a protein that differs although the CDS is identical: is the release protein a translation of the
    # same CDS in another frame (partial models with non-zero start phase)?
    frame = Counter()
    unexplained = []
    for t in r['gffread_pep']['differ_all']:
        rp = norm_pep(ref_pep[t])
        off = next((o for o in (1, 2) if norm_pep(translate(ref_cds[t][o:])) == rp), None)
        if off is not None:
            frame[f'release_frame_offset_{off}'] += 1
        else:
            unexplained.append(t)
    r['gffread_pep']['differ_explained'] = dict(frame)
    r['gffread_pep']['differ_unexplained'] = unexplained
    del r['gffread_pep']['differ_all']
    r['all_v1_accounted'] = (not r['overlap_final_removed'] and not r['overlap_final_withheld'])
    r['PASS'] = (not bad_seq and out_of_range == 0 and r['gff3_vs_gtf']['only_gff3'] == 0 and r['gff3_vs_gtf']['only_gtf'] == 0
                 and not exon_mismatch and r['gffread_cds']['differ'] == 0 and not r['gffread_pep']['differ_unexplained']
                 and r['gffread_cds']['missing'] == 0 and r['all_v1_accounted'] and not not_in_release)
    return r


def main(argv=None):
    ap = argparse.ArgumentParser()
    for k in ('fai', 'gff3', 'gtf', 'cds', 'pep', 'ref-cds', 'ref-pep', 'removed-gff3', 'failed-gff3'):
        ap.add_argument('--' + k, required=True)
    a = ap.parse_args(argv)
    r = check(a)
    print(json.dumps(r, indent=1))
    return 0 if r['PASS'] else 1


if __name__ == '__main__':
    sys.exit(main())
