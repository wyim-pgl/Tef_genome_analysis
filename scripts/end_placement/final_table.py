#!/usr/bin/env python3
"""Per-piece action table for the G7 end-placement candidates.

Combines the curated proposal for each terminal piece (PROPOSALS below; target window in Mb on the
same haplotype, None = current neighbourhood) with measured values:
  - Hi-C, locally normalised: pairs from the piece to a 1-Mb window at the proposed location and to
    the 1-Mb core flank next to its current terminal zone (zone pieces excluded, so co-misplaced
    neighbours do not count), each as obs/exp = pairs / (piece partners x window ends / all ends)
    (hic_<ds>.windows.tsv; ds = full library if present, else interim snapshot). Line counts when
    proposed >= 5 pairs and proposed obs/exp >= 2 x current. For 'keep' and same-neighbourhood
    'reorder': current >= 5 pairs, obs/exp >= 2.
  - HiFi unique: reads (MAPQ>=20) in the piece with an SA segment (MAPQ>=20) inside the proposed
    window +/-1 Mb; line at >= 3 reads. For None targets, boundary-clipped reads whose SA lands
    within 1 Mb (same neighbourhood) are used.
  - Contig continuity: the remainder of the same raw hifiasm contig sits at the proposed location
    (AGP components.tsv), recorded in PROPOSALS.
  - Organellar: overlap with archive_preflight organellar_segments (whole-chloroplast contigs).
Independent lines = Hi-C + HiFi + continuity (sequence placement in hap2/Dabbi is listed but not
counted, per the minimum standard).
Usage: final_table.py --results R --regions regions.tsv --organellar-dir D --out final_actions.tsv
"""
import argparse
import csv
from collections import defaultdict
from pathlib import Path

H1, H2 = 'HAP1_Teff1H', 'HAP2_Teff2H'
# region_id: (action, target_seq, target_bins, continuity, sequence_support, note)
PROPOSALS = {
    'h1_2A_3p_h1tg000245l': ('relocate', H1 + '4B', (15.4, 16.4), 0, '', '4B centromeric array'),
    'h1_2A_3p_h1tg000641l': ('relocate', H1 + '4B', (15.4, 16.4), 0, '', '4B centromeric array'),
    'h1_2A_3p_h1tg000592l': ('relocate', H1 + '4B', (15.4, 16.4), 0, '', '4B centromeric array'),
    'h1_2A_3p_h1tg000609l': ('relocate', H1 + '4B', (15.4, 16.4), 0, '', '4B centromeric array'),
    'h1_2A_3p_h1tg000359l': ('relocate', H1 + '4B', (15.4, 16.4), 0, '', '4B centromeric array'),
    'h1_2A_3p_h1tg000163l': ('relocate', H1 + '7B', (18.8, 19.8), 0, '', '7B centromeric region'),
    'h1_2A_5p_h1tg000062l_1_74999': ('reorder', H1 + '2A', None, 1, 'Dabbi 2A 0-0.07 Mb', '2A 5p terminus, + orientation, before 62l_76000'),
    'h1_2A_5p_h1tg000062l_75000_75999': ('reorder', H1 + '2A', None, 1, '', 'with 62l head'),
    'h1_2A_5p_h1tg000107l_1_74999': ('relocate', H1 + '2B', (0.0, 1.0), 1, '', '2B 5p terminus before 107l_75999'),
    'h1_2A_5p_h1tg000107l_75000_75999': ('relocate', H1 + '2B', (0.0, 1.0), 1, '', 'with 107l head'),
    'h1_2A_5p_h1tg000236l_106999_199880': ('relocate', H1 + '4A', (0.0, 1.0), 0, 'Dabbi 4A 0-0.19 Mb', '4A 5p terminus'),
    'h1_2A_5p_h1tg000236l_106000_106999': ('relocate', H1 + '4A', (0.0, 1.0), 0, 'Dabbi 4A', 'with 236l'),
    'h1_2A_5p_h1tg000236l_1_105999': ('relocate', H1 + '4A', (0.0, 1.0), 0, 'Dabbi 4A 0-0.19 Mb', '4A 5p terminus'),
    'h1_2A_5p_h1tg000224l': ('relocate', H1 + '4B', (0.0, 1.0), 0, 'Dabbi 4B 0.01-0.13 Mb', '4B 5p terminus'),
    'h1_2A_5p_h1tg000256l': ('relocate', H1 + '2A', (34.809, 35.809), 0, 'hap2 2A 34.98; Dabbi 2A 35.33', '2A 3p end region'),
    'h1_2A_5p_h1tg000571l': ('remove_organellar', '', (), 0, '', 'chloroplast contig'),
    'h1_2A_5p_h1tg000028l_8777000_8782999': ('relocate', H1 + '2A', (27.6, 28.6), 1, '', 'back inside 28l (~28.1 Mb)'),
    'h1_2A_5p_h1tg000028l_8792000_8794999': ('relocate', H1 + '2A', (27.6, 28.6), 1, '', 'back inside 28l (~28.1 Mb)'),
    'h1_2A_5p_h1tg000014l_9507000_9507999': ('undetermined', '', (), 0, '', '1-kb piece'),
    'h1_10B_5p_h1tg000070l_8241000_8243999': ('relocate', H1 + '10B', (19.0075, 20.0075), 1, 'Dabbi 10B 3p end', '10B 3p terminus after 70l_8240999'),
    'h1_10B_5p_h1tg000070l_8243999_8326997': ('relocate', H1 + '10B', (19.0075, 20.0075), 1, 'Dabbi 10B 3p end', '10B 3p terminus (19.6-kb telomere)'),
    'h1_10B_5p_h1tg000030l_1_74999': ('relocate', H1 + '6B', (0.0, 1.0), 1, '', '6B 5p terminus before 30l_82999'),
    'h1_10B_5p_h1tg000030l_75000_82999': ('relocate', H1 + '6B', (0.0, 1.0), 1, '', 'with 30l head'),
    'h1_10B_5p_h1tg000046l_107000_108999': ('relocate', H1 + '10B', (4.4, 5.4), 0, 'hap2 10B 4.92; Dabbi 10B 4.61', '2-kb piece'),
    'h1_10B_5p_h1tg000070l_4752000_4752999': ('relocate', H1 + '10B', (16.0, 17.0), 1, '', 'inside 70l (~16.5 Mb)'),
    'h1_10B_3p_h1tg000053l_591999_724123': ('relocate', H1 + '10B', (10.6, 11.6), 1, 'hap2 10B 11.39; Dabbi 10B 10.99', 'next to 53l_1_590999 (11.18 Mb)'),
    'h1_10B_3p_h1tg000053l_591000_591999': ('relocate', H1 + '10B', (10.6, 11.6), 1, '', 'with 53l tail'),
    'h1_10B_3p_h1tg000591l': ('relocate', H1 + '10B', (10.6, 11.6), 0, '', '10B pericentromere'),
    'h1_10B_3p_h1tg000070l_7825000_7825999': ('reorder', H1 + '10B', None, 1, '', 'inside 70l (~19.59 Mb)'),
    'h2_4A_3p_h2tg000152l_1_105999': ('relocate', H2 + '4A', (0.0, 1.0), 0, 'Dabbi 4A 0-0.19 Mb', '4A 5p terminus'),
    'h2_4A_3p_h2tg000152l_106000_106999': ('relocate', H2 + '4A', (0.0, 1.0), 0, '', 'with 152l'),
    'h2_4A_3p_h2tg000152l_106999_199880': ('relocate', H2 + '4A', (0.0, 1.0), 0, 'Dabbi 4A 0-0.19 Mb', '4A 5p terminus'),
    'h2_4B_3p_h2tg000148l': ('relocate', H2 + '4B', (0.0, 1.0), 0, 'Dabbi 4B 0.01-0.13 Mb', '4B 5p terminus'),
    'h2_4B_3p_h2tg000091l_1_177999': ('keep', H2 + '4B', None, 1, 'hap1 4B 28.97-29.14', 'true 4B 3p end'),
    'h2_4B_3p_h2tg000091l_178000_179999': ('keep', H2 + '4B', None, 1, '', 'same contig as core'),
    'h2_6A_5p_h2tg000029l_75000_82999': ('relocate', H2 + '6B', (0.0717, 1.0717), 1, '', 'with 29l head'),
    'h2_6A_5p_h2tg000029l_1_74999': ('relocate', H2 + '6B', (0.0717, 1.0717), 1, 'hap1 30l (10B 5p in hap1)', '6B 5p terminus before 29l_82999'),
    'h2_6A_5p_h2tg000065l_8248000_8249999': ('relocate', H2 + '10B', (18.9215, 19.9215), 1, '', '10B 3p terminus'),
    'h2_6A_5p_h2tg000065l_8249999_8311579': ('relocate', H2 + '10B', (18.9215, 19.9215), 1, 'Dabbi 10B 3p end', '10B 3p terminus (telomere)'),
    'h2_6A_5p_h2tg000041l_12855999_13008741': ('keep', H2 + '6A', None, 1, 'hap1 6A 0.03-0.18', 'true 6A 5p end'),
    'h2_6A_5p_h2tg000041l_12855000_12855999': ('keep', H2 + '6A', None, 1, '', 'same contig as core'),
    'h2_10B_5p_h2tg000065l_7805000_7805999': ('relocate', H2 + '10B', (18.9215, 19.9215), 1, 'hap1/Dabbi 10B 3p end', '10B 3p terminus with the 443-kb 65l piece'),
}


def read_tsv(p):
    with open(p) as fh:
        return list(csv.DictReader(fh, delimiter='\t'))


def zones(regions):
    """candidate -> (seq, zone_start, zone_end) from term_comp regions."""
    z = {}
    for r in regions.values():
        if r['kind'] != 'term_comp':
            continue
        s, e = int(r['start']), int(r['end'])
        c = r['candidate']
        if c in z:
            z[c] = (r['seq'], min(z[c][1], s), max(z[c][2], e))
        else:
            z[c] = (r['seq'], s, e)
    return z


CURRENT_OVERRIDE = {'h2_10B_5p': 443_200}   # 443-kb 65l piece is part of the same misplaced block


def windows(regions):
    """region_id, label, seq, start, end for every term_comp with a proposal."""
    z = zones(regions)
    out = []
    for rid, r in regions.items():
        if r['kind'] != 'term_comp' or rid not in PROPOSALS:
            continue
        seq, zs, ze = z[r['candidate']]
        if r['candidate'].endswith('5p'):
            cs = CURRENT_OVERRIDE.get(r['candidate'], ze)
            out.append((rid, 'current', seq, cs, cs + 1_000_000))
        else:
            out.append((rid, 'current', seq, max(0, zs - 1_000_000), zs))
        tseq, tw = PROPOSALS[rid][1], PROPOSALS[rid][2]
        if tw:
            out.append((rid, 'proposed', tseq, int(tw[0] * 1e6), int(tw[1] * 1e6)))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--regions', required=True)
    ap.add_argument('--write-windows', help='write the Hi-C window file and exit')
    ap.add_argument('--results')
    ap.add_argument('--organellar-dir')
    ap.add_argument('--out')
    a = ap.parse_args()
    regions = {r['region_id']: r for r in read_tsv(a.regions)}
    if a.write_windows:
        with open(a.write_windows, 'w') as fh:
            fh.write('region_id\tlabel\tseq\tstart\tend\n')
            for w in windows(regions):
                fh.write('\t'.join(map(str, w)) + '\n')
        return
    res = Path(a.results)
    org = []
    for h, p in (('hap1', 'HAP1_'), ('hap2', 'HAP2_')):
        for r in read_tsv(Path(a.organellar_dir) / f'{h}.organellar_segments.tsv'):
            org.append((p + r['seqid'], int(r['start']), int(r['end'])))
    win, wds = {}, {}
    for asm, dss in (('h1', ('hap1', 'hap1_interim')), ('h2', ('hap2', 'hap2_interim'))):
        for ds in dss:
            f = res / f'hic_{ds}.windows.tsv'
            if f.exists():
                for r in read_tsv(f):
                    if not r['region_id'].startswith(asm + '_'):
                        continue  # the window file lists both haplotypes; keep this assembly's rows
                    n, c, we, te = (int(r[k]) for k in ('region_partner_pairs', 'pairs_to_window', 'window_ends', 'total_ends'))
                    e = n * we / te if te else 0
                    win[(r['region_id'], r['label'])] = (c, c / e if e else 0.0, n)
                wds[asm] = ds
                break
    sa = defaultdict(lambda: defaultdict(int))
    near = defaultdict(int)
    for asm in ('h1', 'h2'):
        for r in read_tsv(res / f'hifi_{asm}.sa.tsv'):
            if r['dest_seq'] != '-':
                sa[r['region_id']][(r['dest_seq'], int(r['dest_mb']))] += int(r['n'])
        for r in read_tsv(res / f'hifi_{asm}.boundary.tsv'):
            near[r['region_id']] += int(r['sa_same_neighbourhood'])
    rows = []
    for rid, reg in regions.items():
        if reg['kind'] != 'term_comp':
            continue
        s, e = int(reg['start']), int(reg['end'])
        organellar = any(q == reg['seq'] and x < e and y > s and (min(y, e) - max(x, s)) >= 0.5 * (e - s)
                         for q, x, y in org)
        action, tseq, tw, cont, seqsup, note = PROPOSALS.get(rid, ('undetermined', '', None, 0, '', 'no proposal'))
        if organellar:
            action, tseq, tw, cont, note = ('remove_organellar', '', None, 0,
                                            'whole chloroplast contig scaffolded into chromosome (archive_preflight)')
        cur = win.get((rid, 'current'), (0, 0.0, 0))
        pro = win.get((rid, 'proposed'), (0, 0.0, 0))
        if action == 'keep' or (action == 'reorder' and not tw):
            hic_line = int(cur[0] >= 5 and cur[1] >= 2)   # belongs in its current neighbourhood
        elif tw:
            hic_line = int(pro[0] >= 5 and pro[1] >= 2 * cur[1])
        else:
            hic_line = 0
        if tw:
            lo, hi = int(tw[0]) - 1, int(tw[1]) + 1
            hifi_n = sum(v for (q, mb), v in sa[rid].items() if q == tseq and lo <= mb <= hi)
        else:
            hifi_n = near[rid]
        hifi_line = int(hifi_n >= 3)
        lines = hic_line + hifi_line + cont if action in ('relocate', 'reorder', 'keep') else 0
        short = lambda x: x.replace(H1, 'h1:').replace(H2, 'h2:')
        target = f'{short(tseq)} {tw[0]}-{tw[1]} Mb' if tw else (f'{short(tseq)} current neighbourhood' if tseq else '-')
        rows.append(dict(region_id=rid, asm=reg['asm'], candidate=reg['candidate'], piece_bp=e - s,
                         action=action, target=target, note=note,
                         hic_dataset=wds.get(reg['asm'], 'NA'), hic_partner_pairs=cur[2],
                         hic_proposed_pairs=pro[0], hic_proposed_oe=f'{pro[1]:.1f}',
                         hic_current_flank_pairs=cur[0], hic_current_flank_oe=f'{cur[1]:.1f}',
                         hic_line=hic_line, hifi_reads_to_target=hifi_n, hifi_line=hifi_line,
                         contig_continuity=cont, sequence_support=seqsup or '-',
                         independent_lines=lines, organellar=int(organellar)))
    with open(a.out, 'w') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


if __name__ == '__main__':
    main()
