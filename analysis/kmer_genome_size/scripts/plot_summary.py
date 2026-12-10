#!/usr/bin/env python3
"""Summary figure: HiFi k=21 spectrum and 1C size estimates (values from README tables)."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def H(p):
    return dict(tuple(map(int, l.split())) for l in open(p))


raw, nuc = H('histograms/hifi21.nz.hist'), H('histograms/hifi21_nuc.nz.hist')
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
x = range(1, 121)
ax[0].plot(x, [raw.get(i, 0) / 1e6 for i in x], color='#999999', lw=3, label='HiFi k=21, all k-mers')
ax[0].plot(x, [nuc.get(i, 0) / 1e6 for i in x], color='#4C72B0', lw=1.2,
           label='organellar k-mers removed\n(differs only at high multiplicity)')
ax[0].axvline(17.5, ls=':', c='k', lw=.8)
ax[0].axvline(35, ls=':', c='k', lw=.8)
ax[0].text(19, 26, '1 copy per 1C\n(~17.5-18.3x)', fontsize=8)
ax[0].text(36, 6, '2 copies per 1C\n(A/B-shared)', fontsize=8)
ax[0].set_ylim(0, 30)
ax[0].set_xlabel('k-mer multiplicity')
ax[0].set_ylabel('distinct k-mers (millions)')
ax[0].legend(frameon=False, fontsize=8, loc='center right')
ax[0].set_title('a  PI-494237 HiFi k-mer spectrum', loc='left', fontsize=10)
est = [('HiFi k21 GS p=2 (all k-mers)', 565.8, 576.2), ('HiFi k21 GS p=2 nuclear', 525.3, 535.0),
       ('HiFi k31 GS p=2 nuclear', 524.0, 534.7), ('HiFi k21 GS p=4 nuclear (2 x monoploid)', 536.6, 557.0),
       ('HiFi k21 sum/coverage nuclear', 536.6, 559.3), ('Hi-C k21 GS p=2 nuclear', 547.6, 549.7),
       ('Hi-C k21 GS p=4 nuclear (2 x monoploid)', 549.1, 551.1), ('Hi-C k21 sum/coverage nuclear', 563.8, 563.8)]
for i, (n, a, b) in enumerate(est):
    ax[1].plot([a, b], [i, i], lw=5, c='#55A868' if 'Hi-C' in n else '#4C72B0', solid_capstyle='butt')
    ax[1].plot([(a + b) / 2], [i], 'k|')
ax[1].set_yticks(range(len(est)))
ax[1].set_yticklabels([e[0] for e in est], fontsize=8)
ax[1].set_ylim(len(est) - 0.5, -1.6)
for v, l, c in [(566.31, 'hap1 566.3', '#DD8452'), (622, 'FCM Dabbi 622', '#8172B3'), (730, 'cited ~730', '#C44E52')]:
    ax[1].axvline(v, c=c, ls='--', lw=1)
    ax[1].text(v + 2, -1.5, l, fontsize=7, color=c, va='top')
ax[1].set_xlim(500, 760)
ax[1].set_xlabel('1C genome size (Mb)')
ax[1].set_title('b  k-mer 1C estimates vs assembly and flow cytometry', loc='left', fontsize=10)
for a in ax:
    for s in ['top', 'right']:
        a.spines[s].set_visible(False)
fig.tight_layout()
fig.savefig('kmer_genome_size_summary.png', dpi=200)
