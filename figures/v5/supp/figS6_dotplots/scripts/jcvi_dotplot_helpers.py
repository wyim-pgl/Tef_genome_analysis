"""Shared helpers for the v5.1 jcvi dotplots (Fig. S6): BED readers, hap1 chromosome ordering, and 8-pt axis
decoration (chromosome strip + one-line labels) replacing jcvi's figure-scaled labels.
Extracted 2026-11-23 from the retired figS7_dotplots.py (scripts/RETIRED_DO_NOT_USE/)."""
import gzip
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE.parents[1]))
from matplotlib import transforms  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
import style_v5 as S  # noqa: E402

OTHER_AXIS = {"dabbi": "Dabbi", "ecurv": "E. curvula", "oth": "O. thomaeum", "zjn": "Z. japonica",
              "sbi": "S. bicolor", "osa": "O. sativa"}
ITALIC = {"ecurv", "oth", "zjn", "sbi", "osa"}
CHAR_W_MM, LINE_H_MM = 1.65, 3.1      # 8-pt Arial digit width / line height (label collision test)


# ---------------------------------------------------------------- inputs
def read_bed(fn):
    op = gzip.open if str(fn).endswith(".gz") else open
    with op(fn, "rt") as fh:
        return [l.rstrip("\n").split("\t") for l in fh if l.strip() and not l.startswith("#")]


def teff_chr(seqid):
    """Teff1H3B -> (3, 'B')"""
    m = re.fullmatch(r"Teff1H(\d+)([AB])", seqid)
    return int(m.group(1)), m.group(2)


def teff_key(b):
    n, sg = teff_chr(b.seqid)
    return ("AB".index(sg), n, b.start, b.accn)


def other_label(pid, seqid):
    """Short chromosome label, or None for contigs/scaffolds (not labelled individually)."""
    if pid == "dabbi":
        m = re.fullmatch(r"(\d+)([AB])", seqid)
        return m.group(1) if m else None
    if pid == "ecurv":
        return seqid if seqid.isdigit() else None
    if pid == "oth":
        m = re.fullmatch(r"Chromosome_(\d+)", seqid)
        return m.group(1) if m else None
    if pid in ("sbi", "osa"):
        m = re.fullmatch(r"[Cc]hr0*(\d+)", seqid)
        return m.group(1) if m else None
    return None


def other_key_fn(pid):
    def key(b):
        lab = other_label(pid, b.seqid)
        if pid == "dabbi":
            m = re.fullmatch(r"(\d+)([AB])", b.seqid)
            return (0, "AB".index(m.group(2)), int(m.group(1)), "", b.start)
        if lab is not None:
            return (0, 0, int(lab), "", b.start)
        num = re.findall(r"\d+", b.seqid)
        return (1, 0, int(num[0]) if num else 0, b.seqid, b.start)
    return key




def one_line(labels, centres_mm, widths_mm, gap=0.6):
    """All labels on one line; when crowded, drop labels so none overlap. Priority: '1', even numbers, then odd
    numbers (left to right within each class), so odd numbers are the ones dropped first."""
    def prio(i):
        l = labels[i]
        if not l.isdigit():
            return (0, i)
        n = int(l)
        return (0 if n == 1 else 1 if n % 2 == 0 else 2, i)
    kept = []
    for i in sorted(range(len(labels)), key=prio):
        lo, hi = centres_mm[i] - widths_mm[i] / 2, centres_mm[i] + widths_mm[i] / 2
        if all(hi + gap <= centres_mm[j] - widths_mm[j] / 2 or lo - gap >= centres_mm[j] + widths_mm[j] / 2
               for j in kept):
            kept.append(i)
    return [0 if i in kept else None for i in range(len(labels))]


def segments_for(pid, breaks, colour, size):
    """Axis segments (label, beg, end, colour, separator) for the other genome; small unlabelled
    contigs/scaffolds are merged into one strip box without separators."""
    segs, pending = [], []

    def flush():
        if pending:
            segs.append(("contigs" if pid == "ecurv" else None, pending[0][1], pending[-1][2], colour, True))
            pending.clear()

    for seqid, beg, end in breaks:
        lab = other_label(pid, seqid)
        if pid == "zjn" and (end - beg + 1) / size >= 0.015:   # large Z. japonica scaffolds get own boxes
            flush()
            segs.append((None, beg, end, colour, True))
        elif lab is None:
            pending.append((seqid, beg, end))
        else:
            flush()
            segs.append((lab, beg, end, colour, True))
    flush()
    return segs


def axis_decor(fig, ax, segs, axis, size, groups=None):
    """Separators, chromosome strip and 8-pt labels outside the x (bottom) or y (left) axis.
    Returns the outer extent of the labels in points (for the axis label pad)."""
    bbox = ax.get_window_extent().transformed(fig.dpi_scale_trans.inverted())
    span_mm = (bbox.width if axis == "x" else bbox.height) * 25.4
    if axis == "x":
        tr = transforms.blended_transform_factory(ax.transData, ax.transAxes)
        unit = 1 / 72 / bbox.height
    else:
        tr = transforms.blended_transform_factory(ax.transAxes, ax.transData)
        unit = 1 / 72 / bbox.width
    strip_pt, gap_pt = 7.0, 1.0
    for lab, beg, end, col, sep in segs:
        if sep and beg > 0:
            if axis == "x":
                ax.axvline(beg - 0.5, color=S.LIGHT, lw=0.35, zorder=0)
            else:
                ax.axhline(beg - 0.5, color=S.LIGHT, lw=0.35, zorder=0)
        if axis == "x":
            r = Rectangle((beg, -(gap_pt + strip_pt) * unit), end - beg + 1, strip_pt * unit, transform=tr)
        else:
            r = Rectangle((-(gap_pt + strip_pt) * unit, beg), strip_pt * unit, end - beg + 1, transform=tr)
        r.set(clip_on=False, fc=col, ec="white", lw=0.3)
        ax.add_patch(r)
    for text, beg, end, tcol in groups or []:     # A / B inside the strip
        mid = (beg + end) / 2
        if axis == "x":
            o = transforms.offset_copy(tr, fig=fig, y=-(gap_pt + strip_pt / 2), units="points")
            ax.text(mid, 0, text, transform=o, ha="center", va="center_baseline", color=tcol, fontweight="bold",
                    clip_on=False)
        else:
            o = transforms.offset_copy(tr, fig=fig, x=-(gap_pt + strip_pt / 2), units="points")
            ax.text(0, mid, text, transform=o, ha="center", va="center", color=tcol, fontweight="bold",
                    rotation=90, clip_on=False)
    base = gap_pt + strip_pt + 1.5
    lab = [(l, (b + e) / 2, e - b) for l, b, e, _, _ in segs if l]
    if not lab:
        return base
    centres = [p / size * span_mm for _, p, _ in lab]
    if axis == "x":
        widths = [len(l) * CHAR_W_MM for l, _, _ in lab]
        step = 9.0
    else:
        widths = [LINE_H_MM * 0.85] * len(lab)
        step = 11.0
    # long words (e.g. 'contigs') are drawn rotated along the axis, always on level 0
    levels = one_line([l for l, _, _ in lab], centres, [w if len(l) <= 2 else 0 for (l, _, _), w in zip(lab, widths)])
    for (l, p, n), lev in zip(lab, levels):
        if lev is None:
            continue
        if axis == "x":
            o = transforms.offset_copy(tr, fig=fig, y=-(base + lev * step), units="points")
            ax.text(p, 0, l, transform=o, ha="center", va="top", clip_on=False,
                    color=S.GREY if len(l) > 2 else S.INK)
        else:
            o = transforms.offset_copy(tr, fig=fig, x=-(base + lev * step), units="points")
            ax.text(0, p, l, transform=o, ha="right", va="center", clip_on=False,
                    color=S.GREY if len(l) > 2 else S.INK, rotation=90 if len(l) > 2 else 0)
    return base + step

