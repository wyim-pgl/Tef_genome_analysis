#!/usr/bin/env python3
"""Fig. S8 (v5.1): (a) karyotype comparison relative to rice (jcvi screen + jcvi.graphics.karyotype) and
(b) median A-B homoeolog Ks in 50-pair windows along each hap1 chromosome pair (seaborn).
Panel code: scripts/panel_karyotype.py (draw) and scripts/panel_ab_ks.py (draw); see their docstrings.

Run: /home/wyim/miniconda3/envs/jcvi/bin/python scripts/figS7_karyotype_abks.py
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
OUT = HERE / "outputs"
sys.path.insert(0, str(HERE.parents[1]))
sys.path.insert(0, str(HERE / "scripts"))
import matplotlib.pyplot as plt  # noqa: E402
import style_v5 as S  # noqa: E402
import panel_ab_ks  # noqa: E402
import panel_karyotype  # noqa: E402

H_MM = 226


def main():
    S.set_theme()
    OUT.mkdir(exist_ok=True)
    fig = S.figure(H_MM)
    f = lambda mm: mm / H_MM          # noqa: E731  (mm from the bottom -> figure fraction)
    panel_karyotype.draw(fig, [0, f(124), 1, f(100)], legend_xy=(0.5, f(130)))
    panel_ab_ks.draw(fig, left=0.085, right=0.99, bottom=f(10), top=f(112))
    for lab, y in (("a", 1 - f(1)), ("b", f(118))):
        fig.text(0.005, y, lab, fontsize=S.FS + 1, fontweight="bold", ha="left", va="top")
    S.save(fig, OUT, "figS7_karyotype_abks")
    plt.close(fig)


if __name__ == "__main__":
    main()
