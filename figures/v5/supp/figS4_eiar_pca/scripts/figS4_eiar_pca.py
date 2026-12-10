#!/usr/bin/env python3
"""Figure S4 (v5 redraw, 2026-11-23): PI-494237 in the EIAR landrace panel, PC1 vs PC2 (seaborn scatter).

Same data as figures/supp/figS3_eiar_pca: PLINK 1.9 --pca 10 output (inputs/pca.eigenvec, pca.eigenval) on the
220 EIAR panel samples plus PI-494237 genotyped from HiFi reads. PC shares are of the top-10 eigenvalue sum.
PI-494237 is the only study accession in pca.eigenvec, so it is the
only highlighted point; it takes the P37 genotype colour. z-scores (population s.d.) go to the caption.

Run: /home/wyim/miniconda3/envs/jcvi/bin/python figures/v5/supp/figS4_eiar_pca/scripts/figS4_eiar_pca.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import seaborn as sns

HERE = Path(__file__).resolve().parent
FOLDER = HERE.parent
sys.path.insert(0, str(FOLDER.parents[1]))          # figures/v5
import style_v5 as S  # noqa: E402

INP, OUT = FOLDER / "inputs", FOLDER / "outputs"
P37 = "PI494237_P37"


def main():
    S.set_theme()
    ev = pd.read_csv(INP / "pca.eigenvec", sep=r"\s+", header=None)
    ev.columns = ["FID", "IID"] + [f"PC{i}" for i in range(1, ev.shape[1] - 1)]
    val = np.loadtxt(INP / "pca.eigenval")
    assert val.size == 10, "pca.eigenval must hold the top 10 eigenvalues (PLINK --pca 10)"
    share = 100 * val / val.sum()                     # share of the top-10 eigenvalue sum, not total variance
    is_p37 = ev["IID"] == P37
    assert is_p37.sum() == 1
    panel, p = ev[~is_p37], ev[is_p37].iloc[0]
    z = {pc: float((p[pc] - panel[pc].mean()) / panel[pc].std(ddof=0)) for pc in ("PC1", "PC2")}
    assert (round(share[0], 1), round(share[1], 1)) == (22.7, 15.5)
    assert (round(z["PC1"], 2), round(z["PC2"], 2)) == (-0.96, -1.99), z

    df = pd.DataFrame({"sample": ev["IID"], "group": np.where(is_p37, "PI-494237", "EIAR panel"),
                       "PC1": ev["PC1"], "PC2": ev["PC2"]})
    fig = S.figure(72, S.SINGLE_MM)
    ax = fig.add_axes([0.19, 0.16, 0.78, 0.80])
    sns.scatterplot(data=df[df.group == "EIAR panel"], x="PC1", y="PC2", s=9, color=S.LIGHT,
                    edgecolor=S.GREY, linewidth=0.3, ax=ax, label=f"EIAR panel (n = {len(panel)})")
    sns.scatterplot(data=df[df.group == "PI-494237"], x="PC1", y="PC2", marker="*", s=110,
                    color=S.GENOTYPE["P37"], edgecolor="k", linewidth=0.4, ax=ax, label="PI-494237 (P37)", zorder=5)
    ax.set_xlabel(f"PC1 ({share[0]:.1f}% of top-10 eigenvalue sum)")
    ax.set_ylabel(f"PC2 ({share[1]:.1f}% of top-10 eigenvalue sum)")
    ax.legend(loc="upper right", handletextpad=0.2, borderaxespad=0.2, markerscale=1.0)
    df.to_csv(OUT / "source_data_a.tsv", sep="\t", index=False)
    S.save(fig, OUT, "figS4_eiar_pca")
    print("share", share[:2].round(1), "P37", round(p["PC1"], 3), round(p["PC2"], 3), z)


if __name__ == "__main__":
    main()
