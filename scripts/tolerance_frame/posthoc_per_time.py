#!/usr/bin/env python3
"""Post-hoc descriptive breakdown of H1 by control time point (PREREGISTRATION.md amendment 3).

Not pre-registered. For the primary H1 sets, the control-level difference between genotypes is
computed separately at each time point (T0, T1, T2, T3 control cell means) against the same
expression-matched null (bins on the mean control level at that time). Also summarises the
P55-D comparison alone over the 26 control omissions of h1_loo.tsv.
"""
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd

R = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location("tolerance_tests", R / "scripts/tolerance_frame/tolerance_tests.py")
tf = importlib.util.module_from_spec(spec)
spec.loader.exec_module(tf)


def main():
    genes, meta, _, _, y = tf.load_expression()
    de, ec, tri, cons, _, ann, mk, _ = tf.load_tables()
    sets, _, _ = tf.build_sets(genes, de, ec, tri, cons, ann, mk)
    cm = tf.cell_means(y, meta)
    rows = []
    for t in range(4):
        lev = {g: cm[(g, "control", t)] for g in tf.GEN}
        bins = tf.quantile_bins(np.mean([lev[g] for g in tf.GEN], axis=0))
        for (s, direc), m in sets.items():
            rng = np.random.default_rng(tf.stable_seed("posthoc", t, s, direc))
            draws = tf.matched_draws(bins, m, 1000, rng)
            for c, (a, b) in tf.COMPARISONS.items():
                r = tf.null_test(lev[a] - lev[b], m, draws, direc)
                rows.append(dict(control_time=f"T{t}", set=s, direction=direc, comparison=c, n_genes=int(m.sum()),
                                 obs_median=r["obs_median"], excess=r["excess"], p_emp=r["p_emp"]))
    out = pd.DataFrame(rows)
    out.to_csv(R / "analysis/tolerance_frame/h1_per_time_posthoc.tsv", sep="\t", index=False, float_format="%.6g")
    up = out[out.direction == "up"].pivot_table(index=["set", "comparison"], columns="control_time", values="excess")
    print(up.round(3).to_string())
    loo = pd.read_csv(R / "analysis/tolerance_frame/h1_loo.tsv", sep="\t")
    s = loo[loo.comparison == "P55-D"].groupby(["set", "direction"]).agg(
        min_excess=("excess", "min"), max_excess=("excess", "max"), max_p=("p_emp", "max"))
    print(s.round(4).to_string())
    worst = loo[(loo.comparison == "P55-D") & (loo.direction == "up")].sort_values("excess").groupby("set").head(1)
    print(worst[["set", "dropped", "excess", "p_emp"]].to_string(index=False))


if __name__ == "__main__":
    main()
