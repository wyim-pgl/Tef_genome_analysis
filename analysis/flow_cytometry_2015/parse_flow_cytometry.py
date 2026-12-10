#!/usr/bin/env python3
from __future__ import unicode_literals
"""Parse Benaroya Research Institute flow cytometry report (2015-12-10) for E. tef accessions."""
import hashlib
import io
import math
import os
import sys

XLS_DEFAULT = "/mnt/f/scratch/develop/Teff/box_data/cushman_tef_box_20261209/01_flow_cytometry/Cushman 121015_Tefaccessions .xls"
MB_PER_PG = 978.0  # Dolezel et al. (2003) 1 pg = 978 Mb


def main():
    import xlrd
    xls_path = sys.argv[1] if len(sys.argv) > 1 else XLS_DEFAULT
    out_dir = os.path.dirname(os.path.abspath(__file__))
    raw_bytes = open(xls_path, "rb").read()
    sha256 = hashlib.sha256(raw_bytes).hexdigest()

    wb = xlrd.open_workbook(xls_path)
    sh = wb.sheet_by_index(0)

    replicates = []
    cur_sample = None
    cur_id = None
    cur_vals = []
    for r in range(20, sh.nrows):
        row = sh.row_values(r)
        s_name = str(row[0]).strip()
        s_id = str(row[1]).strip()
        val_2c = row[4]
        val_sd = row[5]
        if s_name:
            cur_sample = s_name
            cur_id = s_id
            cur_vals = [float(val_2c)]
        elif cur_sample and isinstance(val_2c, float) and isinstance(val_sd, float):
            # Summary row for this biological replicate
            acc_raw, rep = cur_sample.rsplit("_", 1)
            acc = acc_raw.replace("Acc#", "PI ") if acc_raw.startswith("Acc#") else acc_raw
            replicates.append({
                "sample_name": cur_sample,
                "sample_id": cur_id,
                "accession": acc,
                "replicate": rep,
                "n_subreadings": len(cur_vals),
                "pg_2C_mean": float(val_2c),
                "pg_2C_tech_sd": float(val_sd),
                "Mb_1C": float(val_2c) / 2.0 * MB_PER_PG,
            })
            cur_sample = None
            cur_vals = []
        elif cur_sample and isinstance(val_2c, float):
            cur_vals.append(float(val_2c))

    rep_tsv = os.path.join(out_dir, "flow_cytometry_replicates.tsv")
    with io.open(rep_tsv, "w", encoding="utf-8") as fh:
        fh.write("sample_id\tsample_name\taccession\treplicate\tn_subreadings\tpg_2C_mean\tpg_2C_tech_sd\tMb_1C_est\n")
        for x in replicates:
            fh.write("{sample_id}\t{sample_name}\t{accession}\t{replicate}\t{n_subreadings}\t{pg_2C_mean:.6f}\t{pg_2C_tech_sd:.6f}\t{Mb_1C:.2f}\n".format(**x))

    by_acc = {}
    for x in replicates:
        by_acc.setdefault(x["accession"], []).append(x["pg_2C_mean"])

    sum_tsv = os.path.join(out_dir, "flow_cytometry_summary.tsv")
    all_rep_means = []
    acc_means = []
    with io.open(sum_tsv, "w", encoding="utf-8") as fh:
        fh.write("accession\tn_biological_reps\tpg_2C_mean\tpg_2C_sd\tpg_2C_min\tpg_2C_max\tpg_1C_mean\tMb_1C_mean\tMb_1C_sd\n")
        for acc in ["PI 442115", "PI 494365", "PI 494366", "PI 595198", "Dessie"]:
            vals = by_acc[acc]
            all_rep_means.extend(vals)
            m = sum(vals) / len(vals)
            acc_means.append(m)
            sd = math.sqrt(sum((v - m) ** 2 for v in vals) / (len(vals) - 1))
            m1c = m / 2.0
            fh.write("{0}\t{1}\t{2:.4f}\t{3:.4f}\t{4:.4f}\t{5:.4f}\t{6:.4f}\t{7:.1f}\t{8:.1f}\n".format(
                acc, len(vals), m, sd, min(vals), max(vals), m1c, m1c * MB_PER_PG, (sd / 2.0) * MB_PER_PG
            ))
        # Panel summary across the 5 accession means
        pm = sum(acc_means) / len(acc_means)
        psd = math.sqrt(sum((v - pm) ** 2 for v in acc_means) / (len(acc_means) - 1))
        fh.write("ALL_5_ACCESSIONS_MEAN\t{0}\t{1:.4f}\t{2:.4f}\t{3:.4f}\t{4:.4f}\t{5:.4f}\t{6:.1f}\t{7:.1f}\n".format(
            len(acc_means), pm, psd, min(acc_means), max(acc_means), pm / 2.0, (pm / 2.0) * MB_PER_PG, (psd / 2.0) * MB_PER_PG
        ))

    with io.open(os.path.join(out_dir, "inputs.sha256"), "w", encoding="utf-8") as fh:
        fh.write("{0}  Cushman 121015_Tefaccessions .xls\n".format(sha256))

    print("SHA256:", sha256)
    print(open(sum_tsv).read())


if __name__ == "__main__":
    main()
