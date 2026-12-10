#!/usr/bin/env python3
"""Keep the 72-library (P37C_1_Rep3-inclusive) canonical outputs before they are replaced (Q28.1).

Copies every canonical analysis file that the exclusion reanalysis overwrites to
analysis/exclude_P37C_1_Rep3/inclusive72/<same relative path>. Files > 1 MB are stored gzip-compressed
(<name>.gz) to keep the repository small; MANIFEST.tsv records the original path, bytes and sha256 of the
uncompressed content, so `gzip -dc <copy> | sha256sum` verifies the copy. These copies are the
**sensitivity analysis (P37C_1_Rep3 included)**, not retired values; the commit that last held them as
canonical is recorded in MANIFEST.tsv. Refuses to overwrite an existing snapshot.
"""
import gzip
import hashlib
import shutil
import subprocess
import sys
from pathlib import Path

R = Path(__file__).resolve().parents[2]
DST = R / "analysis/exclude_P37C_1_Rep3/inclusive72"
DIRS = ["analysis/rna_v2/de_simple_v2", "analysis/v09_reviewer_checks", "analysis/run_confounding/refit",
        "analysis/clock_phase", "analysis/sens_t2_diel"]
FILES = ["analysis/heb_inputs/P2_HEB_bias_corrected.csv", "analysis/heb_inputs/P3_simple_D.csv",
         "analysis/heb_inputs/P3_simple_P37.csv", "analysis/heb_inputs/P3_simple_P55.csv",
         "analysis/heb_inputs/P3_simple_summary.csv", "analysis/heb_inputs/sha256.txt",
         "analysis/run_confounding/robustness.txt", "analysis/run_confounding/robustness_terms.tsv",
         "analysis/run_confounding/evidence.txt", "analysis/run_confounding/per_library.tsv",
         "analysis/run_confounding/replicate_pairs.tsv",
         "analysis/t8_de_scale/t8_diagnostics.csv", "analysis/t8_de_scale/t5_heb_per_chromosome.csv",
         "analysis/t5_same_definition/sig_pooled_pctB.csv", "analysis/t5_same_definition/sig_pair_level.csv",
         "analysis/t5_same_definition/sig_per_group.csv", "analysis/t5_same_definition/sign_tally_pctB.csv",
         "analysis/t5_same_definition/sanity_checks.csv", "analysis/t5_same_definition/sessionInfo.txt",
         "analysis/gene_model_evidence/sensitivity.tsv", "analysis/figures_draft/t7_heb_threshold_sensitivity.tsv",
         "analysis/sens_p37/sensitivity_P37_signature.csv"]   # last one appended to MANIFEST by hand on 2026-10-08
ECURV_INPUTS = {"DE_simple_Ecurvula.csv", "triplets.tsv", "teff_marker.keep.tsv", "ecurv_marker.keep.tsv"}


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def main():
    if (DST / "MANIFEST.tsv").exists():
        sys.exit(f"{DST}/MANIFEST.tsv exists: snapshot already taken, refusing to overwrite")
    files = [R / f for f in FILES]
    for d in DIRS:
        files += sorted(p for p in (R / d).rglob("*") if p.is_file() and "__pycache__" not in p.parts)
    files += sorted(p for p in (R / "analysis/ecurv").glob("*") if p.is_file() and p.name not in ECURV_INPUTS)
    head = subprocess.run(["git", "-C", str(R), "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip()
    dirty = subprocess.run(["git", "-C", str(R), "status", "--porcelain", "--"] + [str(f.relative_to(R)) for f in files],
                           capture_output=True, text=True).stdout.strip()
    if dirty:
        sys.exit("canonical files differ from HEAD; snapshot would not be the committed inclusive state:\n" + dirty)
    rows = ["path\tbytes\tsha256\tstored_as\tcanonical_until_commit"]
    for f in files:
        rel = f.relative_to(R)
        out = DST / rel
        out.parent.mkdir(parents=True, exist_ok=True)
        size = f.stat().st_size
        if size > 1_000_000:
            out = out.with_name(out.name + ".gz")
            with open(f, "rb") as i, gzip.open(out, "wb", compresslevel=6) as o:
                shutil.copyfileobj(i, o)
        else:
            shutil.copy2(f, out)
        rows.append(f"{rel}\t{size}\t{sha(f)}\t{out.relative_to(R)}\t{head}")
    (DST / "MANIFEST.tsv").write_text("\n".join(rows) + "\n")
    print(f"snapshot: {len(files)} files -> {DST.relative_to(R)} (HEAD {head})")


if __name__ == "__main__":
    main()
