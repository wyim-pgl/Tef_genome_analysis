#!/usr/bin/env bash
# Run the test suite on pronghorn scratch (not the local root disk).
# Syncs git-tracked and new not-ignored files (the working tree as it would be committed) plus the git-ignored test inputs, then runs pytest in the
# micromamba env ~/scratch/bin/conda/conda_envs/teff-tests (python 3.11 + r-base),
# with all temporary files under ~/scratch/tmp.
set -euo pipefail
cd "$(dirname "$0")/../.."
list=$(mktemp -p "${SCRATCH_LOCAL_TMP:-/mnt/f/scratch/tmp}" 2>/dev/null || mktemp)
remote_run=
cleanup() {
  if [[ -n "$remote_run" ]]; then
    ssh pronghorn "rm -rf -- $remote_run_arg" || printf 'CI scratch remains: %s\n' "$remote_run" >&2
  fi
  rm -f "$list"
}
trap cleanup EXIT
remote_run=$(ssh pronghorn 'mkdir -p "$HOME/scratch/tmp" && mktemp -d "$HOME/scratch/tmp/teff-ci.XXXXXXXX"')
printf -v remote_run_arg '%q' "$remote_run"
[[ "$remote_run" =~ ^/[^[:cntrl:]]+/scratch/tmp/teff-ci\.[[:alnum:]_]{8}$ ]] || {
  printf 'Invalid remote CI scratch path: %s\n' "$remote_run" >&2
  remote_run=
  exit 1
}
destination="pronghorn:$remote_run/"
# tracked + new (not ignored) files, minus tracked files deleted in the working tree (not part of the commit)
git ls-files --cached --others --exclude-standard -z |
  while IFS= read -r -d '' path; do
    if [[ -e "$path" || -L "$path" ]]; then printf '%s\0' "$path"; fi
  done > "$list"
rsync -a --from0 --files-from="$list" ./ "$destination"
rsync -a --relative analysis/heb_inputs analysis/genome_publication/rna_annotation_impact/inputs "$destination"
# git-ignored copies of figure inputs (figures/.gitignore); the figure tests check their sha256
git ls-files --others --ignored --exclude-standard -z -- 'figures/*/inputs/*' 'figures/supp/*/inputs/*' 'figures/v5/**/inputs/*' \
  | rsync -a --from0 --files-from=- ./ "$destination"
printf -v args '%q ' "$remote_run" "$@"
ssh pronghorn "bash -s -- $args" <<'BASH'
set -euo pipefail
run=$1; shift
env_dir=~/scratch/bin/conda/conda_envs/teff-tests
cd "$run"
mkdir tmp
export PATH="$env_dir/bin:$PATH" TMPDIR="$run/tmp" RSCRIPT="$env_dir/bin/Rscript"
python -m pytest -q -p no:cacheprovider --basetemp="$TMPDIR/pytest" tests archive/zenodo/tools/ "$@"
BASH
