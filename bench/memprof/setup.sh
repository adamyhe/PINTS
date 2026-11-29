#!/bin/bash
# Build one venv per PINTS variant for the memory profiles, under $MEMPROF_WORK (default bench_work/memprof).
#
#   bash bench/memprof/setup.sh 1.2.31 1.3.0 pr/24-memory
#
# A version number installs that pyPINTS release from PyPI; a "+fast" suffix (1.3.0+fast, cee4d02+fast) adds the
# [fast] extra (numba). Anything else is a git ref of this repository: its
# tree is exported (git archive) and installed non-editable, so later commits on the branch do not change a
# venv that queued jobs will use; rerun setup.sh to refresh it. 1.2.x needs bedtools on PATH at run time
# (pybedtools); the job script adds $BEDTOOLS_BIN.
set -euo pipefail
REPO=$(git -C "$(dirname "${BASH_SOURCE[0]}")" rev-parse --show-toplevel)
WORK=${MEMPROF_WORK:-$(git -C "$REPO" rev-parse --path-format=absolute --git-common-dir)/../bench_work/memprof}
mkdir -p "$WORK"
for v in "$@"; do
  name=$(echo "$v" | tr '/' '_')
  venv="$WORK/venv-$name"
  ref=${v%%+*}                                          # "<ref>+fast" adds the [fast] extra (numba)
  extras=$([[ $v == *+fast ]] && echo "[fast]" || true)
  rm -rf "$venv"
  uv venv -q --python 3.12 "$venv"
  if [[ $ref =~ ^[0-9]+(\.[0-9]+)+$ ]]; then
    VIRTUAL_ENV=$venv uv pip install -q "pyPINTS${extras}==$ref"
    rev="pypi"
  else
    src="$WORK/src-$(echo "$ref" | tr '/' '_')"
    rm -rf "$src"; mkdir -p "$src"
    git -C "$REPO" archive "$ref" | tar x -C "$src"
    rev=$(git -C "$REPO" rev-parse --short "$ref")
    # versioneer cannot see git metadata in an archive; pin the version string to the commit
    printf 'version_json = """\n{"version": "0+%s", "full-revisionid": "%s", "dirty": false, "error": null, "date": null}\n"""\n\ndef get_versions():\n    import json\n    return json.loads(version_json)\n' \
      "$rev" "$(git -C "$REPO" rev-parse "$ref")" > "$src/pints/_version.py"
    VIRTUAL_ENV=$venv uv pip install -q "$src$extras"
  fi
  VIRTUAL_ENV=$venv uv pip install -q matplotlib   # --debug saves diagnostic plots (1.3.0 refuses to start without it)
  echo "$v $rev" > "$venv/VARIANT"
  echo "$v -> $venv ($("$venv/bin/python" -I -c 'import pints; print(pints.__version__)'))"
done
