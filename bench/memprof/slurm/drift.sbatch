#!/bin/bash -l
# --fast-math drift on one variant, against B10's budget (bench/report.py: compare_pair, unchanged):
# 19 datasets x {default, --sensitive, --disable-small}, as in B10. Each array task runs one dataset and
# configuration twice on the same node, without and with --fast-math, keeps the per-strand candidate tables
# (bench/_pints_shim.py), and writes compare_pair's result.
#   VARIANT=<setup.sh variant> TASKS=<tasks.tsv> [MEMPROF_TAG=x]
#   sbatch --array=1-57 ... bench/memprof/slurm/drift.sbatch      (submit.sh-style env: MEMPROF_WORK, MEMPROF_KIT)
# Results: results/drift/<variant>/<dataset>.<config>.json; candidate tables and peak files under
# $MEMPROF_WORK/drift/<variant>/ (not in the repository).
#SBATCH --partition=regular,long7,long30
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --job-name=pints-drift
set -euo pipefail
: "${VARIANT:?}" "${TASKS:?}" "${MEMPROF_WORK:?}" "${MEMPROF_KIT:?}"
NAME=$(echo "$VARIANT" | tr '/' '_')${MEMPROF_TAG:+.$MEMPROF_TAG}
VENV="$MEMPROF_WORK/venv-$(echo "$VARIANT" | tr '/' '_')"
SRC="$MEMPROF_WORK/src-$(echo "$VARIANT" | tr '/' '_')"
BENCH=$(cd "$MEMPROF_KIT/.." && pwd)
unset PYTHONPATH
CONFIGS=(default sensitive disable_small); declare -A CARGS=([default]="" [sensitive]="--sensitive" [disable_small]="--disable-small")
i=$((SLURM_ARRAY_TASK_ID - 1)); CFG=${CONFIGS[$((i % 3))]}
# the 19 datasets: every task line except the two deep PRO-seq libraries
LINE=$(grep -v '^K562_PROseq_G[17]'$'\t' "$TASKS" | sed -n "$((i / 3 + 1))p")
LABEL=${LINE%%$'\t'*}; read -r -a ARGS <<< "${LINE#*$'\t'}"
read -r -a CA <<< "${CARGS[$CFG]}"
OUT="$MEMPROF_KIT/results/drift/$NAME"; mkdir -p "$OUT"
echo "variant=$(cat "$VENV/VARIANT") task=$LABEL config=$CFG host=$(hostname) cpus=${SLURM_CPUS_ON_NODE:-?}"
echo "cpu=$(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2- | sed 's/^ *//')"
"$VENV/bin/python" -I -c "import numpy, numba; from pints import stats_engine as s; print('numpy', numpy.__version__, 'numba', numba.__version__, '_HAS_NUMBA', s._HAS_NUMBA)"
mkdir -p "${MEMPROF_SCRATCH:-/workdir/$USER}"
SCRATCH=$(mktemp -d "${MEMPROF_SCRATCH:-/workdir/$USER}/pints-drift.XXXXXX")
trap 'rm -rf "$SCRATCH"' EXIT
cd "$SCRATCH"
declare -A WALL
for mode in exact fast; do
  mkdir "$mode"
  FM=$([[ $mode == fast ]] && echo --fast-math || true)
  t0=$EPOCHREALTIME
  "$VENV/bin/python" "$BENCH/_pints_shim.py" "$SRC" 1 "${ARGS[@]}" "${CA[@]}" $FM \
      --save-to "$mode" --file-prefix bench --thread 16 --dont-check-updates
  WALL[$mode]="$t0 $EPOCHREALTIME"
done
"$VENV/bin/python" -I - "$BENCH" exact fast "$OUT/$LABEL.$CFG.json" "$LABEL" "$CFG" "${WALL[exact]}" "${WALL[fast]}" \
    "$(hostname)" <<'EOF'
import hashlib, glob, json, os, sys
bench, ex, fa, out, label, cfg, w_ex, w_fa, host = sys.argv[1:10]
sys.path.insert(0, bench)
from report import compare_pair
res = compare_pair(ex, fa)
md5 = lambda d: {os.path.basename(f): hashlib.md5(open(f, "rb").read()).hexdigest()
                 for f in sorted(glob.glob(os.path.join(d, "*_peaks.bed")))}
wall = lambda w: round(float(w.split()[1]) - float(w.split()[0]), 1)
res.update(dataset=label, config=cfg, host=host, wall_exact=wall(w_ex), wall_fast=wall(w_fa),
           md5_exact=md5(ex), md5_fast=md5(fa))
json.dump(res, open(out, "w"), indent=1)
print(json.dumps({k: v for k, v in res.items() if not k.startswith("md5")}))
EOF
KEEP="$MEMPROF_WORK/drift/$NAME/$LABEL.$CFG"; rm -rf "$KEEP"; mkdir -p "$KEEP"
for mode in exact fast; do
  mkdir -p "$KEEP/$mode"; cp "$mode"/*_peaks.bed "$mode"/bench*_pl.bed.gz "$mode"/bench*_mn.bed.gz "$KEEP/$mode/" 2>/dev/null || true
done
