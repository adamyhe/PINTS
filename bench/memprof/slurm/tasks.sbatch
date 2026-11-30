#!/bin/bash -l
# One line of a task list (bench/memprof/make_tasks.py) per array task, with one PINTS variant: peak memory
# (PSS over the process tree, memprof.py), wall time, md5 of the peak files, and the peak files themselves.
#   VARIANT=<setup.sh variant> TASKS=<tasks.tsv> [EXTRA_ARGS="--fast-math"] [MEMPROF_TAG=x] [MEMPROF_ARGS=...]
#   sbatch --array=1-<n> ... bench/memprof/slurm/tasks.sbatch     (submit.sh-style env: MEMPROF_WORK, MEMPROF_KIT)
#SBATCH --partition=regular,long7,long30
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --job-name=pints-bench
set -euo pipefail
: "${VARIANT:?}" "${TASKS:?}" "${MEMPROF_WORK:?}" "${MEMPROF_KIT:?}"
NAME=$(echo "$VARIANT" | tr '/' '_')${MEMPROF_TAG:+.$MEMPROF_TAG}
VENV="$MEMPROF_WORK/venv-$(echo "$VARIANT" | tr '/' '_')"
unset PYTHONPATH
LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$TASKS")
LABEL=${LINE%%$'\t'*}; read -r -a ARGS <<< "${LINE#*$'\t'}"
read -r -a EXTRA <<< "${EXTRA_ARGS:-}"
OUT="$MEMPROF_KIT/results/bench/$NAME"; mkdir -p "$OUT"
echo "variant=$(cat "$VENV/VARIANT") tag=${MEMPROF_TAG:-} task=$LABEL extra=${EXTRA_ARGS:-} host=$(hostname) cpus=${SLURM_CPUS_ON_NODE:-?}"
echo "cpu=$(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2- | sed 's/^ *//')"
"$VENV/bin/python" -I -c "import numpy; from pints import stats_engine as s; print('numpy', numpy.__version__, '_HAS_NUMBA', s._HAS_NUMBA)"
mkdir -p "${MEMPROF_SCRATCH:-/workdir/$USER}"
SCRATCH=$(mktemp -d "${MEMPROF_SCRATCH:-/workdir/$USER}/pints-bench.XXXXXX")
trap 'rm -rf "$SCRATCH"' EXIT
cd "$SCRATCH"; mkdir out
read -r -a MPARGS <<< "${MEMPROF_ARGS:-}"   # e.g. MEMPROF_ARGS="--per-process --interval 0.5"
"$VENV/bin/python" "$MEMPROF_KIT/memprof.py" "$OUT/$LABEL" "${MPARGS[@]}" -- \
    "$VENV/bin/pints_caller" "${ARGS[@]}" --save-to out --file-prefix bench --thread 16 --dont-check-updates "${EXTRA[@]}"
( cd out && md5sum *_peaks.bed ) > "$OUT/$LABEL.md5"
KEEP="$MEMPROF_WORK/peaks/bench/$NAME/$LABEL"; mkdir -p "$KEEP"; cp out/*_peaks.bed "$KEEP/"
