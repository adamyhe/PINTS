#!/bin/bash -l
# CPU profile of one PINTS run (main process and pool workers) with py-spy: where the wall time goes.
#   VENV=<venv with pints, numba and py-spy> LIB=K562_PROseq_G7 EXP=PROseq sbatch ... bench/memprof/slurm/pyspy.sbatch
# Writes results/pyspy/<LIB>.<variant>.{raw.txt,md5,time} (raw = folded stacks, one line per stack
# with its sample count, per process).
#SBATCH --partition=regular,long7,long30
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --mem=64G
#SBATCH --time=03:00:00
#SBATCH --job-name=pints-pyspy
set -euo pipefail
: "${VENV:?}" "${LIB:?}" "${EXP:?}" "${MEMPROF_DATA:?}" "${MEMPROF_KIT:?}"
unset PYTHONPATH
NAME=$(cut -d' ' -f1 "$VENV/VARIANT" | tr '/+' '__')
OUT="$MEMPROF_KIT/results/pyspy"; mkdir -p "$OUT"
echo "variant=$(cat "$VENV/VARIANT") lib=$LIB host=$(hostname) cpus=${SLURM_CPUS_ON_NODE:-?}"
echo "cpu=$(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2- | sed 's/^ *//')"
"$VENV/bin/python" -I -c "import numba, numpy; from pints import stats_engine as s; print('numba', numba.__version__, 'numpy', numpy.__version__, '_HAS_NUMBA', s._HAS_NUMBA)"

mkdir -p "${MEMPROF_SCRATCH:-/workdir/$USER}"
SCRATCH=$(mktemp -d "${MEMPROF_SCRATCH:-/workdir/$USER}/pints-pyspy.XXXXXX")
trap 'rm -rf "$SCRATCH"' EXIT
cp "$MEMPROF_DATA/$LIB.pl.bw" "$MEMPROF_DATA/$LIB.mn.bw" "$SCRATCH/"
mkdir -p "$SCRATCH/out"; cd "$SCRATCH"
CMD=("$VENV/bin/pints_caller" --bw-pl "$LIB.pl.bw" --bw-mn "$LIB.mn.bw" --exp-type "$EXP" --save-to out
     --file-prefix "$LIB" --thread 16 --chromosome-start-with chr -f chrM _ EBV --dont-check-updates)
# 20 samples/s per process, all subprocesses; --gil off: wall-clock samples, including time spent in numba/C
/usr/bin/time -f "%e s wall, %M kB max single-process RSS" -o "$OUT/$LIB.$NAME.time" \
    "$VENV/bin/py-spy" record --subprocesses --rate 20 --format raw -o "$OUT/$LIB.$NAME.raw.txt" -- "${CMD[@]}"
( cd out && md5sum *_peaks.bed ) > "$OUT/$LIB.$NAME.md5"
cat "$OUT/$LIB.$NAME.time"
