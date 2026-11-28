#!/bin/bash -l
# Memory profile of one PINTS variant (venv from bench/memprof/setup.sh) on deep 3' run-on and TSS libraries:
# tasks = {K562_PROseq_G1 (deepest, ~190M reads/strand), K562_PROseq_G7, K562_PROcap} x {--debug, default}, 16 threads.
# Submit with bench/memprof/submit.sh. Peak footprint = PSS summed over the process tree (bench/memprof/memprof.py).
#SBATCH --partition=regular,long7,long30
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --mem=128G
#SBATCH --time=08:00:00
#SBATCH --array=1-6
#SBATCH --job-name=pints-memprof
set -euo pipefail
: "${VARIANT:?set VARIANT (submit with bench/memprof/submit.sh)}" "${MEMPROF_WORK:?}" "${MEMPROF_DATA:?}" "${MEMPROF_KIT:?}"
NAME=$(echo "$VARIANT" | tr '/' '_')
VENV="$MEMPROF_WORK/venv-$NAME"
export PATH="${BEDTOOLS_BIN:-/programs/bedtools2-2.29.2/bin}:$PATH"   # only 1.2.x calls bedtools
unset PYTHONPATH
LIBS=(K562_PROseq_G1 K562_PROseq_G7 K562_PROcap); EXPS=(PROseq PROseq PROcap); CFGS=(debug default)
i=$((SLURM_ARRAY_TASK_ID - 1)); LIB=${LIBS[$((i / 2))]}; EXP=${EXPS[$((i / 2))]}; CFG=${CFGS[$((i % 2))]}
DEBUG=$([[ $CFG == debug ]] && echo --debug || true)
OUT="$MEMPROF_KIT/results/$NAME${MEMPROF_TAG:+.$MEMPROF_TAG}"; mkdir -p "$OUT"
echo "variant=$(cat "$VENV/VARIANT") pints=$("$VENV/bin/python" -I -c 'import pints; print(pints.__version__)') lib=$LIB cfg=$CFG host=$(hostname) cpus=${SLURM_CPUS_ON_NODE:-?}"
echo "cpu=$(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2- | sed 's/^ *//') flags=$(grep -m1 -o 'avx512f' /proc/cpuinfo || echo no-avx512)"
"$VENV/bin/python" -I -c "from numpy._core._multiarray_umath import __cpu_features__ as f; print('numpy simd: X86_V3=%s X86_V4=%s AVX512_ICL=%s' % (f['X86_V3'], f['X86_V4'], f['AVX512_ICL']), 'NPY_DISABLE_CPU_FEATURES=${NPY_DISABLE_CPU_FEATURES:-}')" || true

mkdir -p "${MEMPROF_SCRATCH:-/workdir/$USER}"
SCRATCH=$(mktemp -d "${MEMPROF_SCRATCH:-/workdir/$USER}/pints-memprof.XXXXXX")
trap 'rm -rf "$SCRATCH"' EXIT
cp "$MEMPROF_DATA/$LIB.pl.bw" "$MEMPROF_DATA/$LIB.mn.bw" "$SCRATCH/"
mkdir -p "$SCRATCH/out"; cd "$SCRATCH"
"$VENV/bin/python" "$MEMPROF_KIT/memprof.py" "$OUT/$LIB.$CFG" -- \
    "$VENV/bin/pints_caller" --bw-pl "$LIB.pl.bw" --bw-mn "$LIB.mn.bw" --exp-type "$EXP" \
    --save-to out --file-prefix "$LIB" --thread 16 \
    --chromosome-start-with chr -f chrM _ EBV $DEBUG --dont-check-updates
# checksums of the peak calls, to confirm variants that should agree do
( cd out && md5sum *_peaks.bed ) > "$OUT/$LIB.$CFG.md5"
# keep the calls themselves (outside the repository), so variants that disagree can be compared
KEEP="$MEMPROF_WORK/peaks/$NAME${MEMPROF_TAG:+.$MEMPROF_TAG}/$LIB.$CFG.$SLURM_ARRAY_JOB_ID"; mkdir -p "$KEEP"; cp out/*_peaks.bed "$KEEP/"
