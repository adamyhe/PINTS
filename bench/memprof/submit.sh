#!/bin/bash
# Submit the memory profiles of one or more variants (each: 6 array tasks, see slurm/memprof.sbatch).
#
#   bash bench/memprof/submit.sh 1.2.31 1.3.0 pr/24-memory
#
# Site settings come from $MEMPROF_WORK/site.env (not tracked), e.g.
#   MEMPROF_SBATCH_ARGS="--clusters=mycluster --account=myaccount"
#   MEMPROF_DATA=/path/to/bigwigs      # <LIB>.pl.bw / <LIB>.mn.bw (the pydreg-pints-bench data/libs directory)
# Extra sbatch options for one submission go in MEMPROF_EXTRA, e.g. MEMPROF_EXTRA="--array=3-4 --nodelist=node1".
# MEMPROF_TAG=x writes results to results/<variant>.x instead of results/<variant>.
set -euo pipefail
KIT=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(git -C "$KIT" rev-parse --show-toplevel)
export MEMPROF_WORK=${MEMPROF_WORK:-$(git -C "$REPO" rev-parse --path-format=absolute --git-common-dir)/../bench_work/memprof}
[ -f "$MEMPROF_WORK/site.env" ] && source "$MEMPROF_WORK/site.env"
export MEMPROF_DATA MEMPROF_KIT=$KIT
: "${MEMPROF_DATA:?set MEMPROF_DATA in $MEMPROF_WORK/site.env}"
mkdir -p "$MEMPROF_WORK/logs"
for v in "$@"; do
  [ -d "$MEMPROF_WORK/venv-$(echo "$v" | tr '/' '_')" ] || { echo "no venv for $v: run bench/memprof/setup.sh $v" >&2; exit 1; }
  # shellcheck disable=SC2086
  id=$(sbatch --parsable ${MEMPROF_SBATCH_ARGS:-} ${MEMPROF_EXTRA:-} --export=ALL,VARIANT="$v" \
       --output="$MEMPROF_WORK/logs/%x.%A_%a.out" "$KIT/slurm/memprof.sbatch")
  echo "$v -> job $id"
done
