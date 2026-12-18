#!/bin/bash
# tools/helmholtz/tasks/cha-22-parts.sh: Helmholtz CHA.22's measurement of the redistribution by part
# (docs/helmholtz/tasks/CHA.22.md, "Machine runs"): tetraleaf-plan's `redistribution_cost` (N points of the cube; inputs
# all on rank 0, a random share, the owners; forward W = 1 and backward O = 4 f64 per item; the full path and the
# library's alternated; the slowest rank's part times, median over REPEATS) at each rank count, one launch per count,
# from the tree it runs in:
#
#     tools/helmholtz/tasks/cha-22-parts.sh <out-dir> [ranks ...]          # default ranks: 1 2 40
#
# On Kathleen inside a job (`run.sbatch`; 80 ranks on two nodes in `test`), on locust through tools/gh200/remote.sh.
# Ranks bound to cores (`--bind-to core`); N (default 10^6), REPEATS (default 7), W and O (the example's values per item,
# defaults 1 and 4, read by it from the environment), MPIRUN_FLAGS (extra flags). Writes
# <out-dir>/parts-<ranks>.md and runs.log; <out-dir> outside every tree (sync.sh deletes what exists only remotely).
set -u
OUT=$1
shift
mkdir -p "$OUT"
OUT=$(cd "$OUT" && pwd)
RANKS=${*:-1 2 40}
N=${N:-1000000}
REPEATS=${REPEATS:-7}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
cargo build -q --release -p tetraleaf-plan --example redistribution_cost || exit 1
exe=${CARGO_TARGET_DIR:-target}/release/examples/redistribution_cost
{
    echo "# $(date '+%Y-%m-%d %H:%M:%S') $(hostname) job ${SLURM_JOB_ID:-none} nodes ${SLURM_JOB_NODELIST:-none}"
    echo "# revision $(head -n 1 .source-revision 2> /dev/null || git describe --always --dirty)"
    echo "# N $N, REPEATS $REPEATS, ranks $RANKS, W ${W:-1}, O ${O:-4}"
} >> "$OUT/runs.log"
status=0
for ranks in $RANKS; do
    echo "[$(date +%T)] $ranks ranks" | tee -a "$OUT/runs.log"
    # shellcheck disable=SC2086
    timeout -k 30 1800 mpirun ${MPIRUN_FLAGS:-} --bind-to core -n "$ranks" "$exe" "$N" "$REPEATS" \
        > "$OUT/parts-$ranks.md" < /dev/null || status=1
done
exit $status
