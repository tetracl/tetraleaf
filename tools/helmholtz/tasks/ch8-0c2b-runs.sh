#!/bin/bash
# tools/helmholtz/tasks/ch8-0c2b-runs.sh: the runs of Helmholtz CH8.0c2b (docs/helmholtz/tasks/CH8.0c2b.md, "Machine
# runs"), from the repository root after building `helmholtz_accuracy` in release:
#
#     tools/helmholtz/tasks/ch8-0c2b-runs.sh <binary> <out-dir> <ranks> <threads> <stage…>
#
# Every stage is one launch of `helmholtz_accuracy` (the binary named) at <ranks> ranks with `--threads
# <threads>`, writing <out-dir>/<stage>.r<ranks>.md and .err, on W1 at one kD, ε 10⁻⁶, under the library's
# defaults (DEFAULTS, with the pruning) and `--node-tables node`, with `--levels`. One setting per launch: the
# build's "diagonal tables" seconds (the table "Build", the slowest rank's) decide, so run the stages in
# A B B A order. `tools/helmholtz/tasks/ch8-0c2b-tables.py <out-dir>` reads them.
# Stages (<kd> 500 or 1000):
#   node-<kd>     the diagonal tables filled by the node's ranks, each a share (the library's under
#                 `--node-tables node` since CH8.0c2b)
#   leader-<kd>   `--diagonal-fill leader`: the node's leader alone builds them (CH8.0c1's fill)
#   ref-<kd>      as node-<kd>, for 1 × 40 (one rank per node, 40 threads: the pool's build, the checksum)
# TIMEOUT per launch (default 3600 s), DRY_RUN (print the launches only).
set -u
bin=$1
out=$2
ranks=$3
threads=$4
shift 4
mkdir -p "$out"
out=$(cd "$out" && pwd)
if [ "$(uname)" = Darwin ]; then
    export HWLOC_COMPONENTS=${HWLOC_COMPONENTS--darwin}
    cores=$(sysctl -n hw.perflevel0.physicalcpu 2> /dev/null || echo 6)
    launch=(mpirun --mca btl_tcp_if_include lo0 --mca oob_tcp_if_include lo0 --bind-to none
        --host "localhost:$cores" --map-by slot -n "$ranks")
    # Open MPI 5's launcher can splice a stderr line into a stdout table (CH5.3): one rank runs as a
    # singleton, and several write their stderr to the .err file themselves.
    if [ "$ranks" = 1 ]; then
        launch=()
    else
        # shellcheck disable=SC2016 # expanded by the rank's shell
        launch+=(-x ERR_FILE sh -c 'exec "$@" 2>> "$ERR_FILE"' sh)
    fi
else
    # GNU nproc honours OMP_NUM_THREADS: count the cores without it.
    cores=$(env -u OMP_NUM_THREADS nproc)
    launch=(mpirun --map-by "slot:PE=$((cores / ranks))" --bind-to core -n "$ranks")
fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 \
    BLIS_NUM_THREADS=1
TIMEOUT=${TIMEOUT:-3600}
DEFAULTS=(--near-v cost --near-wx cost --m2l auto-pw --diagonal auto --diagonal-build interpolated
    --pruning default)
case_of() {
    echo --workload w1 --kd "$1" --eps 1e-6 --levels --node-tables node
}

# `record <stage> <arguments…>`: one launch of the binary under the timeout.
record() {
    local n=$1
    shift
    local command=(${launch[@]+"${launch[@]}"} "$bin" --threads "$threads" "$@")
    if [ -n "${DRY_RUN:-}" ]; then
        echo "$n.r$ranks: ${command[*]}"
        return 0
    fi
    export ERR_FILE=$out/$n.r$ranks.err
    {
        echo "# $(date '+%Y-%m-%d %H:%M:%S') $(hostname) job ${SLURM_JOB_ID:-none}"
        echo "# ${command[*]}"
    } > "$out/$n.r$ranks.err"
    timeout "$TIMEOUT" "${command[@]}" < /dev/null > "$out/$n.r$ranks.md" 2>> "$out/$n.r$ranks.err"
    echo "$n.r$ranks: exit $?" | tee -a "$out/runs.log"
}

for stage in "$@"; do
    kd=${stage#*-}
    case $kd in
        500 | 1000) ;;
        *)
            echo "unknown stage $stage" >&2
            exit 2
            ;;
    esac
    # shellcheck disable=SC2207 # the case's words, none with spaces
    CASE=($(case_of "$kd"))
    case ${stage%-*} in
        node | ref) record "$stage" "${CASE[@]}" "${DEFAULTS[@]}" --diagonal-fill node ;;
        leader) record "$stage" "${CASE[@]}" "${DEFAULTS[@]}" --diagonal-fill leader ;;
        *)
            echo "unknown stage $stage" >&2
            exit 2
            ;;
    esac
done
