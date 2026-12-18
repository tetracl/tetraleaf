#!/bin/bash
# tools/helmholtz/tasks/ch8-0b-runs.sh: the runs of Helmholtz CH8.0b (docs/helmholtz/tasks/CH8.0b.md, "Machine
# runs"), from the repository root after building `helmholtz_accuracy` in release:
#
#     tools/helmholtz/tasks/ch8-0b-runs.sh <binary> <out-dir> <ranks> <threads> <stage…>
#
# Every stage is one launch of `helmholtz_accuracy` (the binary named) at <ranks> ranks with `--threads
# <threads>`, writing <out-dir>/<stage>.r<ranks>.md and .err, on W1 at kD 100 and 500, ε 10⁻⁶, under the
# library's defaults (DEFAULTS, with the pruning). Accuracy and checksums only, not timed (CH8.0d times).
# `tools/helmholtz/tasks/ch8-0b-tables.py <out-dir>` reads them. Stages:
#   levels-rank   the matrix families' tables per rank (`--node-tables rank`, the library's default): the
#                 levels the dense budget admits, the node budget over the ranks per node
#   levels-node   the tables per node (`--node-tables node`): the node budget once per node
#   bits-rank     per rank with `--dense-node-budget max`: the per-rank budget alone, the levels of
#                 levels-node
#   bits-node     per node with `--dense-node-budget max`: bit for bit bits-rank (and levels-node)
#   eps-rank, eps-node   the defaults at ε 10⁻³ and 10⁻⁸ per rank and per node: where Auto takes matrix
#                 levels (at 10⁻⁶ on AVX-512 it took none, job 689962)
#   batched-levels-rank, batched-levels-node, batched-bits-rank, batched-bits-node
#                 as the four above with `--m2l batched` (Batched on every level its budget admits, the
#                 others RCR with the diagonal form): the windows exercised and the budget binding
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
# shellcheck disable=SC2054 # the commas are the binary's list separators
CASE=(--workload w1 --kd 100,500 --eps 1e-6)
# shellcheck disable=SC2054 # the commas are the binary's list separators
EPS=(--workload w1 --kd 100,500 --eps 1e-3,1e-8)
BATCHED=(--near-v cost --near-wx cost --m2l batched --diagonal auto --diagonal-build interpolated
    --pruning default)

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
    case $stage in
        levels-rank) record "$stage" "${CASE[@]}" "${DEFAULTS[@]}" --node-tables rank ;;
        levels-node) record "$stage" "${CASE[@]}" "${DEFAULTS[@]}" --node-tables node ;;
        bits-rank)
            record "$stage" "${CASE[@]}" "${DEFAULTS[@]}" --dense-node-budget max --node-tables rank
            ;;
        bits-node)
            record "$stage" "${CASE[@]}" "${DEFAULTS[@]}" --dense-node-budget max --node-tables node
            ;;
        eps-rank) record "$stage" "${EPS[@]}" "${DEFAULTS[@]}" --node-tables rank ;;
        eps-node) record "$stage" "${EPS[@]}" "${DEFAULTS[@]}" --node-tables node ;;
        batched-levels-rank) record "$stage" "${CASE[@]}" "${BATCHED[@]}" --node-tables rank ;;
        batched-levels-node) record "$stage" "${CASE[@]}" "${BATCHED[@]}" --node-tables node ;;
        batched-bits-rank)
            record "$stage" "${CASE[@]}" "${BATCHED[@]}" --dense-node-budget max --node-tables rank
            ;;
        batched-bits-node)
            record "$stage" "${CASE[@]}" "${BATCHED[@]}" --dense-node-budget max --node-tables node
            ;;
        *)
            echo "unknown stage $stage" >&2
            exit 2
            ;;
    esac
done
