#!/bin/bash
# tools/helmholtz/tasks/ch8-0c3-runs.sh: the runs of Helmholtz CH8.0c3 (docs/helmholtz/tasks/CH8.0c3.md, "Machine
# runs"), from the repository root after building `helmholtz_accuracy` in release:
#
#     tools/helmholtz/tasks/ch8-0c3-runs.sh <binary> <out-dir> <ranks> <threads> <stage…>
#
# Every stage is one launch of `helmholtz_accuracy` (the binary named) at <ranks> ranks with `--threads
# <threads>`, writing <out-dir>/<stage>.r<ranks>.md and .err, with `--levels` (the table "RCR tables by level":
# per level the largest rank's MB, the node's one copy under `--node-tables node`) at ε 10⁻⁶. One setting per
# launch: the build's "RCR tables s" and "evaluate s" (table "Build", the slowest rank's) are reported, so run
# the timed stages in A B B A order. `tools/helmholtz/tasks/ch8-0c3-tables.py <out-dir>…` reads them.
# Stages:
#   rank-<kd>       W1 at kD = <kd> (500 or 1000), the library's defaults (DEFAULTS, with the pruning),
#                   `--node-tables rank`: every rank its own RCR tables
#   node-<kd>       as rank-<kd> with `--node-tables node`: the RCR tables once per node (CH8.0c3)
#   ref-<kd>        as node-<kd>, for 1 × 40 (one rank per node, 40 threads: the checksum)
#   rankmax-1000    as rank-1000 with `--diagonal-budget max`: per rank at the levels of node-1000 (the default
#                   budget per rank sends levels 2–3 to RCR, CH8.0c2a), for the bytes and the checksum
#   rotrank-100     W1 at kD = 100, `--m2l rotation --diagonal off` (every level from 2 RCR, its M2L blocks
#                   stored within the block budget), `--node-tables rank`
#   rotnode-100     as rotrank-100 with `--node-tables node`
#   rotref-100      as rotnode-100, for 1 × 40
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
    echo --workload w1 --kd "$1" --eps 1e-6 --levels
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
    kind=${stage%-*}
    case $kind-$kd in
        rank-500 | rank-1000 | node-500 | node-1000 | ref-500 | ref-1000 | rankmax-1000) ;;
        rotrank-100 | rotnode-100 | rotref-100) ;;
        *)
            echo "unknown stage $stage" >&2
            exit 2
            ;;
    esac
    # shellcheck disable=SC2207 # the case's words, none with spaces
    CASE=($(case_of "$kd"))
    case $kind in
        rank) record "$stage" "${CASE[@]}" "${DEFAULTS[@]}" --node-tables rank ;;
        rankmax) record "$stage" "${CASE[@]}" "${DEFAULTS[@]}" --node-tables rank --diagonal-budget max ;;
        node | ref) record "$stage" "${CASE[@]}" "${DEFAULTS[@]}" --node-tables node ;;
        rotrank) record "$stage" "${CASE[@]}" --m2l rotation --diagonal off --node-tables rank ;;
        rotnode | rotref) record "$stage" "${CASE[@]}" --m2l rotation --diagonal off --node-tables node ;;
    esac
done
