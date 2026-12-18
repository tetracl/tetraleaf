#!/bin/bash
# tools/helmholtz/tasks/ch8-0d-runs.sh: the runs of Helmholtz CH8.0d (docs/helmholtz/tasks/CH8.0d.md, "Machine runs"), from
# the repository root after building `helmholtz_accuracy` in release:
#
#     tools/helmholtz/tasks/ch8-0d-runs.sh <binary> <out-dir> <ranks> <threads> <stage…>
#
# Every stage is one launch of `helmholtz_accuracy` (the binary named) at <ranks> ranks with `--threads <threads>`,
# writing <out-dir>/<stage>.r<ranks>t<threads>.md and .err (`.mem.md` and `.mem.err` with MEMORY=1), at ε 10⁻⁶ with
# `--levels --evaluations 3`, the library's defaults with the pruning (DEFAULTS) unless the stage names otherwise.
# MEMORY=1 adds `--node-memory 20`, the resident memory per node sampled every 20 ms (the table "Node memory"); the
# sampler slows the ranks, so the timed passes run without it. One setting per launch: run the timed stages in
# A B B A order. `tools/helmholtz/tasks/ch8-0d-tables.py <out-dir>…` reads them.
# Stages (<kind>-<kd>):
#   rank-<kd>     W1 at kD = <kd> (100, 500 or 1000), `--node-tables rank`: every rank its own tables
#   node-<kd>     as rank-<kd> with `--node-tables node`: the tables, the signatures, one copy per node
#   sigrank-<kd>  as node-<kd> with `--signatures rank`: the source signatures per rank (CH8.0c2a's setting)
#   batrank-<kd>  W1, `--m2l batched` (Batched on every level its dense budget admits), `--node-tables rank`
#   batnode-<kd>  as batrank-<kd> with `--node-tables node`
#   denrank-<kd>  W1, `--m2l dense` (Dense on every level its dense budget admits), `--node-tables rank`
#   dennode-<kd>  as denrank-<kd> with `--node-tables node`
#   w3rank-<kd>   W3 at 10⁶ points (D12) at kD = <kd> (500), `--node-tables rank`
#   w3node-<kd>   as w3rank-<kd> with `--node-tables node`
#   w2rank-<kd>   W2 (the sphere) at kD = <kd> (30: Auto takes a Batched level on AVX-512), `--node-tables rank`
#   w2node-<kd>   as w2rank-<kd> with `--node-tables node`
# Each invocation also appends the machine's memory and the shared-memory directories to <out-dir>/env.txt.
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
DEFAULTS=(--near-v cost --near-wx cost --diagonal auto --diagonal-build interpolated --pruning default)
suffix=
memory=()
if [ -n "${MEMORY:-}" ]; then
    suffix=.mem
    memory=(--node-memory 20)
fi

if [ -z "${DRY_RUN:-}" ]; then
    {
        echo "# $(date '+%Y-%m-%d %H:%M:%S') $(hostname) job ${SLURM_JOB_ID:-none} ranks $ranks threads $threads"
        uname -r
        free -g 2> /dev/null || true
        df -h /dev/shm "${TMPDIR:-/tmp}" 2> /dev/null || true
        uptime
    } >> "$out/env.txt"
fi

# `record <stage> <arguments…>`: one launch of the binary under the timeout.
record() {
    local n=$1.r${ranks}t$threads$suffix
    shift
    local command=(${launch[@]+"${launch[@]}"} "$bin" --threads "$threads" "$@" ${memory[@]+"${memory[@]}"})
    if [ -n "${DRY_RUN:-}" ]; then
        echo "$n: ${command[*]}"
        return 0
    fi
    export ERR_FILE=$out/$n.err
    {
        echo "# $(date '+%Y-%m-%d %H:%M:%S') $(hostname) job ${SLURM_JOB_ID:-none}"
        echo "# ${command[*]}"
    } > "$out/$n.err"
    timeout "$TIMEOUT" "${command[@]}" < /dev/null > "$out/$n.md" 2>> "$out/$n.err"
    echo "$n: exit $?" | tee -a "$out/runs.log"
}

for stage in "$@"; do
    kd=${stage#*-}
    kind=${stage%-*}
    case $kind-$kd in
        rank-100 | rank-500 | rank-1000 | node-100 | node-500 | node-1000) ;;
        sigrank-500 | sigrank-1000) ;;
        batrank-100 | batrank-500 | batnode-100 | batnode-500) ;;
        denrank-100 | denrank-500 | dennode-100 | dennode-500) ;;
        w3rank-500 | w3node-500 | w2rank-30 | w2node-30) ;;
        *)
            echo "unknown stage $stage" >&2
            exit 2
            ;;
    esac
    case $kind in
        w3*) workload=w3:1000000 ;;
        w2*) workload=w2 ;;
        *) workload=w1 ;;
    esac
    CASE=(--workload "$workload" --kd "$kd" --eps 1e-6 --levels --evaluations 3)
    case $kind in
        bat*) M2L=(--m2l batched) ;;
        den*) M2L=(--m2l dense) ;;
        *) M2L=(--m2l auto-pw) ;;
    esac
    case $kind in
        rank | batrank | denrank | w3rank | w2rank) TABLES=(--node-tables rank) ;;
        node | batnode | dennode | w3node | w2node) TABLES=(--node-tables node) ;;
        sigrank) TABLES=(--node-tables node --signatures rank) ;;
    esac
    record "$stage" "${CASE[@]}" "${M2L[@]}" "${DEFAULTS[@]}" "${TABLES[@]}"
done
