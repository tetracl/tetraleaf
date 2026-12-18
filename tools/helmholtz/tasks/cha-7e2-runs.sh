#!/bin/bash
# tools/helmholtz/tasks/cha-7e2-runs.sh: the runs of Helmholtz CHA.7e2 (docs/helmholtz/tasks/CHA.7e2.md, "Machine runs"),
# from the repository root after building `helmholtz_accuracy` in release
# (`cargo build --release -p tetraleaf-validate --example helmholtz_accuracy`):
#
#     tools/helmholtz/tasks/cha-7e2-runs.sh <binary> <out-dir> <ranks> <stage…>
#
# Every stage is one launch at <ranks> ranks, one thread each (bound one per core, as cha-7d3-runs.sh), of W1 at ε 10⁻⁶
# under the library's defaults (DEFAULTS) with `--work --levels`, writing <out-dir>/<stage>.r<ranks>.<n>.md and .err,
# <n> the stage's launch count in <out-dir> (1, 2, …), so that the timed stages run in A B B A order (`off-500 on-500
# on-500 off-500`). One setting per launch. Stages, each <kind>-<kd>:
#   off-<kd>      the work-weighted cut off (the cut by points), `--evaluations 3`
#   on-<kd>       the cut on (`--work-cut on`), `--evaluations 3`
#   avx2off-<kd>  off-<kd> with `--p2p avx2` (the AVX2 class on an AVX-512 machine: its leaf size, kernels and constants)
#   avx2on-<kd>   on-<kd> with `--p2p avx2`
#   inv-<kd>      the cut on, `--evaluations 1`: the checksum for the invariance across rank counts
# Each invocation appends the machine, the job and the load to <out-dir>/env.txt. TIMEOUT per launch (default 3600 s),
# DRY_RUN (print the launches only). `tools/helmholtz/tasks/cha-7e2-tables.py <out-dir>…` reads the outputs.
set -u
bin=$1
out=$2
ranks=$3
shift 3
mkdir -p "$out"
out=$(cd "$out" && pwd)
if [ "$(uname)" = Darwin ]; then
    export HWLOC_COMPONENTS=${HWLOC_COMPONENTS--darwin}
    cores=$(sysctl -n hw.perflevel0.physicalcpu 2> /dev/null || echo 6)
    launch=(mpirun --mca btl_tcp_if_include lo0 --mca oob_tcp_if_include lo0 --bind-to none
        --host "localhost:$cores" --map-by slot -n "$ranks")
    if [ "$ranks" = 1 ]; then
        launch=()
    else
        # shellcheck disable=SC2016 # expanded by the rank's shell
        launch+=(-x ERR_FILE sh -c 'exec "$@" 2>> "$ERR_FILE"' sh)
    fi
else
    nodes=${SLURM_NNODES:-1}
    per_node=$((ranks / nodes))
    sockets=$(lscpu 2> /dev/null | awk -F: '/^Socket\(s\)/ { gsub(/ /, "", $2); print $2 }')
    sockets=${sockets:-1}
    if [ $((per_node % sockets)) = 0 ]; then
        map=ppr:$((per_node / sockets)):socket:PE=1
    else
        map=ppr:$per_node:node:PE=1
    fi
    launch=(mpirun -n "$ranks" --map-by "$map" --bind-to core)
fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 \
    BLIS_NUM_THREADS=1
TIMEOUT=${TIMEOUT:-3600}
DEFAULTS=(--m2l auto-pw --diagonal auto --near-v cost --near-wx cost --diagonal-build interpolated --pruning default
    --node-tables auto)

if [ -z "${DRY_RUN:-}" ]; then
    {
        echo "# $(date '+%Y-%m-%d %H:%M:%S') $(hostname) job ${SLURM_JOB_ID:-none} nodes ${SLURM_JOB_NODELIST:-$(hostname)} ranks $ranks"
        uname -r
        uptime
    } >> "$out/env.txt"
fi

# `record <stage> <arguments…>`: one launch of the binary under the timeout, its output numbered.
record() {
    local n=1
    while [ -e "$out/$1.r$ranks.$n.md" ]; do
        n=$((n + 1))
    done
    local name=$1.r$ranks.$n
    shift
    local command=(${launch[@]+"${launch[@]}"} "$bin" --threads 1 "$@")
    if [ -n "${DRY_RUN:-}" ]; then
        echo "$name: ${command[*]}"
        return 0
    fi
    export ERR_FILE=$out/$name.err
    {
        echo "# $(date '+%Y-%m-%d %H:%M:%S') $(hostname) job ${SLURM_JOB_ID:-none}"
        echo "# ${command[*]}"
    } > "$out/$name.err"
    timeout "$TIMEOUT" "${command[@]}" < /dev/null > "$out/$name.md" 2>> "$out/$name.err"
    echo "$name: exit $? $(date '+%H:%M:%S')" | tee -a "$out/runs.log"
}

for stage in "$@"; do
    kind=${stage%-*}
    kd=${stage##*-}
    case $kd in
        '' | *[!0-9]*)
            echo "unknown stage $stage" >&2
            exit 2
            ;;
    esac
    P2P=()
    CUT=(--work-cut off)
    EVALUATIONS=3
    case $kind in
        off) ;;
        on) CUT=(--work-cut on) ;;
        avx2off) P2P=(--p2p avx2) ;;
        avx2on)
            P2P=(--p2p avx2)
            CUT=(--work-cut on)
            ;;
        inv)
            CUT=(--work-cut on)
            EVALUATIONS=1
            ;;
        *)
            echo "unknown stage $stage" >&2
            exit 2
            ;;
    esac
    record "$stage" --workload w1 --kd "$kd" --eps 1e-6 --work --levels --evaluations "$EVALUATIONS" \
        "${DEFAULTS[@]}" ${P2P[@]+"${P2P[@]}"} "${CUT[@]}"
done
