#!/bin/bash
# tools/helmholtz/tasks/cha-7d2-runs.sh: the runs of Helmholtz CHA.7d2 (docs/helmholtz/tasks/CHA.7d2.md, "Machine runs"),
# from the repository root after building `helmholtz_accuracy` in release:
#
#     tools/helmholtz/tasks/cha-7d2-runs.sh <binary> <out-dir> <ranks> <stage…>
#
# Every stage is one launch of `helmholtz_accuracy` (the binary named) at <ranks> ranks, one thread each, writing
# <out-dir>/<stage>.r<ranks>.md and .err, at ε 10⁻⁶ with `--work --levels --evaluations 3` (the last evaluation's
# times) under the library's defaults (DEFAULTS, `--m2l auto-pw`, `--node-tables auto`) unless the stage names
# otherwise. One setting per launch (Kathleen's run-order drift, CH4.3b2c §6). The ranks are bound one per core: on
# Linux `--map-by ppr:<ranks per socket>:socket:PE=1` over the job's nodes (SLURM_NNODES, default 1) where the ranks per
# node divide by the sockets, else `ppr:<ranks per node>:node:PE=1`; on macOS a smoke run only (no timing there).
# Stages (fit-* the fit set, ver-* the verification set; <kd> as named):
#   fit-w1-<kd>     W1 at kD = <kd> (50, 200, 1000)
#   fit-w3-500      W3 at 10⁶ points (D12) at kD = 500
#   fit-bat-100     W1 at kD = 100, `--m2l batched` (Batched on every level its budget admits)
#   fit-den-100     W1 at kD = 100, `--m2l dense`
#   fit-pw-<kd>     W1 at kD = <kd> (200, 1000), `--diagonal off`: the waves and RCR on the levels the form took
#   fit-pw3-500     W3 at 10⁶ points at kD = 500, `--diagonal off`
#   ver-w1-<kd>     W1 at kD = <kd> (100, 500)
#   ver-bat-500     W1 at kD = 500, `--m2l batched`
#   ver-den-500     W1 at kD = 500, `--m2l dense`
#   ver-avx2-500    W1 at kD = 500, `--p2p avx2` (the AVX2 class on an AVX-512 machine)
#   smoke-w1-30     W1 at kD = 30 (a smoke run of the tables, not a measurement)
# Each invocation appends the machine, the job and the load to <out-dir>/env.txt.
# TIMEOUT per launch (default 3600 s), DRY_RUN (print the launches only).
# `tools/helmholtz/cha-7d2-fit.py <fit files…>` fits the constants; `cha-7d2-tables.py <out-dir>…` the report's tables.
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
DEFAULTS=(--near-v cost --near-wx cost --diagonal-build interpolated --pruning default --node-tables auto)

if [ -z "${DRY_RUN:-}" ]; then
    {
        echo "# $(date '+%Y-%m-%d %H:%M:%S') $(hostname) job ${SLURM_JOB_ID:-none} nodes ${SLURM_JOB_NODELIST:-$(hostname)} ranks $ranks"
        uname -r
        uptime
    } >> "$out/env.txt"
fi

# `record <stage> <arguments…>`: one launch of the binary under the timeout.
record() {
    local n=$1.r$ranks
    shift
    local command=(${launch[@]+"${launch[@]}"} "$bin" --threads 1 "$@")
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
    case $stage in
        fit-w1-50 | fit-w1-200 | fit-w1-1000 | fit-w3-500 | fit-bat-100 | fit-den-100) ;;
        fit-pw-200 | fit-pw-1000 | fit-pw3-500) ;;
        ver-w1-100 | ver-w1-500 | ver-bat-500 | ver-den-500 | ver-avx2-500 | smoke-w1-30) ;;
        *)
            echo "unknown stage $stage" >&2
            exit 2
            ;;
    esac
    kd=${stage##*-}
    kind=${stage#*-}
    kind=${kind%-*}
    case $kind in
        w3 | pw3) workload=w3:1000000 ;;
        *) workload=w1 ;;
    esac
    M2L=(--m2l auto-pw)
    DIAGONAL=(--diagonal auto)
    P2P=()
    case $kind in
        bat) M2L=(--m2l batched) ;;
        den) M2L=(--m2l dense) ;;
        avx2) P2P=(--p2p avx2) ;;
        pw | pw3) DIAGONAL=(--diagonal off) ;;
    esac
    record "$stage" --workload "$workload" --kd "$kd" --eps 1e-6 --work --levels --evaluations 3 \
        "${M2L[@]}" "${DIAGONAL[@]}" ${P2P[@]+"${P2P[@]}"} "${DEFAULTS[@]}"
done
