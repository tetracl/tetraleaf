#!/bin/bash
# tools/helmholtz/tasks/ch8-5-runs.sh: the runs of Helmholtz CH8.5 (docs/helmholtz/tasks/CH8.5.md, "Machine runs"), from the
# repository root, on two builds of `helmholtz_accuracy` in release (`cargo build --release -p tetraleaf-validate
# --example helmholtz_accuracy`): <before> from the branch's base (the waves' tables on every level with waves), <after>
# from the branch (only on the levels with V pairs). tools/helmholtz/tasks/ch8-9-runs.sh with this task's settings:
#
#     tools/helmholtz/tasks/ch8-5-runs.sh <before> <after> <out-dir> <ranks> <stage…>
#
# Every stage is one launch at <ranks> ranks of one thread each, one rank per core, under the library's every default
# (DEFAULTS: every setting the harness would otherwise name its own), `--work --levels --top --evaluations 1
# --node-memory 20` (the node's peak Pss; memory and checksums only, **never timed**), writing
# <out-dir>/<stage>.r<ranks>x1.<n>.md and .err, <n> the stage's launch count in <out-dir> (1, 2, …). A stage is
# <binary>-<case>, <binary> `before` or `after`.
# Cases:
#   w1k1000e8   W1 at kD = 1000, ε = 10⁻⁸ (N = 7.96 M; the *Done when*'s)
#   w1k500e8    W1 at kD = 500, ε = 10⁻⁸ (N = 1.99 M)
#   w3k500      W3 at kD = 500 with 10⁶ points, ε = 10⁻⁶ (D12)
#   w1k100e8    W1 at kD = 100, ε = 10⁻⁸ (the smoke of the script and the tables; the M6's too, never timed)
# Each invocation appends the machine, the job, its nodes and the load to <out-dir>/env.txt. TIMEOUT per launch
# (default 3600 s), DRY_RUN (print the launches only). `tools/helmholtz/tasks/ch8-5-tables.py <out-dir>` reads the outputs.
set -u
before=$1
after=$2
out=$3
ranks=$4
shift 4
mkdir -p "$out"
out=$(cd "$out" && pwd)
if [ "$(uname)" = Darwin ]; then
    export HWLOC_COMPONENTS=${HWLOC_COMPONENTS--darwin}
    super=$(sysctl -n hw.perflevel0.physicalcpu 2> /dev/null || echo 2)
    performance=$(sysctl -n hw.perflevel1.physicalcpu 2> /dev/null || echo 4)
    cores=$((super + performance))
    launcher=(mpirun --mca btl_tcp_if_include lo0 --mca oob_tcp_if_include lo0 --bind-to none
        --host "localhost:$cores" --map-by slot -n "$ranks")
    if [ "$ranks" = 1 ]; then
        launcher=()
    else
        # Open MPI 5 can splice a stderr line into a stdout table (CH5.3): the ranks write their stderr themselves.
        # shellcheck disable=SC2016 # expanded by the rank's shell
        launcher+=(-x ERR_FILE sh -c 'exec "$@" 2>> "$ERR_FILE"' sh)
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
    launcher=(mpirun -n "$ranks" --map-by "$map" --bind-to core)
fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 \
    BLIS_NUM_THREADS=1
TIMEOUT=${TIMEOUT:-3600}
DEFAULTS=(--m2l auto-pw --diagonal auto --near-v cost --near-wx cost --diagonal-build interpolated --pruning default
    --node-tables auto --global-assignment default --multipole-buffers default --top-bytes default)

if [ -z "${DRY_RUN:-}" ]; then
    {
        echo "# $(date '+%Y-%m-%d %H:%M:%S') $(hostname) job ${SLURM_JOB_ID:-none} nodes ${SLURM_JOB_NODELIST:-$(hostname)} ranks $ranks threads 1"
        uname -r
        free -g 2> /dev/null || true
        uptime
    } >> "$out/env.txt"
fi

# `record <stage> <binary> <arguments…>`: one launch of the binary under the timeout, numbered by the stage's earlier
# launches in <out-dir>.
record() {
    local stage=$1.r${ranks}x1
    local bin=$2
    shift 2
    local n=1
    while [ -e "$out/$stage.$n.md" ]; do
        n=$((n + 1))
    done
    local name=$stage.$n
    local command=(${launcher[@]+"${launcher[@]}"} "$bin" --threads 1 "$@")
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
    echo "$name: exit $?" | tee -a "$out/runs.log"
}

for stage in "$@"; do
    which=${stage%%-*}
    case_name=${stage#*-}
    case $which in
        before) bin=$before ;;
        after) bin=$after ;;
        *)
            echo "unknown binary in stage $stage" >&2
            exit 2
            ;;
    esac
    case $case_name in
        w1k1000e8) problem=(--workload w1 --kd 1000 --eps 1e-8) ;;
        w1k500e8) problem=(--workload w1 --kd 500 --eps 1e-8) ;;
        w3k500) problem=(--workload w3:1000000 --kd 500 --eps 1e-6) ;;
        w1k100e8) problem=(--workload w1 --kd 100 --eps 1e-8) ;;
        *)
            echo "unknown case in stage $stage" >&2
            exit 2
            ;;
    esac
    record "$stage" "$bin" "${problem[@]}" --work --levels --top "${DEFAULTS[@]}" --evaluations 1 --node-memory 20
done
