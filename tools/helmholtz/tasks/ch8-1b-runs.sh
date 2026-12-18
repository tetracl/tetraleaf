#!/bin/bash
# tools/helmholtz/tasks/ch8-1b-runs.sh: the runs of Helmholtz CH8.1b (docs/helmholtz/tasks/CH8.1b.md, "Machine runs"), from
# the repository root after building `helmholtz_accuracy` in release
# (`cargo build --release -p tetraleaf-validate --example helmholtz_accuracy`):
#
#     tools/helmholtz/tasks/ch8-1b-runs.sh <binary> <out-dir> <ranks> <stage…>
#
# As tools/helmholtz/tasks/ch8-1a-runs.sh (its launch, binding and outputs): every stage is one launch at <ranks> ranks, one
# thread each, at ε 10⁻⁶ under the library's defaults (DEFAULTS) with `--levels --top --evaluations 1 --node-memory
# 20`, the work-weighted cut off, writing <out-dir>/<stage>.r<ranks>.md and .err. Bits, memory and traffic only: no
# time here decides anything (the times go to CH8.2), so the sampler runs in every launch. Stages, each <kind>-<kd>:
#   cap-<kd>     W1 at kD = <kd> (500 or 1000) under the replicated top's default byte cap (`--top-bytes default`,
#                1 GiB per node)
#   off-<kd>     as cap-<kd> without the byte cap (`--top-bytes off`: CH8.1a's top)
#   w3cap-<kd>   W3 at 10⁶ points (D12) at kD = <kd> (500), the default cap
#   w3off-<kd>   as w3cap-<kd> without the byte cap
#   smoke-<kd>   W1 at kD = <kd> (100; the M6's check of the script and tables), the default cap, no sampler
# Each invocation appends the machine, the job, its nodes and the memory to <out-dir>/env.txt. TIMEOUT per launch
# (default 3600 s), DRY_RUN (print the launches only). `tools/helmholtz/tasks/ch8-1b-tables.py <out-dir>…` reads the outputs.
set -u
bin=$1
out=$2
ranks=$3
shift 3
mkdir -p "$out"
out=$(cd "$out" && pwd)
if [ "$(uname)" = Darwin ]; then
    export HWLOC_COMPONENTS=${HWLOC_COMPONENTS--darwin}
    # The Super and Performance cores (the M6's 2 + 4; tools/m6/machine.md), as the sweeps use.
    super=$(sysctl -n hw.perflevel0.physicalcpu 2> /dev/null || echo 2)
    performance=$(sysctl -n hw.perflevel1.physicalcpu 2> /dev/null || echo 4)
    cores=$((super + performance))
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
        free -g 2> /dev/null || true
        uptime
    } >> "$out/env.txt"
fi

# `record <stage> <arguments…>`: one launch of the binary under the timeout.
record() {
    local name=$1.r$ranks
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
    echo "$name: exit $?" | tee -a "$out/runs.log"
}

for stage in "$@"; do
    kd=${stage#*-}
    kind=${stage%-*}
    case $kind-$kd in
        cap-500 | cap-1000 | off-500 | off-1000 | w3cap-500 | w3off-500 | smoke-100) ;;
        *)
            echo "unknown stage $stage" >&2
            exit 2
            ;;
    esac
    case $kind in
        w3*) workload=w3:1000000 ;;
        *) workload=w1 ;;
    esac
    case $kind in
        off | w3off) top=off ;;
        *) top=default ;;
    esac
    memory=(--node-memory 20)
    if [ "$kind" = smoke ]; then
        memory=()
    fi
    record "$stage" --workload "$workload" --kd "$kd" --eps 1e-6 --levels --top --evaluations 1 \
        --work-cut off --top-bytes "$top" "${DEFAULTS[@]}" ${memory[@]+"${memory[@]}"}
done
