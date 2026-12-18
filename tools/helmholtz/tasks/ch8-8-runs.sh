#!/bin/bash
# tools/helmholtz/tasks/ch8-8-runs.sh: the runs of Helmholtz CH8.8 (docs/helmholtz/tasks/CH8.8.md, "Machine runs"), from the
# repository root after building `helmholtz_accuracy` in release
# (`cargo build --release -p tetraleaf-validate --example helmholtz_accuracy`); tools/helmholtz/tasks/ch8-7-runs.sh with this
# task's cases and settings:
#
#     tools/helmholtz/tasks/ch8-8-runs.sh <binary> <out-dir> <ranks> <stage…>
#
# Every stage is one launch at <ranks> ranks of THREADS threads each (default 1) under the library's defaults (DEFAULTS:
# every setting the harness would otherwise name its own: the byte cap 4 GiB per node, `Assigned`), `--work --levels
# --top`, writing <out-dir>/<stage>.r<ranks>x<threads>.<n>.md and .err, <n> the stage's launch count in <out-dir> (1,
# 2, …). One setting per launch. A stage is <setting>-<case>.
# Cases (ε 10⁻⁶):
#   w1k500 w1k1000   W1 at kD = 500, 1000 (N from the wavelength: 1.99, 7.96 M)
#   w3k500           W3 at kD = 500 with 10⁶ points (D12)
#   w1k100           W1 at kD = 100 (the M6's smoke of the script and the tables; not timed there)
# Settings (the multipole exchange's buffers, `--multipole-buffers`; timed ones `--evaluations 3`):
#   pl         every level's buffers (`per-level`, before CH8.8), timed
#   sh         one level's at a time (`shared`), timed
#   plmem      pl, `--evaluations 1 --node-memory 20` (the node's peak Pss; not timed)
#   shmem      sh, the same
#   sh1024mem  shmem with `--top-bytes node:1024` (the cap of CH8.1b, against 4 GiB under `shared`)
# LAUNCHER=oversubscribed launches more ranks per node than cores (`--oversubscribe --map-by ppr:<k>:node --bind-to
# none`, PSM2 shared contexts; CH8.2's counted rows); otherwise one rank per core (`--map-by
# ppr:<per socket>:socket:PE=<threads> --bind-to core`), as ch8-7-runs.sh.
# Each invocation appends the machine, the job, its nodes and the load to <out-dir>/env.txt. TIMEOUT per launch
# (default 3600 s), DRY_RUN (print the launches only), GATE=1 (the quiet gate of ch8-2-runs.sh, for a shared machine;
# Kathleen's nodes are exclusive and run without it). `tools/helmholtz/tasks/ch8-8-tables.py <out-root>` reads the outputs.
set -u
bin=$1
out=$2
ranks=$3
shift 3
mkdir -p "$out"
out=$(cd "$out" && pwd)
threads=${THREADS:-1}
if [ "$(uname)" = Darwin ]; then
    export HWLOC_COMPONENTS=${HWLOC_COMPONENTS--darwin}
    super=$(sysctl -n hw.perflevel0.physicalcpu 2> /dev/null || echo 2)
    performance=$(sysctl -n hw.perflevel1.physicalcpu 2> /dev/null || echo 4)
    cores=$((super + performance))
    bound=(mpirun --mca btl_tcp_if_include lo0 --mca oob_tcp_if_include lo0 --bind-to none
        --host "localhost:$cores" --map-by slot -n "$ranks")
    if [ "$ranks" = 1 ]; then
        bound=()
    else
        # Open MPI 5 can splice a stderr line into a stdout table (CH5.3): the ranks write their stderr themselves.
        # shellcheck disable=SC2016 # expanded by the rank's shell
        bound+=(-x ERR_FILE sh -c 'exec "$@" 2>> "$ERR_FILE"' sh)
    fi
    # More ranks than the six slots (the counted part's smoke): Open MPI 5's own oversubscription.
    oversubscribed=(mpirun --mca btl_tcp_if_include lo0 --mca oob_tcp_if_include lo0 --bind-to none
        --host "localhost:$cores" --map-by slot:OVERSUBSCRIBE -n "$ranks"
        -x ERR_FILE sh -c 'exec "$@" 2>> "$ERR_FILE"' sh)
else
    nodes=${SLURM_NNODES:-1}
    per_node=$((ranks / nodes))
    sockets=$(lscpu 2> /dev/null | awk -F: '/^Socket\(s\)/ { gsub(/ /, "", $2); print $2 }')
    sockets=${sockets:-1}
    if [ $((per_node % sockets)) = 0 ]; then
        map=ppr:$((per_node / sockets)):socket:PE=$threads
    else
        map=ppr:$per_node:node:PE=$threads
    fi
    bound=(mpirun -n "$ranks" --map-by "$map" --bind-to core)
    oversubscribed=(mpirun -n "$ranks" --oversubscribe --map-by "ppr:$per_node:node" --bind-to none
        -x PSM2_SHAREDCONTEXTS=1)
fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 \
    BLIS_NUM_THREADS=1
TIMEOUT=${TIMEOUT:-3600}
QUIET=${QUIET:-150}
gate=false
[ "${GATE:-0}" = 1 ] && gate=true

# The CPU percentage of every process but ps itself outside this script's process group and the launch's, and but
# this user's FMM examples and Open MPI 5's launcher daemons (ch2-1d3c2-runs.sh's `others`).
group=$(ps -o pgid= -p $$ | tr -d ' ')
others() {
    ps -A -o %cpu=,pgid=,user=,comm= | awk -v me="$group" -v user="$(id -un)" \
        '$2 != me && $4 !~ /(^| |\/)ps$/ &&
         !($3 == user && $4 ~ /^(helmholtz_|prterun|prted)/) { s += $1 } END { printf "%d", s }'
}
DEFAULTS=(--m2l auto-pw --diagonal auto --near-v cost --near-wx cost --diagonal-build interpolated --pruning default
    --node-tables auto --global-assignment default)

if [ -z "${DRY_RUN:-}" ]; then
    {
        echo "# $(date '+%Y-%m-%d %H:%M:%S') $(hostname) job ${SLURM_JOB_ID:-none} nodes ${SLURM_JOB_NODELIST:-$(hostname)} ranks $ranks threads $threads"
        uname -r
        free -g 2> /dev/null || true
        uptime
    } >> "$out/env.txt"
fi

# `record <stage> <launcher: bound|oversubscribed> <arguments…>`: one launch of the binary under the timeout, numbered
# by the stage's earlier launches in <out-dir>.
record() {
    local stage=$1.r${ranks}x$threads
    local launcher=$2
    shift 2
    local n=1
    while [ -e "$out/$stage.$n.md" ]; do
        n=$((n + 1))
    done
    local name=$stage.$n
    local command
    if [ "$launcher" = oversubscribed ]; then
        command=(${oversubscribed[@]+"${oversubscribed[@]}"} "$bin" --threads "$threads" "$@")
    else
        command=(${bound[@]+"${bound[@]}"} "$bin" --threads "$threads" "$@")
    fi
    if [ -n "${DRY_RUN:-}" ]; then
        echo "$name: ${command[*]}"
        return 0
    fi
    if $gate; then
        while [ "$(others)" -gt "$QUIET" ]; do sleep 10; done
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
    setting=${stage%%-*}
    case_name=${stage#*-}
    eps=1e-6
    case $case_name in
        w1k100) problem=(--workload w1 --kd 100) ;;
        w1k500) problem=(--workload w1 --kd 500) ;;
        w1k1000) problem=(--workload w1 --kd 1000) ;;
        w3k500) problem=(--workload w3:1000000 --kd 500) ;;
        *)
            echo "unknown case in stage $stage" >&2
            exit 2
            ;;
    esac
    timed=(--top-bytes default --evaluations 3)
    memory=(--evaluations 1 --node-memory 20)
    case $setting in
        pl) settings=(--multipole-buffers per-level "${timed[@]}") ;;
        sh) settings=(--multipole-buffers shared "${timed[@]}") ;;
        plmem) settings=(--multipole-buffers per-level --top-bytes default "${memory[@]}") ;;
        shmem) settings=(--multipole-buffers shared --top-bytes default "${memory[@]}") ;;
        sh1024mem) settings=(--multipole-buffers shared --top-bytes node:1024 "${memory[@]}") ;;
        *)
            echo "unknown setting in stage $stage" >&2
            exit 2
            ;;
    esac
    record "$stage" "${LAUNCHER:-bound}" "${problem[@]}" --eps "$eps" --work --levels --top "${DEFAULTS[@]}" "${settings[@]}"
done
