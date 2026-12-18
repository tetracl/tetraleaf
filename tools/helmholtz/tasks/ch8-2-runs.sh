#!/bin/bash
# tools/helmholtz/tasks/ch8-2-runs.sh: the runs of Helmholtz CH8.2 (docs/helmholtz/tasks/CH8.2.md, "Machine runs"), from the
# repository root after building `helmholtz_accuracy` in release
# (`cargo build --release -p tetraleaf-validate --example helmholtz_accuracy`):
#
#     tools/helmholtz/tasks/ch8-2-runs.sh <binary> <out-dir> <ranks> <stage…>
#
# Every stage is one launch at <ranks> ranks of THREADS threads each (default 1), at ε 10⁻⁶ under the library's
# defaults (DEFAULTS: every setting the harness would otherwise name its own, the byte cap included), `--work --levels
# --top`, writing <out-dir>/<stage>.r<ranks>x<threads>.<n>.md and .err, <n> the stage's launch count in <out-dir> (1, 2,
# …), so that settings run in A B B A order by listing them so. One setting per launch. A stage is <setting>-<case>.
# Cases:
#   w1k250 w1k354 w1k500 w1k1000   W1 at kD = 250, 354, 500, 1000 (N from the wavelength: 0.50, 1.00, 1.99, 7.96 M)
#   w3k500 w3hk500 w3dk500         W3 at kD = 500 with 10⁶ (D12), 0.5 × 10⁶ and 2 × 10⁶ points
#   w1k100                         W1 at kD = 100 (the M6's smoke of the script and the tables; not timed there)
# Settings (timed ones run `--evaluations 3` without the node-memory sampler):
#   base      the defaults: the cut off, the byte cap 1 GiB per node, the routing the library's
#   cuton     base with `--work-cut on`
#   avx2      base with `--p2p avx2` (the AVX2 class on an AVX-512 machine)
#   avx2on    avx2 with `--work-cut on`
#   cap4096   base with `--top-bytes node:4096`
#   capoff    base with `--top-bytes off` (no byte cap)
#   direct    base with `--routing direct`
#   mem       base, `--evaluations 1 --node-memory 20` (the node's peak Pss; not timed)
#   mem4096   cap4096 likewise
#   memoff    capoff likewise
#   counted   mem, oversubscribed (`--oversubscribe --map-by ppr:<ranks/nodes>:node --bind-to none`, PSM2's shared
#             contexts): held boxes, R, the exchange's buffers, Pss, the checksum; never timed
# The binding: one rank per core (`--map-by ppr:<per socket>:socket:PE=<threads> --bind-to core`), as ch8-1b-runs.sh.
# Each invocation appends the machine, the job, its nodes and the load to <out-dir>/env.txt. TIMEOUT per launch
# (default 3600 s), DRY_RUN (print the launches only), GATE=1 (before each launch, wait until every process outside this
# script's and the launch's process groups, but this user's FMM examples and Open MPI 5's launcher daemons, takes at most
# QUIET % of a core, default 150; as tools/helmholtz/ch2-1d3c2-runs.sh, for a shared machine such as locust, where other
# projects' builds run under the same account; Kathleen's nodes are exclusive and run without it). `tools/helmholtz/tasks/ch8-2-tables.py <out-dir>…` reads the outputs.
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
    oversubscribed=(${bound[@]+"${bound[@]}"})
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
    --node-tables auto)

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
    case $case_name in
        w1k100) problem=(--workload w1 --kd 100) ;;
        w1k250) problem=(--workload w1 --kd 250) ;;
        w1k354) problem=(--workload w1 --kd 354) ;;
        w1k500) problem=(--workload w1 --kd 500) ;;
        w1k1000) problem=(--workload w1 --kd 1000) ;;
        w3k500) problem=(--workload w3:1000000 --kd 500) ;;
        w3hk500) problem=(--workload w3:500000 --kd 500) ;;
        w3dk500) problem=(--workload w3:2000000 --kd 500) ;;
        *)
            echo "unknown case in stage $stage" >&2
            exit 2
            ;;
    esac
    timed=(--evaluations 3)
    sampled=(--evaluations 1 --node-memory 20)
    launcher=bound
    case $setting in
        base) settings=(--work-cut off --top-bytes default "${timed[@]}") ;;
        cuton) settings=(--work-cut on --top-bytes default "${timed[@]}") ;;
        avx2) settings=(--work-cut off --top-bytes default --p2p avx2 "${timed[@]}") ;;
        avx2on) settings=(--work-cut on --top-bytes default --p2p avx2 "${timed[@]}") ;;
        cap4096) settings=(--work-cut off --top-bytes node:4096 "${timed[@]}") ;;
        capoff) settings=(--work-cut off --top-bytes off "${timed[@]}") ;;
        direct) settings=(--work-cut off --top-bytes default --routing direct "${timed[@]}") ;;
        mem) settings=(--work-cut off --top-bytes default "${sampled[@]}") ;;
        mem4096) settings=(--work-cut off --top-bytes node:4096 "${sampled[@]}") ;;
        memoff) settings=(--work-cut off --top-bytes off "${sampled[@]}") ;;
        counted)
            settings=(--work-cut off --top-bytes default "${sampled[@]}")
            launcher=oversubscribed
            ;;
        *)
            echo "unknown setting in stage $stage" >&2
            exit 2
            ;;
    esac
    record "$stage" "$launcher" "${problem[@]}" --eps 1e-6 --work --levels --top "${DEFAULTS[@]}" "${settings[@]}"
done
