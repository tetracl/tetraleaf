#!/bin/bash
# tools/helmholtz/group-c-runs.sh: the machine runs of Helmholtz group C (docs/helmholtz/tasks/group-c.md, "Machine
# runs"), from the repository root after building `helmholtz_accuracy` in release
# (`cargo build --release -p tetraleaf-validate --example helmholtz_accuracy`):
#
#     tools/helmholtz/group-c-runs.sh <out-dir> <stage> <binary…>
#
# Each launch runs `helmholtz_accuracy --levels` on one case at one ε and one split (ranks × threads), writing
# <out-dir>/<stage>/<name>.md (stdout) and .err, and a line per launch in <out-dir>/runs.log. Stages:
#   drift <b>   CH4.3f, Kathleen's drift within a launch (CH4.3b2c §6; review 2026-11-24, B12): W3 at N = 10⁶,
#               kD = 200, ε 10⁻⁶ and 10⁻⁸, CH4.3b2c's settings with `--diagonal off,off,off,off` (the same setting
#               four times, a build each), at 1 × T and at 2 × T/2 (a rank per socket), at 1 × T under
#               `numactl --interleave=all`, and at 1 × T with one build and `--evaluations 4`; three rounds. A sampler
#               writes `numastat -p` of the example's processes every 5 s beside each launch (<name>.numa).
# MACHINE (K, L or M; from Slurm, /data/ucahtbe or neither), TIMEOUT per launch (default 1800 s), DRY_RUN (print the
# launches only), GATE=1 (wait for a quiet machine before each launch; QUIET in % of a core, default 50), as
# tools/helmholtz/ch4-7b2d1-runs.sh. `tools/helmholtz/group-c-tables.py <stage> <out-dir>…` reads the outputs. Times are
# read on Kathleen's exclusive nodes and a quiet locust only, never asserted.
set -u
out=$1
stage=$2
shift 2
mkdir -p "$out/$stage"
out=$(cd "$out" && pwd)
if [ "$(uname)" = Darwin ]; then
    export HWLOC_COMPONENTS=${HWLOC_COMPONENTS--darwin}
    cores=6
else
    cores=$(env -u OMP_NUM_THREADS nproc)
fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 \
    BLIS_NUM_THREADS=1
if [ -n "${SLURM_JOB_ID:-}" ]; then
    slurm=1 MACHINE=${MACHINE:-K}
elif [ -d /data/ucahtbe ]; then
    slurm=0 MACHINE=${MACHINE:-L}
else
    slurm=0 MACHINE=${MACHINE:-M}
fi
TIMEOUT=${TIMEOUT:-1800}
QUIET=${QUIET:-50}
gate=false
[ "${GATE:-0}" = 1 ] && gate=true

# `note <line>`: a line in runs.log and on stdout.
note() { echo "$*" | tee -a "$out/runs.log"; }

# The CPU percentage of every process outside this script's process group, but ps itself and this user's FMM examples
# and Open MPI 5's launcher daemons (tools/helmholtz/ch9-1-runs.sh's gate).
group=$(ps -o pgid= -p $$ | tr -d ' ')
others() {
    ps -A -o %cpu=,pgid=,user=,comm= | awk -v me="$group" -v user="$(id -un)" \
        '$2 != me && $4 !~ /(^| |\/)ps$/ &&
         !($3 == user && $4 ~ /^(helmholtz_|prterun|prted|python3|numastat|sleep)/) { s += $1 }
         END { printf "%d", s }'
}

# `mpi <ranks> <threads>`: the launcher of a split on one node (tools/helmholtz/ch4-7b2d1-runs.sh's).
mpi() {
    local r=$1 t=$2
    if [ "$(uname)" = Darwin ]; then
        echo "mpirun --mca btl_tcp_if_include lo0 --mca oob_tcp_if_include lo0 --bind-to none --host localhost:$cores --map-by slot -n $r"
    elif [ "$slurm" = 1 ] && [ $((r % 2)) -eq 0 ]; then
        echo "mpirun --report-bindings --map-by ppr:$((r / 2)):socket:PE=$t --bind-to core -n $r"
    else
        echo "mpirun --report-bindings --map-by slot:PE=$t --bind-to core -n $r"
    fi
}

# `sampler <file>`: `numastat -p` of the example's processes every 5 s, until killed.
sampler() {
    local file=$1
    command -v numastat > /dev/null || return 0
    while :; do
        echo "## $(date +%T)"
        numastat -p helmholtz_accuracy 2> /dev/null | sed -n '/Total/p;/^PID/p;/^---/d'
        sleep 5
    done > "$file"
}

# `run <name> <binary> <ranks>x<threads> <prefix command or -> <options…>`: one launch under the timeout (and the
# gate), with the NUMA sampler beside it.
run() {
    local n=$1 binary=$2 split=$3 prefix=$4
    shift 4
    local r=${split%x*} t=${split#*x}
    local md=$out/$stage/$n.md err=$out/$stage/$n.err
    local pre=()
    [ "$prefix" != - ] && read -r -a pre <<< "$prefix"
    # Word splitting of the launcher is intended.
    # shellcheck disable=SC2046,SC2207
    local command=($(mpi "$r" "$t") ${pre[@]+"${pre[@]}"} "$binary" --levels --threads "$t" "$@")
    if [ -n "${DRY_RUN:-}" ]; then
        echo "$n: ${command[*]}"
        return 0
    fi
    if $gate; then
        while [ "$(others)" -gt "$QUIET" ]; do sleep 10; done
    fi
    local start=$SECONDS
    {
        echo "# $(date '+%Y-%m-%d %H:%M:%S') $(hostname) job ${SLURM_JOB_ID:-none} load $(uptime | sed 's/.*load average[s]*: //')"
        echo "# ${command[*]}"
    } > "$err"
    sampler "$out/$stage/$n.numa" &
    local sampler_pid=$!
    timeout "$TIMEOUT" "${command[@]}" < /dev/null > "$md" 2>> "$err"
    local status=$?
    kill "$sampler_pid" 2> /dev/null
    wait "$sampler_pid" 2> /dev/null
    [ "$status" = 0 ] || echo "FAILED: exit $status" >> "$err"
    note "$stage/$n: exit $status, $((SECONDS - start)) s, $(date +%T)"
    return "$status"
}

{
    echo "# $(date '+%Y-%m-%d %H:%M:%S') $(hostname) job ${SLURM_JOB_ID:-none} nodes ${SLURM_JOB_NODELIST:-$(hostname)} stage $stage $*"
    uname -r
    uptime
    command -v numactl > /dev/null && numactl -H
} >> "$out/env.txt"

# CH4.3b2c's settings (its runs script's COMMON), so that its §6 table repeats.
CH4_3B2C=(--near-v cost --near-wx cost --m2l auto-pw --diagonal-build interpolated)

case $stage in
drift)
    b=$1
    half=$((cores / 2))
    for round in 1 2 3; do
        for eps in 1e-6 1e-8; do
            w3=(--workload w3:1000000 --kd 200 --eps "$eps" "${CH4_3B2C[@]}")
            run "w3-200-$eps-1x$cores-off4-r$round" "$b" "1x$cores" - "${w3[@]}" --evaluations 2 \
                --diagonal off,off,off,off
            run "w3-200-$eps-2x$half-off4-r$round" "$b" "2x$half" - "${w3[@]}" --evaluations 2 \
                --diagonal off,off,off,off
            run "w3-200-$eps-1x$cores-interleave-off4-r$round" "$b" "1x$cores" "numactl --interleave=all" \
                "${w3[@]}" --evaluations 2 --diagonal off,off,off,off
            run "w3-200-$eps-1x$cores-eval4-r$round" "$b" "1x$cores" - "${w3[@]}" --evaluations 4 --diagonal off
        done
    done
    ;;
*)
    echo "group-c-runs.sh: unknown stage $stage" >&2
    exit 2
    ;;
esac
