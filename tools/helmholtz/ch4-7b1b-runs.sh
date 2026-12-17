#!/bin/bash
# tools/helmholtz/ch4-7b1b-runs.sh: the runs of Helmholtz CH4.7b1b (docs/helmholtz/tasks/CH4.7b1b.md, "Machine runs"), from
# the repository root after building the examples in release
# (`cargo build --release -p tetraleaf-validate --example helmholtz_table_build --example helmholtz_accuracy`):
#
#     tools/helmholtz/ch4-7b1b-runs.sh <out-dir> sweep <helmholtz_table_build>
#     tools/helmholtz/ch4-7b1b-runs.sh <out-dir> fmm <helmholtz_accuracy>
#
# sweep: `helmholtz_table_build` at every point of the plan's grid ("The grid"), one point per launch, pinned to one
#   core (`taskset -c $CORE`, default 2, on Linux), three rounds (forward, reversed, forward); each launch writes
#   <out-dir>/sweep/<family>-<k̂>-<ε>[-p<p>]-<tag>-<round>.md, tag `fit` or `held` (the plan's held-out points).
# fmm: CH4.7a's cases at their splits (tools/helmholtz/ch4-7a-runs.sh's `smoke`, `--settings defaults --levels`), three
#   launches, into <out-dir>/fmm-1, fmm-2, fmm-3; the table "M2L tables by level" holds the model ("modelled s").
#
# MACHINE, P2P, TIMEOUT, DRY_RUN, GATE=1 (with QUIET, DURING, RETRIES) as tools/helmholtz/ch4-7a-runs.sh, whose quiet
# gate this copies. `tools/helmholtz/ch4-7b1b-fit.py` reads the outputs. Times are read on Kathleen's exclusive nodes
# and a quiet locust only, never asserted.
set -u
out=$1
stage=$2
binary=$3
mkdir -p "$out"
out=$(cd "$out" && pwd)
here=$(cd "$(dirname "$0")" && pwd)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 \
    BLIS_NUM_THREADS=1
TIMEOUT=${TIMEOUT:-600}
QUIET=${QUIET:-50}
DURING=${DURING:-100}
RETRIES=${RETRIES:-2}
CORE=${CORE:-2}
# With GATE=1 also the one-minute load average (Linux): a launch starts below LOAD_MAX and is repeated if the load
# after it exceeds LOAD_MAX (ps's %CPU is a lifetime average and misses short bursts of other jobs).
LOAD_MAX=${LOAD_MAX:-8}
gate=false
[ "${GATE:-0}" = 1 ] && gate=true
pin=()
[ "$(uname)" = Linux ] && command -v taskset > /dev/null && pin=(taskset -c "$CORE")

note() { echo "$*" | tee -a "$out/runs.log"; }

# The CPU percentage of every process outside this script's process group and the launch's, but ps itself and this
# user's FMM examples and Open MPI 5's launcher daemons (tools/helmholtz/ch9-1-runs.sh's gate).
group=$(ps -o pgid= -p $$ | tr -d ' ')
others() {
    ps -A -o %cpu=,pgid=,user=,comm= | awk -v me="$group" -v launch="${1:-0}" -v user="$(id -un)" \
        '$2 != me && $2 != launch && $4 !~ /(^| |\/)ps$/ &&
         !($3 == user && $4 ~ /^(helmholtz_|prterun|prted|python3)/) { s += $1 }
         END { printf "%d", s }'
}

# The one-minute load average, 0 where /proc/loadavg is missing.
load() { if [ -r /proc/loadavg ]; then cut -d' ' -f1 /proc/loadavg; else echo 0; fi; }
# Whether the load average is above LOAD_MAX.
loaded() { awk -v l="$(load)" -v m="$LOAD_MAX" 'BEGIN { exit !(l > m) }'; }

# `point <name> <args…>`: one launch of the sweep under the timeout (and the gate).
point() {
    local n=$1
    shift
    local md=$out/sweep/$n.md err=$out/sweep/$n.err
    local command=(${pin[@]+"${pin[@]}"} "$binary" "$@")
    if [ -n "${DRY_RUN:-}" ]; then
        echo "$n: ${command[*]}"
        return 0
    fi
    local attempt=0
    while :; do
        if $gate; then
            while [ "$(others)" -gt "$QUIET" ] || loaded; do sleep 10; done
        fi
        local start=$SECONDS before
        before=$($gate && others || echo -)
        echo "# $(date '+%Y-%m-%d %H:%M:%S') $(hostname) job ${SLURM_JOB_ID:-none} ${command[*]}" > "$err"
        timeout "$TIMEOUT" "${command[@]}" < /dev/null > "$md" 2>> "$err"
        local status=$? after busy=false
        after=$($gate && others || echo -)
        $gate && { [ "$after" -gt "$DURING" ] || loaded; } && busy=true
        [ "$status" = 0 ] || echo "FAILED: exit $status" >> "$err"
        note "sweep/$n: exit $status, $((SECONDS - start)) s, others ${before}% before, ${after}% after, load $(load)"
        if $busy && [ "$attempt" -lt "$RETRIES" ]; then
            attempt=$((attempt + 1))
            note "sweep/$n: contended, repeat $attempt"
            continue
        fi
        return "$status"
    done
}

# The grid (the plan's): "<family> <k̂> <ε> <tag> <degree or -> <ceiling or ->" per line; Batched's points at the
# rule's degree only up to p = 24, its degree sweep at k̂ = 1 and 4 (fit: even p; held out: 5, 9, 13, 17, 21).
grid() {
    local family k e max p
    for family in rcr batched waves diagonal; do
        max=-
        [ "$family" = batched ] && max=24
        for k in 0.5 1 2 4 8 16 32; do
            for e in 1e-3 1e-6 1e-8; do echo "$family $k $e fit - $max"; done
            for e in 1e-4 1e-7; do echo "$family $k $e held - $max"; done
        done
        for k in 0.7 1.4 2.8 5.6 11 22; do
            for e in 1e-3 1e-6 1e-8; do echo "$family $k $e held - $max"; done
        done
    done
    for k in 1 4; do
        for p in $(seq 4 24); do
            case $p in
            5 | 9 | 13 | 17 | 21) echo "batched $k 1e-6 held $p -" ;;
            *) [ $((p % 2)) = 0 ] && echo "batched $k 1e-6 fit $p -" ;;
            esac
        done
    done
}

{
    echo "# $(date '+%Y-%m-%d %H:%M:%S') $(hostname) job ${SLURM_JOB_ID:-none} nodes ${SLURM_JOB_NODELIST:-$(hostname)} stage $stage ${P2P:+p2p $P2P }$binary"
    uname -r
    uptime
} >> "$out/env.txt"

case $stage in
sweep)
    mkdir -p "$out/sweep"
    lines=()
    while IFS= read -r line; do lines+=("$line"); done < <(grid)
    n=${#lines[@]}
    failed=0
    for round in 1 2 3; do
        for ((i = 0; i < n; i++)); do
            j=$i
            [ "$round" = 2 ] && j=$((n - 1 - i))
            read -r family k e tag degree max <<< "${lines[$j]}"
            args=(--family "$family" --k-hat "$k" --eps "$e")
            name=$family-$k-$e
            [ "$max" != - ] && args+=(--max-degree "$max")
            if [ "$degree" != - ]; then
                args+=(--degree "$degree")
                name=$name-p$degree
            fi
            point "$name-$tag-$round" "${args[@]}" || failed=$((failed + 1))
        done
    done
    note "sweep: $n points × 3 rounds, $failed failed"
    ;;
fmm)
    for round in 1 2 3; do
        "$here/ch4-7a-runs.sh" "$out/fmm-$round" smoke "$binary"
    done
    ;;
*)
    echo "ch4-7b1b-runs.sh: unknown stage $stage" >&2
    exit 2
    ;;
esac
