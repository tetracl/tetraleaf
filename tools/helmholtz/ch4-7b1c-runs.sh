#!/bin/bash
# tools/helmholtz/ch4-7b1c-runs.sh: the runs of Helmholtz CH4.7b1c, the time rule's choices scored per level
# (docs/helmholtz/tasks/CH4.7b1c.md, "Machine runs"), from the repository root after
# `cargo build --release -p tetraleaf-validate --example helmholtz_accuracy`:
#
#     tools/helmholtz/ch4-7b1c-runs.sh <out-dir> <stage> <helmholtz_accuracy>
#
# Every launch is `helmholtz_accuracy --settings defaults --levels --evaluations 2` at one rank with every core, one case,
# one setting (CH4.3b2a's four, one per launch):
#   off      `--diagonal off`: the waves where Auto puts them, RCR elsewhere
#   machine  the library's defaults: the time rule at the class's costs
#   form     `--diagonal-costs form`: the form wherever a class passes, else RCR
#   rcr      `--diagonal-costs rcr`: RCR on every level the rule reaches
# three launches per setting, rounds A B C D, D C B A, A B C D, writing <out-dir>/<stage>/<case>-<setting>-<round>.md.
# Stages:
#   cases   W2 at kD = 100, 250, 500 at ε = 10⁻³, 10⁻⁶, 10⁻⁸; W1 at kD = 200, 10⁻⁷ and kD = 500, 10⁻⁸; W3 at N = 10⁶,
#           kD = 200 and 500, 10⁻⁸ (CH4.6a2 §5–§6)
#   smoke   W2 at kD = 30, 10⁻⁶, one round (a check of the script and the tables)
# MACHINE (K or L; from Slurm or /data/ucahtbe), P2P (an extra `--p2p`: avx2 for Kathleen's AVX2 class), TIMEOUT per launch
# (default 3600 s), ONLY (a regular expression on the case names), DRY_RUN, GATE=1 (before each launch, the machine's busy
# cores over 2 s at most BUSY_MAX, default 2). Times are read on
# Kathleen's exclusive nodes and a quiet locust only, never asserted; `tools/helmholtz/ch4-7b1c-tables.py` reads them.
set -u
out=$1
stage=$2
binary=$3
mkdir -p "$out/$stage"
out=$(cd "$out" && pwd)
[ "$(uname)" = Darwin ] && export HWLOC_COMPONENTS=${HWLOC_COMPONENTS--darwin}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 \
    BLIS_NUM_THREADS=1
TIMEOUT=${TIMEOUT:-3600}
QUIET=${QUIET:-50}
LOAD_MAX=${LOAD_MAX:-8}
# With GATE=1 a launch starts when the machine's busy cores over 2 s (/proc/stat, Linux) are at most BUSY_MAX: the load
# average lags this script's own 72-thread launches by minutes, and ps's %CPU is a lifetime average.
BUSY_MAX=${BUSY_MAX:-2}
P2P=${P2P:-}
ONLY=${ONLY:-.}
gate=false
[ "${GATE:-0}" = 1 ] && gate=true
if [ -n "${SLURM_JOB_ID:-}" ]; then
    MACHINE=${MACHINE:-K}
elif [ -d /data/ucahtbe ]; then
    MACHINE=${MACHINE:-L}
else
    MACHINE=${MACHINE:-M}
fi
case $MACHINE in
K) cores=40 ;;
L) cores=72 ;;
*) cores=6 ;;
esac

note() { echo "$*" | tee -a "$out/runs.log"; }

group=$(ps -o pgid= -p $$ | tr -d ' ')
others() {
    ps -A -o %cpu=,pgid=,user=,comm= | awk -v me="$group" -v user="$(id -un)" \
        '$2 != me && $4 !~ /(^| |\/)ps$/ &&
         !($3 == user && $4 ~ /^(helmholtz_|prterun|prted|python3)/) { s += $1 }
         END { printf "%d", s }'
}
load() { if [ -r /proc/loadavg ]; then cut -d' ' -f1 /proc/loadavg; else echo 0; fi; }
loaded() { awk -v l="$(load)" -v m="$LOAD_MAX" 'BEGIN { exit !(l > m) }'; }
# The busy cores over 2 s, 0 where /proc/stat is missing.
busy() {
    [ -r /proc/stat ] || { echo 0; return; }
    local a b
    a=$(awk '/^cpu /{print $2+$3+$4+$7+$8, $5+$6}' /proc/stat)
    sleep 2
    b=$(awk '/^cpu /{print $2+$3+$4+$7+$8, $5+$6}' /proc/stat)
    awk -v a="$a" -v b="$b" -v n="$(nproc)" 'BEGIN { split(a, x); split(b, y); u = y[1] - x[1]; i = y[2] - x[2];
        printf "%.1f", (u + i > 0) ? n * u / (u + i) : 0 }'
}
crowded() { awk -v b="$(busy)" -v m="$BUSY_MAX" 'BEGIN { exit !(b > m) }'; }

# The launcher of one rank of every core (tools/helmholtz/ch4-6a2-runs.sh's).
mpi() {
    if [ "$(uname)" = Darwin ]; then
        echo "mpirun --mca btl_tcp_if_include lo0 --mca oob_tcp_if_include lo0 --bind-to none --host localhost:6 --map-by slot -n 1"
    else
        echo "mpirun --map-by slot:PE=$cores --bind-to core -n 1"
    fi
}

# `launch <name> <workload> <kd> <eps> <setting>`
launch() {
    local n=$1 workload=$2 kd=$3 eps=$4 setting=$5
    local extra=()
    case $setting in
    off) extra=(--diagonal off) ;;
    machine) extra=() ;;
    form) extra=(--diagonal-costs form) ;;
    rcr) extra=(--diagonal-costs rcr) ;;
    esac
    [ -n "$P2P" ] && extra+=(--p2p "$P2P")
    # Word splitting of the launcher is intended.
    # shellcheck disable=SC2046,SC2207
    local command=($(mpi) "$binary" --workload "$workload" --kd "$kd" --eps "$eps" --settings defaults --levels
        --evaluations 2 --threads "$cores" ${extra[@]+"${extra[@]}"})
    local md=$out/$stage/$n.md err=$out/$stage/$n.err
    if [ -n "${DRY_RUN:-}" ]; then
        echo "$n: ${command[*]}"
        return 0
    fi
    if $gate; then
        while crowded; do sleep 10; done
    fi
    local start=$SECONDS
    {
        echo "# $(date '+%Y-%m-%d %H:%M:%S') $(hostname) job ${SLURM_JOB_ID:-none} load $(load) busy cores $($gate && busy || echo -)"
        echo "# ${command[*]}"
    } > "$err"
    timeout "$TIMEOUT" "${command[@]}" < /dev/null > "$md" 2>> "$err"
    local status=$?
    [ "$status" = 0 ] || echo "FAILED: exit $status" >> "$err"
    note "$stage/$n: exit $status, $((SECONDS - start)) s, load $(load), $(date +%T)"
}

case $stage in
cases)
    CASES=("w2 100 1e-3" "w2 100 1e-6" "w2 100 1e-8" "w2 250 1e-3" "w2 250 1e-6" "w2 250 1e-8" "w2 500 1e-3"
        "w2 500 1e-6" "w2 500 1e-8" "w1 200 1e-7" "w1 500 1e-8" "w3:1000000 200 1e-8" "w3:1000000 500 1e-8")
    ROUNDS=("off machine form rcr" "rcr form machine off" "off machine form rcr")
    ;;
smoke)
    CASES=("w2 30 1e-6")
    ROUNDS=("off machine form rcr")
    ;;
*)
    echo "ch4-7b1c-runs.sh: unknown stage $stage" >&2
    exit 2
    ;;
esac

{
    echo "# $(date '+%Y-%m-%d %H:%M:%S') $(hostname) job ${SLURM_JOB_ID:-none} nodes ${SLURM_JOB_NODELIST:-$(hostname)} stage $stage ${P2P:+p2p $P2P }$binary"
    uname -r
    uptime
} >> "$out/env.txt"

for spec in "${CASES[@]}"; do
    read -r workload kd eps <<< "$spec"
    name=${workload%%:*}-$kd-$eps
    [ "$workload" != "${workload%%:*}" ] && name=${workload%%:*}n${workload#*:}-$kd-$eps
    echo "$name" | grep -Eq "$ONLY" || continue
    round=0
    for settings in "${ROUNDS[@]}"; do
        round=$((round + 1))
        for setting in $settings; do
            launch "$name-$setting-$round" "$workload" "$kd" "$eps" "$setting"
        done
    done
done
note "$stage: done"
