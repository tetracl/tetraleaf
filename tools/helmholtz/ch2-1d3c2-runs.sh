#!/bin/bash
# tools/helmholtz/ch2-1d3c2-runs.sh: the machine runs of Helmholtz CH2.1d3c2, the V rule on Yukawa priced
# by the M2L the operator runs (docs/helmholtz/tasks/CH2.1d3c2.md, "Machine runs"), from the repository
# root after
#
#     cargo build --release -p tetraleaf-validate --example helmholtz_accuracy --example helmholtz_boxes
#     tools/helmholtz/ch2-1d3c2-runs.sh <out-dir> <stage…>
#
# On Kathleen <out-dir> lies outside the tree, at the root's runs/ch2-1d3c2/<stage>
# (/scratch/scratch/ucahtbe/fmm/runs/…): tools/kathleen/sync.sh deletes whatever exists only on Kathleen
# in the tree. On locust likewise outside the synced tree.
#
# Every FMM launch runs one rank, Yukawa as `--kd 0 --kim κ` (D = 1, so κD is κ), real charges,
# gradients, §9.1's samples, the library's degrees and pruning (`--pruning default`); every time a
# decision reads comes from a launch of one setting (Kathleen runs a setting 1.09–1.20× slower the second
# time in a launch: CH4.3b2c §6), in the order A B B A over the settings (`-a` forward, `-b` reversed).
# The settings of `time` and the sweeps, each with the near rules of the cost model:
#   before     `--m2l auto-pw --yukawa-v before`: the library's default (CH2.1d3c1's)
#   chosen     `--m2l auto-pw --yukawa-v chosen`: this task's
#   auto       `--m2l auto`: Auto without waves (CH2.1d3a's rule), the V rule the library's
#   planewave  `--m2l planewave`: the waves on every level of PlaneWave's rule
#   pwmain     `planewave` by MAIN's binary (MAIN: a build of `main`'s tree, its
#              target/release/examples/helmholtz_accuracy), for `raised`
# `tools/helmholtz/ch2-1d3c2-tables.py` makes the report's tables. Stages:
#   accuracy  CH2.1b's 114 cases under `auto-pw` with the near rules off and on (`--near-v off,cost
#             --near-wx off,cost --yukawa-v before,chosen`; errors only, one launch per (workload, κD)
#             with ε = 10⁻³, 10⁻⁶, 10⁻⁸; W3 at 10⁶ at 10⁻⁶ one launch per κD), `--levels`
#   fixed     the same 114 under named `rotation` and `planewave`, the near rules off and on: the near
#             rules' bound at a fixed M2L per level
#   time      the 114 cases, `before` against `chosen`, one setting and ε per launch, A B B A,
#             `--levels --evaluations 2`
#   sweep     SWEEP_TREES (default W1, W3 and W4's cube and clusters at 10⁵) at κD = SWEEP_KAPPAS
#             (default 1 3 10 30 100 300) and ε = SWEEP_EPS (default 1e-3 1e-6 1e-8) under SWEEP_SETTINGS
#             (default `chosen before auto planewave`), one setting per launch, A B B A, the P2P kernel
#             (and Batched's column kernel) P2P (default auto)
#   sweep-large  LARGE_TREES (default the same at 10⁶) at κD = LARGE_KAPPAS (default 1 10 100) and
#             ε = LARGE_EPS (default 1e-3 1e-6 1e-8) under LARGE_SETTINGS (default `chosen before`)
#   raised    SWEEP_TREES at κD = SWEEP_KAPPAS and ε = RAISED_EPS (default 1e-7 1e-8: Yukawa's raised
#             levels) under `planewave` and `pwmain`, A B B A: named PlaneWave's V rule priced per box
#             by Yukawa's own model (this branch) against the complex path's (`main`)
#   worst     `helmholtz_boxes --m2l defaults --yukawa-v chosen` on WORST_TREES (default W1 at 10⁵ with
#             16 points per leaf, W2 at n = 10⁵ with the cap at 10× and 100×), κD = WORST_KAPPAS (default
#             3 30 100 300 1000), the constant density, ε = WORST_EPS (default D1's six): errors and the
#             box measure
# THREADS (default every core), TIMEOUT per launch (default 3600 s), ONLY (a regular expression on the
# launch names), DRY_RUN (print the launches only), GATE=1 (wait for a quiet machine before each launch
# and repeat a contended one, as CH4.0's gate; QUIET, DURING and RETRIES in % of a core, default 150,
# 200, 2). Each launch writes <out-dir>/<name>.md and .err and a line in <out-dir>/runs.log. No run on
# the M6 without the user's go-ahead.
set -u
out=$1
shift
mkdir -p "$out"
out=$(cd "$out" && pwd)
target=${CARGO_TARGET_DIR:-target}/release/examples
B=$target/helmholtz_accuracy
X=$target/helmholtz_boxes
if [ "$(uname)" = Darwin ]; then
    export HWLOC_COMPONENTS=${HWLOC_COMPONENTS--darwin}
    cores=$(sysctl -n hw.perflevel0.physicalcpu 2> /dev/null || echo 6)
else
    # GNU nproc honours OMP_NUM_THREADS: count the cores without it.
    cores=$(env -u OMP_NUM_THREADS nproc)
fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 \
    BLIS_NUM_THREADS=1
TIMEOUT=${TIMEOUT:-3600}
THREADS=${THREADS:-$cores}
P2P=${P2P:-auto}
N=100000
W4S="cube sphere plummer clusters"
TREES="w1:$N w3:$N $(for d in $W4S; do echo "w4-$d:$N"; done)"
KAPPAS=${KAPPAS:-0.01 0.1 1 10 100 1000}
SWEEP_TREES=${SWEEP_TREES:-w1:$N w3:$N w4-cube:$N w4-clusters:$N}
SWEEP_KAPPAS=${SWEEP_KAPPAS:-1 3 10 30 100 300}
SWEEP_EPS=${SWEEP_EPS:-1e-3 1e-6 1e-8}
SWEEP_SETTINGS=${SWEEP_SETTINGS:-chosen before auto planewave}
LARGE_TREES=${LARGE_TREES:-w1:1000000 w3:1000000 w4-cube:1000000 w4-clusters:1000000}
LARGE_KAPPAS=${LARGE_KAPPAS:-1 10 100}
LARGE_EPS=${LARGE_EPS:-1e-3 1e-6 1e-8}
LARGE_SETTINGS=${LARGE_SETTINGS:-chosen before}
RAISED_EPS=${RAISED_EPS:-1e-7 1e-8}
MAIN=${MAIN:-}
WORST_TREES=${WORST_TREES:-w1:$N@16 w2:${N}x10 w2:${N}x100}
WORST_KAPPAS=${WORST_KAPPAS:-3 30 100 300 1000}
WORST_EPS=${WORST_EPS:-1e-3,1e-4,1e-5,1e-6,1e-7,1e-8}
COMMON=(--pruning default --charges real --kd 0)
QUIET=${QUIET:-150}
DURING=${DURING:-200}
RETRIES=${RETRIES:-2}
gate=false
[ "${GATE:-0}" = 1 ] && gate=true

# `mpi <ranks>`: the launcher of r ranks of cores/r threads each.
mpi() {
    local r=$1
    if [ "$(uname)" = Darwin ]; then
        echo "mpirun --mca btl_tcp_if_include lo0 --mca oob_tcp_if_include lo0 --bind-to none --host localhost:$cores --map-by slot -n $r"
    else
        echo "mpirun --report-bindings --map-by slot:PE=$((cores / r)) --bind-to core -n $r"
    fi
}

# The CPU percentage of every process but ps itself outside this script's process group and the
# launch's (`others <pid>`), and but this user's FMM examples and Open MPI 5's launcher daemons: under
# Open MPI 5 `prterun` starts the ranks outside the launch's process group, so the launch counted as
# contention (locust, CH2.1d3c2's first round). It hides this user's other FMM runs too, and on macOS,
# where `comm` is the executable's path, it matches nothing: a gated run on the M6 under Open MPI 5
# counts its own ranks.
group=$(ps -o pgid= -p $$ | tr -d ' ')
others() {
    ps -A -o %cpu=,pgid=,user=,comm= | awk -v me="$group" -v launch="${1:-0}" -v user="$(id -un)" \
        '$2 != me && $2 != launch && $4 !~ /(^| |\/)ps$/ &&
         !($3 == user && $4 ~ /^(helmholtz_|prterun|prted)/) { s += $1 } END { printf "%d", s }'
}

# `record <name> <command…>`: one launch under the timeout (and the gate), its output in <name>.md
# and .err.
record() {
    local n=$1
    shift
    [[ "$n" =~ ${ONLY:-.} ]] || return 0
    if [ -n "${DRY_RUN:-}" ]; then
        echo "$n: $*"
        return 0
    fi
    local attempt=0
    while :; do
        if $gate; then
            while [ "$(others)" -gt "$QUIET" ]; do sleep 10; done
        fi
        local start=$SECONDS before
        before=$($gate && others || echo -)
        {
            echo "# $(date '+%Y-%m-%d %H:%M:%S') $(hostname) job ${SLURM_JOB_ID:-none}"
            echo "# load: $(uptime)"
            echo "# $*"
        } > "$out/$n.err"
        timeout "$TIMEOUT" "$@" < /dev/null > "$out/$n.md" 2>> "$out/$n.err" &
        local pid=$! peak=0
        if $gate; then
            while kill -0 "$pid" 2> /dev/null; do
                sleep 5
                local now
                now=$(others "$pid")
                [ "$now" -gt "$peak" ] && peak=$now
            done
        fi
        wait "$pid"
        local status=$?
        echo "$n: exit $status, $((SECONDS - start)) s, others ${before}% before, ${peak}% peak" \
            "during, $(date +%T)" | tee -a "$out/runs.log"
        if $gate && [ "$peak" -gt "$DURING" ] && [ "$attempt" -lt "$RETRIES" ]; then
            attempt=$((attempt + 1))
            echo "$n: contended, repeat $attempt" | tee -a "$out/runs.log"
            continue
        fi
        return
    done
}

# `tree_args <tree>`: the workload and, if named, the leaf size of `<workload>[@<leaf>]`.
tree_args() {
    local w=${1%@*}
    if [ "$w" = "$1" ]; then
        echo "--workload $w"
    else
        echo "--workload $w --leaf-size ${1#*@}"
    fi
}

# `tag <tree>`: a launch name's part for a tree (`w2:100000x100@16` → `w2-100000x100-n16`).
tag() {
    echo "$1" | sed -e 's/:/-/' -e 's/@/-n/'
}

# `reversed <words…>`: the words in reverse order.
reversed() {
    local r=""
    for w in "$@"; do r="$w $r"; done
    echo "$r"
}

# `setting_args <setting>`: the M2L, the near rules and the V rule's price of a setting (the header).
setting_args() {
    local near="--near-v cost --near-wx cost"
    case $1 in
    before) echo "--m2l auto-pw $near --yukawa-v before" ;;
    chosen) echo "--m2l auto-pw $near --yukawa-v chosen" ;;
    auto) echo "--m2l auto $near" ;;
    planewave | pwmain) echo "--m2l planewave $near" ;;
    *)
        echo "ch2-1d3c2-runs.sh: unknown setting $1" >&2
        exit 2
        ;;
    esac
}

# `per_setting <prefix> <trees> <kappas> <eps> <settings>`: one launch per (tree, κ, ε, setting), the
# settings forward (`-a`) then reversed (`-b`) per case.
per_setting() {
    local prefix=$1 trees=$2 kappas=$3 eps=$4 settings=$5
    local backward
    # shellcheck disable=SC2086
    backward=$(reversed $settings)
    for t in $trees; do
        for kappa in $kappas; do
            for e in $eps; do
                for o in a b; do
                    local list=$settings
                    [ "$o" = b ] && list=$backward
                    for s in $list; do
                        local bin=$B
                        [ "$s" = pwmain ] && bin=$MAIN/target/release/examples/helmholtz_accuracy
                        # shellcheck disable=SC2046
                        record "$prefix-$(tag "$t")-$kappa-$e-$s-$o" $(mpi 1) "$bin" "${COMMON[@]}" \
                            $(tree_args "$t") --kim "$kappa" --eps "$e" $(setting_args "$s") \
                            --p2p "$P2P" --levels --evaluations 2 --threads "$THREADS"
                    done
                done
            done
        done
    done
}

# `errors <prefix> <arguments…>`: the 114 cases' errors under the arguments (the M2L, and under Auto
# `--yukawa-v`) with the near rules off and on.
errors() {
    local prefix=$1
    shift
    for kappa in $KAPPAS; do
        for w in $TREES; do
            # shellcheck disable=SC2046
            record "$prefix-$(tag "$w")-$kappa" $(mpi 1) "$B" "${COMMON[@]}" --workload "$w" \
                --kim "$kappa" --eps 1e-3,1e-6,1e-8 "$@" --near-v off,cost --near-wx off,cost \
                --levels --threads "$THREADS"
        done
    done
    for kappa in $KAPPAS; do
        # shellcheck disable=SC2046
        record "$prefix-w3-1000000-$kappa" $(mpi 1) "$B" "${COMMON[@]}" --workload w3:1000000 \
            --kim "$kappa" --eps 1e-6 "$@" --near-v off,cost --near-wx off,cost \
            --levels --threads "$THREADS"
    done
}

for stage in "$@"; do
    case $stage in
    accuracy)
        errors acc --m2l auto-pw --yukawa-v before,chosen
        ;;
    fixed)
        errors fixed --m2l rotation,planewave
        ;;
    time)
        per_setting "time-$P2P" "$TREES" "$KAPPAS" "1e-3 1e-6 1e-8" "chosen before"
        per_setting "time-$P2P" w3:1000000 "$KAPPAS" 1e-6 "chosen before"
        ;;
    sweep)
        per_setting "sweep-$P2P" "$SWEEP_TREES" "$SWEEP_KAPPAS" "$SWEEP_EPS" "$SWEEP_SETTINGS"
        ;;
    raised)
        [ -x "$MAIN/target/release/examples/helmholtz_accuracy" ] || {
            echo "ch2-1d3c2-runs.sh: raised needs MAIN, a release build of main's tree" >&2
            exit 2
        }
        per_setting "raised-$P2P" "$SWEEP_TREES" "$SWEEP_KAPPAS" "$RAISED_EPS" "planewave pwmain"
        ;;
    sweep-large)
        per_setting "large-$P2P" "$LARGE_TREES" "$LARGE_KAPPAS" "$LARGE_EPS" "$LARGE_SETTINGS"
        ;;
    worst)
        for t in $WORST_TREES; do
            for kappa in $WORST_KAPPAS; do
                # shellcheck disable=SC2046
                record "worst-$(tag "$t")-$kappa" $(mpi 1) "$X" $(tree_args "$t") --kd 0 \
                    --kim "$kappa" --eps "$WORST_EPS" --density constant --charges real \
                    --m2l defaults --yukawa-v chosen --pruning default --threads "$THREADS"
            done
        done
        ;;
    *)
        echo "ch2-1d3c2-runs.sh: unknown stage $stage" >&2
        exit 2
        ;;
    esac
done
