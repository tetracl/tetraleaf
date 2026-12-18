#!/bin/bash
# tools/helmholtz/tasks/ch2-1d3a-runs.sh: the machine runs of Helmholtz CH2.1d3a, Auto's M2L rule on Yukawa
# (docs/helmholtz/tasks/CH2.1d3a.md, "Machine runs"), from the repository root after
#
#     cargo build --release -p tetraleaf-validate --example helmholtz_m2l \
#         --example helmholtz_accuracy --example helmholtz_boxes
#     tools/helmholtz/tasks/ch2-1d3a-runs.sh <out-dir> <stage…>
#
# On Kathleen <out-dir> lies outside the tree, at the root's runs/ch2-1d3a/<stage>
# (/scratch/scratch/ucahtbe/fmm/runs/…): tools/kathleen/sync.sh deletes whatever exists only on
# Kathleen in the tree, outputs of running jobs included. On locust likewise outside the synced tree.
#
# Every FMM launch runs one rank, Yukawa as `--kd 0 --kim κ` (D = 1, so κD is κ), real charges,
# gradients, §9.1's samples, the library's degrees and pruning (`--pruning default`) and the near rules
# of the cost model; every time a decision reads comes from a launch of one setting (Kathleen runs a
# setting 1.09–1.20× slower the second time in a launch: CH4.3b2c §6), in the order A B B A over the
# settings (`-a` forward, `-b` reversed). `tools/helmholtz/tasks/ch2-1d3a-tables.py` makes the report's
# tables. Stages:
#   pairs     `helmholtz_m2l --k 0+1` (Yukawa, k̂ = i on level 2) at degrees PS and COLUMNS columns per
#             offset, ascending then descending, for each ISA of PAIR_ISAS (default the machine's:
#             `avx512 avx2` on x86 with AVX-512, else `neon`); one thread
#   levels    LEVEL_TREES (default W1, W3 and W4's cube and clusters at 10⁵) at κD = LEVEL_KAPPAS
#             (default 1 10 100) and ε = LEVEL_EPS (default 1e-3 1e-6 1e-8), each M2L of METHODS
#             (default rotation batched-fused classes planewave) in a launch of its own, `--levels
#             --evaluations 2`, one rank × THREADS (default every core), the P2P kernel (and Batched's
#             column kernel) P2P (default auto)
#   pairs-high  `pairs` at the degrees PS_HIGH (default 22,24,26,28: the Yukawa term's degrees reach
#             15–32), `--max-mb 4096`
#   levels-large  `levels` on LARGE_TREES (default W1, W3 and W4's cube and clusters at 10⁶: the 10⁵
#             trees evaluate in 0.1–0.4 s at 1 × 40, their levels in ms)
#   levels1   the same at one thread on LEVEL1_TREES (default W1 and the cube) at κD = LEVEL1_KAPPAS
#             (default 1 10) and ε = LEVEL1_EPS (default 1e-6); the margins' run at 10⁻³ (p = 7–10):
#             LEVEL1_TREES="w1:100000 w4-cube:100000 w4-clusters:100000" LEVEL1_KAPPAS="1 10 100"
#             LEVEL1_EPS=1e-3
#   sweep     (after the rule) the levels' cases (TREES, default LEVEL_TREES) under SWEEP_METHODS
#             (default `auto`, the rule, and `sweep`, Auto at every crossover that chooses
#             differently), one setting per launch
#   accuracy  CH2.1b's 114 cases under `--m2l rotation,auto` (errors only: one launch per (workload, κD)
#             with ε = 10⁻³, 10⁻⁶, 10⁻⁸; W3 at 10⁶ at 10⁻⁶ one launch per κD), `--levels`
#   time      the 114 cases' evaluation and build under `auto` and `rotation`, one setting and ε per
#             launch, A B B A, `--evaluations 2`
#   worst     `helmholtz_boxes --m2l defaults` on WORST_TREES (default W1 at 10⁵ with 16 points per
#             leaf, W2 at n = 10⁵ with the cap at 10× and 100×), κD = WORST_KAPPAS (default 3 30 100
#             300 1000), the constant density, ε = WORST_EPS (default D1's six): errors and the box
#             measure under the defaults (Auto)
# TIMEOUT per launch (default 3600 s), ONLY (a regular expression on the launch names), DRY_RUN (print
# the launches only), GATE=1 (wait for a quiet machine before each launch and repeat a contended one,
# as CH4.0's gate; QUIET, DURING and RETRIES in % of a core, default 150, 200, 2). Each launch writes
# <out-dir>/<name>.md and .err and a line in <out-dir>/runs.log. No run on the M6 without the user's
# go-ahead.
set -u
out=$1
shift
mkdir -p "$out"
out=$(cd "$out" && pwd)
target=${CARGO_TARGET_DIR:-target}/release/examples
B=$target/helmholtz_accuracy
X=$target/helmholtz_boxes
M=$target/helmholtz_m2l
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
if grep -q avx512f /proc/cpuinfo 2> /dev/null; then
    PAIR_ISAS=${PAIR_ISAS:-avx512 avx2}
else
    PAIR_ISAS=${PAIR_ISAS:-neon}
fi
PS=${PS:-3,4,5,6,7,8,9,10,11,12,13,14,15,16,18,20}
PS_HIGH=${PS_HIGH:-22,24,26,28}
COLUMNS=${COLUMNS:-1 2 4 8 16 32 64}
N=100000
LEVEL_TREES=${LEVEL_TREES:-w1:$N w3:$N w4-cube:$N w4-clusters:$N}
LEVEL_KAPPAS=${LEVEL_KAPPAS:-1 10 100}
LEVEL_EPS=${LEVEL_EPS:-1e-3 1e-6 1e-8}
LEVEL1_TREES=${LEVEL1_TREES:-w1:$N w4-cube:$N}
LEVEL1_KAPPAS=${LEVEL1_KAPPAS:-1 10}
LEVEL1_EPS=${LEVEL1_EPS:-1e-6}
LARGE_TREES=${LARGE_TREES:-w1:1000000 w3:1000000 w4-cube:1000000 w4-clusters:1000000}
METHODS=${METHODS:-rotation batched-fused classes planewave}
SWEEP_METHODS=${SWEEP_METHODS:-auto sweep}
TREES=${TREES:-$LEVEL_TREES}
KAPPAS=${KAPPAS:-0.01 0.1 1 10 100 1000}
W4S="cube sphere plummer clusters"
WORST_TREES=${WORST_TREES:-w1:$N@16 w2:${N}x10 w2:${N}x100}
WORST_KAPPAS=${WORST_KAPPAS:-3 30 100 300 1000}
WORST_EPS=${WORST_EPS:-1e-3,1e-4,1e-5,1e-6,1e-7,1e-8}
COMMON=(--near-v cost --near-wx cost --pruning default --charges real --kd 0)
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
# launch's (`others <pid>`).
group=$(ps -o pgid= -p $$ | tr -d ' ')
others() {
    ps -A -o %cpu=,pgid=,comm= | awk -v me="$group" -v launch="${1:-0}" \
        '$2 != me && $2 != launch && $3 !~ /(^| |\/)ps$/ { s += $1 } END { printf "%d", s }'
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

# `per_setting <prefix> <threads> <trees> <kappas> <eps> <methods>`: one launch per (tree, κ, ε,
# method), the methods forward (`-a`) then reversed (`-b`) per case.
per_setting() {
    local prefix=$1 threads=$2 trees=$3 kappas=$4 eps=$5 methods=$6
    local backward
    # shellcheck disable=SC2086
    backward=$(reversed $methods)
    for t in $trees; do
        for kappa in $kappas; do
            for e in $eps; do
                for o in a b; do
                    local list=$methods
                    [ "$o" = b ] && list=$backward
                    for m in $list; do
                        # shellcheck disable=SC2046
                        record "$prefix-$(tag "$t")-$kappa-$e-$m-$o" $(mpi 1) "$B" "${COMMON[@]}" \
                            $(tree_args "$t") --kim "$kappa" --eps "$e" --m2l "$m" --p2p "$P2P" \
                            --levels --evaluations 2 --threads "$threads"
                    done
                done
            done
        done
    done
}

for stage in "$@"; do
    case $stage in
    pairs)
        descending=$(echo "$COLUMNS" | tr ' ' '\n' | sort -rn | tr '\n' ' ')
        for isa in $PAIR_ISAS; do
            for c in $COLUMNS; do
                record "pairs-$isa-c$c-a" "$M" --ps "$PS" --k 0+1 --columns "$c" --isa "$isa"
            done
            for c in $descending; do
                record "pairs-$isa-c$c-b" "$M" --ps "$PS" --k 0+1 --columns "$c" --isa "$isa"
            done
        done
        ;;
    pairs-high)
        descending=$(echo "$COLUMNS" | tr ' ' '\n' | sort -rn | tr '\n' ' ')
        for isa in $PAIR_ISAS; do
            for c in $COLUMNS; do
                record "pairs-$isa-c$c-a" "$M" --ps "$PS_HIGH" --k 0+1 --columns "$c" --isa "$isa" \
                    --max-mb 4096
            done
            for c in $descending; do
                record "pairs-$isa-c$c-b" "$M" --ps "$PS_HIGH" --k 0+1 --columns "$c" --isa "$isa" \
                    --max-mb 4096
            done
        done
        ;;
    levels)
        per_setting "levels-$P2P" "$THREADS" "$LEVEL_TREES" "$LEVEL_KAPPAS" "$LEVEL_EPS" "$METHODS"
        ;;
    levels-large)
        per_setting "levels-$P2P" "$THREADS" "$LARGE_TREES" "$LEVEL_KAPPAS" "$LEVEL_EPS" "$METHODS"
        ;;
    levels1)
        per_setting "levels1-$P2P" 1 "$LEVEL1_TREES" "$LEVEL1_KAPPAS" "$LEVEL1_EPS" "$METHODS"
        ;;
    sweep)
        per_setting "sweep-$P2P" "$THREADS" "$TREES" "$LEVEL_KAPPAS" "$LEVEL_EPS" "$SWEEP_METHODS"
        ;;
    accuracy)
        for kappa in $KAPPAS; do
            for w in "w1:$N" "w3:$N" $(for d in $W4S; do echo "w4-$d:$N"; done); do
                # shellcheck disable=SC2046
                record "acc-$(tag "$w")-$kappa" $(mpi 1) "$B" "${COMMON[@]}" --workload "$w" \
                    --kim "$kappa" --eps 1e-3,1e-6,1e-8 --m2l rotation,auto --levels \
                    --threads "$THREADS"
            done
        done
        for kappa in $KAPPAS; do
            # shellcheck disable=SC2046
            record "acc-w3-1000000-$kappa" $(mpi 1) "$B" "${COMMON[@]}" --workload w3:1000000 \
                --kim "$kappa" --eps 1e-6 --m2l rotation,auto --levels --threads "$THREADS"
        done
        ;;
    time)
        trees="w1:$N w3:$N $(for d in $W4S; do echo "w4-$d:$N"; done)"
        per_setting "time-$P2P" "$THREADS" "$trees" "$KAPPAS" "1e-3 1e-6 1e-8" "auto rotation"
        per_setting "time-$P2P" "$THREADS" w3:1000000 "$KAPPAS" 1e-6 "auto rotation"
        ;;
    worst)
        for t in $WORST_TREES; do
            for kappa in $WORST_KAPPAS; do
                # shellcheck disable=SC2046
                record "worst-$(tag "$t")-$kappa" $(mpi 1) "$X" $(tree_args "$t") --kd 0 \
                    --kim "$kappa" --eps "$WORST_EPS" --density constant --charges real \
                    --m2l defaults --pruning default --threads "$THREADS"
            done
        done
        ;;
    *)
        echo "ch2-1d3a-runs.sh: unknown stage $stage" >&2
        exit 2
        ;;
    esac
done
