#!/bin/bash
# tools/helmholtz/tasks/ch2-3c-runs.sh: the machine runs of Helmholtz CH2.3c, θ_D calibrated and pruning
# by default (docs/helmholtz/tasks/CH2.3c.md, "Machine runs"), from the repository root after
#
#     cargo build --release -p tetraleaf-validate --example helmholtz_accuracy --example helmholtz_boxes
#     tools/helmholtz/tasks/ch2-3c-runs.sh <out-dir> <stage…>
#
# On Kathleen <out-dir> lies outside the tree, at the root's runs/ch2-3c/<stage>
# (/scratch/scratch/ucahtbe/fmm/runs/…): tools/kathleen/sync.sh deletes whatever exists only on
# Kathleen in the tree, outputs of running jobs included.
#
# Every launch runs one rank with every core (1 x 40 on a Kathleen node) unless the stage says
# otherwise, Yukawa as `--kd 0 --kim κ` (D = 1, so κD is κ), real charges, gradients and §9.1's
# samples, under the library's defaults named as CH2.1b named them (`--m2l auto-pw --diagonal auto
# --diagonal-build interpolated`, the V and W/X rules of the cost model; on Yukawa Auto runs
# Rotation). `--pruning` names the pruning of each run (`off`, `default` the library's, or θ_D).
# `tools/helmholtz/tasks/ch2-3c-tables.py` makes the report's tables. Stages:
#   smoke    W3 at 20,000 points, κD = 300, 10⁻⁶, both densities, PRUNINGS (a check of the script)
#   theta    the calibration (accuracy; one launch per workload, κD and density, every ε and θ_D in
#            it): W1's sphere, W3 (W4's cube) and W4's sphere, Plummer sphere and clusters at
#            N = 10⁵, κD = KAPPAS (default 0.01 0.1 1 3 10 30 100 300 1000), ε = EPS (D1's six),
#            DENSITIES (default random constant), PRUNINGS (default off,1e-4,1e-3,1e-2,0.1,1,10)
#   large    the same on W3 at 10⁶ (D12's case) at κD = LARGE_KAPPAS (default 30 100 300 1000)
#   deep     the same on deeper trees, where more levels lie above the leaves: W1 and W3 at 10⁵
#            with 16 points per leaf and W3 at 10⁶ with 32 (`--leaf-size`; leaves on level 5),
#            κD = DEEP_KAPPAS (default 1 3 10 30 100 300 1000)
#   transition  κD between 30 and 100 (TRANSITION_KAPPAS, default 35 40 50 60 70 80), where θ_D = 0.1
#            first prunes a level with V pairs on the deeper trees and κ w_leaf is of order one (the
#            self-review of CH2.3c): TRANSITION_TREES (default W3 at 10⁶ with 32 and 8 points per
#            leaf, W1 and W3 at 10⁵ with 16; `<workload>@<leaf size>`), every ε, DENSITIES,
#            TRANSITION_PRUNINGS (default off,1e-3,1e-2,0.1,1)
#   boxes    the box measure: `helmholtz_boxes --m2l defaults` (one rank, the full reference at
#            10⁵) on W1 and W3 at 10⁵, κD = BOX_KAPPAS (default 30 100 300 1000), every ε,
#            DENSITIES, BOX_PRUNINGS (default off,1e-3,1e-2,0.1,1); one launch per workload, κD,
#            density
#   time     one setting per launch, off and THETA in the order off, on, on, off: W3 and W1 at 10⁶
#            at κD = LARGE_KAPPAS, ε = 10⁻³, 10⁻⁶, 10⁻⁸ (TIME_EPS), two evaluations, `--levels`
#            (the build, the evaluation, the memory, the pruned levels' tables)
#   ranks    the exchanges: W3 at 10⁶ at κD = 100, 300, 1000, 10⁻⁶, 40 ranks x 1 thread, off and
#            THETA, one per launch (the multipoles read from other ranks by level, the zeros on
#            pruned levels); and 4 ranks x 10 threads, both in one launch (checksums against
#            the one-rank launches of `time`, accuracy only)
# THETA is the candidate θ_D (`time`, `ranks`; `default` for the library's once it is set).
# TIMEOUT per launch (default 3600 s), ONLY (a regular expression on the launch names), DRY_RUN
# (print the launches only). Each launch writes <out-dir>/<name>.md and .err and a line in
# <out-dir>/runs.log. Times are read on Kathleen's exclusive nodes only, never asserted; no run
# on the M6 without the user's go-ahead.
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
KAPPAS=${KAPPAS:-0.01 0.1 1 3 10 30 100 300 1000}
LARGE_KAPPAS=${LARGE_KAPPAS:-30 100 300 1000}
DEEP_KAPPAS=${DEEP_KAPPAS:-1 3 10 30 100 300 1000}
BOX_KAPPAS=${BOX_KAPPAS:-30 100 300 1000}
TRANSITION_TREES=${TRANSITION_TREES:-w3:1000000@32 w3:1000000@8 w1:100000@16 w3:100000@16}
TRANSITION_KAPPAS=${TRANSITION_KAPPAS:-35 40 50 60 70 80}
TRANSITION_PRUNINGS=${TRANSITION_PRUNINGS:-off,1e-3,1e-2,0.1,1}
EPS=${EPS:-1e-3,1e-4,1e-5,1e-6,1e-7,1e-8}
TIME_EPS=${TIME_EPS:-1e-3 1e-6 1e-8}
DENSITIES=${DENSITIES:-random constant}
PRUNINGS=${PRUNINGS:-off,1e-4,1e-3,1e-2,0.1,1,10}
BOX_PRUNINGS=${BOX_PRUNINGS:-off,1e-3,1e-2,0.1,1}
COMMON=(--near-v cost --near-wx cost --m2l auto-pw --diagonal auto --diagonal-build interpolated)
N=100000
WORKLOADS="w1:$N w3:$N w4-sphere:$N w4-plummer:$N w4-clusters:$N"

# `mpi <ranks>`: the launcher of r ranks of cores/r threads each.
mpi() {
    local r=$1
    if [ "$(uname)" = Darwin ]; then
        echo "mpirun --mca btl_tcp_if_include lo0 --mca oob_tcp_if_include lo0 --bind-to none --host localhost:$cores --map-by slot -n $r"
    else
        echo "mpirun --report-bindings --map-by slot:PE=$((cores / r)) --bind-to core -n $r"
    fi
}

# `record <name> <command…>`: one launch under the timeout, its output in <name>.md and .err.
record() {
    local n=$1
    shift
    [[ "$n" =~ ${ONLY:-.} ]] || return 0
    if [ -n "${DRY_RUN:-}" ]; then
        echo "$n: $*"
        return 0
    fi
    local start=$SECONDS
    {
        echo "# $(date '+%Y-%m-%d %H:%M:%S') $(hostname) job ${SLURM_JOB_ID:-none}"
        echo "# load: $(uptime)"
        echo "# $*"
    } > "$out/$n.err"
    timeout "$TIMEOUT" "$@" < /dev/null > "$out/$n.md" 2>> "$out/$n.err"
    local status=$?
    echo "$n: exit $status, $((SECONDS - start)) s, $(date +%T)" | tee -a "$out/runs.log"
}

# `yukawa <name> <ranks> <workload> <κ> <arguments…>`: a Yukawa launch of `helmholtz_accuracy` at
# r ranks of cores/r threads.
yukawa() {
    local n=$1 r=$2 w=$3 kappa=$4
    shift 4
    # shellcheck disable=SC2046
    record "$n" $(mpi "$r") "$B" "${COMMON[@]}" --workload "$w" --kd 0 --kim "$kappa" \
        --charges real --threads $((cores / r)) "$@"
}

# `tag <workload>`: a launch name's part for a workload (`w3:100000` → `w3-100000`).
tag() {
    echo "$1" | tr ':' '-'
}

# `need_theta <stage>`: a refusal of a stage that needs THETA without it.
need_theta() {
    if [ -z "${THETA:-}" ] && [ -z "${DRY_RUN:-}" ]; then
        echo "ch2-3c-runs.sh: the stage $1 needs THETA (the candidate θ_D)" >&2
        exit 2
    fi
}

for stage in "$@"; do
    case $stage in
    smoke)
        for d in $DENSITIES; do
            yukawa "smoke-$d" 1 w3:20000 300 --eps 1e-6 --density "$d" --pruning "$PRUNINGS"
        done
        ;;
    theta)
        for d in $DENSITIES; do
            for w in $WORKLOADS; do
                for kappa in $KAPPAS; do
                    yukawa "theta-$(tag "$w")-$kappa-$d" 1 "$w" "$kappa" --eps "$EPS" \
                        --density "$d" --pruning "$PRUNINGS"
                done
            done
        done
        ;;
    large)
        for d in $DENSITIES; do
            for kappa in $LARGE_KAPPAS; do
                yukawa "large-w3-1000000-$kappa-$d" 1 w3:1000000 "$kappa" --eps "$EPS" \
                    --density "$d" --pruning "$PRUNINGS"
            done
        done
        ;;
    deep)
        for d in $DENSITIES; do
            for c in "w1:$N@16" "w3:$N@16" "w3:1000000@32"; do
                w=${c%@*} leaf=${c#*@}
                for kappa in $DEEP_KAPPAS; do
                    yukawa "deep-$(tag "$w")-n$leaf-$kappa-$d" 1 "$w" "$kappa" --eps "$EPS" \
                        --density "$d" --pruning "$PRUNINGS" --leaf-size "$leaf"
                done
            done
        done
        ;;
    transition)
        for d in $DENSITIES; do
            for c in $TRANSITION_TREES; do
                w=${c%@*} leaf=${c#*@}
                for kappa in $TRANSITION_KAPPAS; do
                    yukawa "transition-$(tag "$w")-n$leaf-$kappa-$d" 1 "$w" "$kappa" --eps "$EPS" \
                        --density "$d" --pruning "$TRANSITION_PRUNINGS" --leaf-size "$leaf"
                done
            done
        done
        ;;
    boxes)
        for d in $DENSITIES; do
            for w in "w1:$N" "w3:$N"; do
                for kappa in $BOX_KAPPAS; do
                    # shellcheck disable=SC2046
                    record "boxes-$(tag "$w")-$kappa-$d" $(mpi 1) "$X" --workload "$w" --kd 0 \
                        --kim "$kappa" --eps "$EPS" --density "$d" --charges real \
                        --m2l defaults --pruning "$BOX_PRUNINGS" --threads "$cores"
                done
            done
        done
        ;;
    time)
        need_theta time
        for w in w3:1000000 w1:1000000; do
            for kappa in $LARGE_KAPPAS; do
                for e in $TIME_EPS; do
                    for o in off:a "${THETA:-θ}:a" "${THETA:-θ}:b" off:b; do
                        IFS=: read -r p j <<< "$o"
                        name=$(echo "time-$(tag "$w")-$kappa-$e-$p-$j" | tr -d '.')
                        yukawa "$name" 1 "$w" "$kappa" --eps "$e" --pruning "$p" \
                            --evaluations 2 --levels
                    done
                done
            done
        done
        ;;
    ranks)
        need_theta ranks
        for kappa in 100 300 1000; do
            for p in off "${THETA:-θ}"; do
                name=$(echo "ranks-40-$kappa-$p" | tr -d '.')
                yukawa "$name" "$cores" w3:1000000 "$kappa" --eps 1e-6 --pruning "$p" \
                    --evaluations 2 --levels
            done
            yukawa "ranks-4-$kappa" 4 w3:1000000 "$kappa" --eps 1e-6 \
                --pruning "off,${THETA:-θ}"
        done
        ;;
    *)
        echo "ch2-3c-runs.sh: unknown stage $stage" >&2
        exit 2
        ;;
    esac
done
