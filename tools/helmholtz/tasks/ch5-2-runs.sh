#!/bin/bash
# tools/helmholtz/tasks/ch5-2-runs.sh: the machine runs of Helmholtz CH5.2, the damping-dependent truncation
# and bound on weakly damped complex k (docs/helmholtz/tasks/CH5.2.md, "Machine runs"), from the
# repository root after
#
#     cargo build --release -p tetraleaf-validate --example helmholtz_boxes
#     tools/helmholtz/tasks/ch5-2-runs.sh <out-dir> <stage…>
#
# On Kathleen <out-dir> lies outside the tree, at the root's runs/ch5-2/<class>
# (/scratch/scratch/ucahtbe/fmm/runs/…): tools/kathleen/sync.sh deletes whatever exists only on
# Kathleen in the tree; on locust likewise outside the synced copy.
#
# Every launch runs `helmholtz_boxes` on one rank with every core, complex charges, gradients, the
# library's defaults (`--m2l defaults`: CH5.1b's complex-k degrees `CH5_1B_COMPLEX`, pruning on, Auto with
# the waves and the diagonal form's time rule, S6's damping factor), D1's six ε, under `--diagonal
# off,default` (the form off, the 1.1 ratio's reference, then the default), the box measure of the
# deepest level against the direct sum (at every point for N ≤ 200,000, else §9.1's samples and two
# targets per box). Weakly damped: η = Im k / Re k ≤ ETA (default 0.1, S6's weak case). P2P names the
# P2P kernel and with it the machine class (`--p2p`; empty: the machine's own); the launch names end
# with CLASS (default: P2P, or `native`). The references are cached per case in <out-dir>/cache
# (`--reference-cache`). Stages:
#   smoke  W1@16 at 100 + 0.3i, 10⁻⁶ (a check of the script)
#   weak   WEAK_TREES (default W1 and W2 at §9.1's N, W1@16 and W2 at 10⁵ points, W3 at 10⁶) at Re kD in
#          WEAK_RE (default 30 100 300 500) × Im kD in WEAK_IM (default 0.1 0.3 1 3 10 30 50) with
#          Im kD ≤ ETA · Re kD, the densities of DENSITIES (default random constant)
#   all    B19's all-target ℓ2: ALL_CASES (default W1 at 300 + {0.3, 3, 30}i and 500 + 10i, W2 at
#          300 + 3i; `<tree>/<re>/<im>` items), the constant density, the reference at every point
#          (`--full-max` FULL_MAX, default 4,000,000), cached apart from `weak`'s
# TIMEOUT per launch (default 3600 s; `all` FULL_TIMEOUT, default 21600 s), ONLY (a regular
# expression on the launch names), DRY_RUN (print the launches only). Each launch writes
# <out-dir>/<name>.md and .err and a line in <out-dir>/runs.log. Nothing here is timed for a decision.
set -u
out=$1
shift
mkdir -p "$out/cache"
out=$(cd "$out" && pwd)
target=${CARGO_TARGET_DIR:-target}/release/examples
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
FULL_TIMEOUT=${FULL_TIMEOUT:-21600}
N=100000
W1N=w1:$N@16
W2N=w2:$N
W3N=w3:1000000
P2P=${P2P:-}
CLASS=${CLASS:-${P2P:-native}}
ETA=${ETA:-0.1}
WEAK_TREES=${WEAK_TREES:-w1 w2 $W1N $W2N $W3N}
WEAK_RE=${WEAK_RE:-30 100 300 500}
WEAK_IM=${WEAK_IM:-0.1 0.3 1 3 10 30 50}
DENSITIES=${DENSITIES:-random constant}
ALL_CASES=${ALL_CASES:-w1/300/0.3 w1/300/3 w1/300/30 w1/500/10 w2/300/3}
FULL_MAX=${FULL_MAX:-4000000}
EPS=${EPS:-1e-3,1e-4,1e-5,1e-6,1e-7,1e-8}
COMMON=(--charges complex --pruning default --m2l defaults --threads "$cores")
if [ -n "$P2P" ]; then
    COMMON+=(--p2p "$P2P")
fi

# `mpi <ranks>`: the launcher of r ranks of cores/r threads each.
mpi() {
    local r=$1
    if [ "$(uname)" = Darwin ]; then
        echo "mpirun --mca btl_tcp_if_include lo0 --mca oob_tcp_if_include lo0 --bind-to none --host localhost:$cores --map-by slot -n $r"
    else
        echo "mpirun --report-bindings --map-by slot:PE=$((cores / r)) --bind-to core -n $r"
    fi
}

# `record <timeout> <name> <command…>`: one launch under the timeout, its output in <name>.md and .err.
record() {
    local limit=$1 n=$2
    shift 2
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
    timeout "$limit" "$@" < /dev/null > "$out/$n.md" 2>> "$out/$n.err"
    local status=$?
    echo "$n: exit $status, $((SECONDS - start)) s, $(date +%T)" | tee -a "$out/runs.log"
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

# `tag <tree>`: a launch name's part for a tree (`w2:100000@16` → `w2-100000-n16`).
tag() {
    echo "$1" | sed -e 's/:/-/' -e 's/@/-n/'
}

# `cache <name>`: the reference cache directory <out-dir>/cache/<name> (one per case and reference
# grid, so that a launch of another case never reads it).
cache() {
    local d="$out/cache/$1"
    mkdir -p "$d"
    echo "--reference-cache $d"
}

# `weak <re> <im>`: whether Im kD ≤ ETA · Re kD.
weak() {
    awk -v re="$1" -v im="$2" -v eta="$ETA" 'BEGIN { exit !(im <= eta * re + 1e-12) }'
}

for stage in "$@"; do
    case $stage in
    smoke)
        # shellcheck disable=SC2046
        record "$TIMEOUT" "smoke-$CLASS" $(mpi 1) "$X" $(tree_args "$W1N") --kd 100 --kim 0.3 \
            --eps 1e-6 --density constant "${COMMON[@]}" --diagonal off,default
        ;;
    weak)
        for t in $WEAK_TREES; do
            for re in $WEAK_RE; do
                for im in $WEAK_IM; do
                    weak "$re" "$im" || continue
                    for d in $DENSITIES; do
                        # shellcheck disable=SC2046
                        record "$TIMEOUT" "weak-$(tag "$t")-$re-$im-$d-$CLASS" $(mpi 1) "$X" \
                            $(tree_args "$t") --kd "$re" --kim "$im" --eps "$EPS" --density "$d" \
                            "${COMMON[@]}" $(cache "$(tag "$t")-$re-$im-$d") --diagonal off,default
                    done
                done
            done
        done
        ;;
    all)
        for c in $ALL_CASES; do
            IFS=/ read -r t re im <<< "$c"
            # shellcheck disable=SC2046
            record "$FULL_TIMEOUT" "all-$(tag "$t")-$re-$im-constant-$CLASS" $(mpi 1) "$X" \
                $(tree_args "$t") --kd "$re" --kim "$im" --eps "$EPS" --density constant \
                "${COMMON[@]}" --full-max "$FULL_MAX" $(cache "$(tag "$t")-$re-$im-constant-full") \
                --diagonal off,default
        done
        ;;
    *)
        echo "ch5-2-runs.sh: unknown stage $stage" >&2
        exit 2
        ;;
    esac
done
