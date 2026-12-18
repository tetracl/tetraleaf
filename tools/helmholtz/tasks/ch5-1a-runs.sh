#!/bin/bash
# tools/helmholtz/tasks/ch5-1a-runs.sh: the machine runs of Helmholtz CH5.1a, complex k's pruning and the
# regimes over a grid of (Re kD, Im kD) (docs/helmholtz/tasks/CH5.1a.md, "Machine runs"), from the
# repository root after
#
#     cargo build --release -p tetraleaf-validate --example helmholtz_boxes
#     tools/helmholtz/tasks/ch5-1a-runs.sh <out-dir> <stage…>
#
# On Kathleen <out-dir> lies outside the tree, at the root's runs/ch5-1a/<class>
# (/scratch/scratch/ucahtbe/fmm/runs/…): tools/kathleen/sync.sh deletes whatever exists only on
# Kathleen in the tree; on locust likewise outside the synced copy.
#
# Accuracy only: every launch runs `helmholtz_boxes` on one rank with every core, complex charges,
# gradients, under the library's defaults (`--m2l defaults`), D1's six ε, each ε first with the
# library's pruning (θ_D = 0.01) and then with pruning off (`--pruning default,off`), the box measure
# of the deepest level against the direct sum (at every point for N ≤ 200,000, else §9.1's samples and
# two targets per box). P2P names the P2P kernel and with it the machine class (`--p2p`; empty: the
# machine's own); the launch names end with CLASS (default: P2P, or `native`). Stages:
#   smoke  W1 at Re kD = 30, Im kD = 100, 10⁻⁶, the random charges (a check of the script)
#   grid   W1 (§9.1's N from Re kD) at Re kD in GRID_RE (default 10 30 100 300 500) × Im kD in GRID_IM
#          (default 1 10 30 100 300), the densities of DENSITIES (default random constant), one launch
#          per case
#   w2     W2 (the cap at 10×, N from Re kD) with the constant density at Re kD = W2_RE (default
#          100) and Im kD in W2_IM (default 10 30 60 100 300)
# TIMEOUT per launch (default 3600 s), ONLY (a regular expression on the launch names), DRY_RUN
# (print the launches only). Each launch writes <out-dir>/<name>.md and .err and a line in
# <out-dir>/runs.log. Nothing here is timed for a decision.
set -u
out=$1
shift
mkdir -p "$out"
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
P2P=${P2P:-}
CLASS=${CLASS:-${P2P:-native}}
GRID_RE=${GRID_RE:-10 30 100 300 500}
GRID_IM=${GRID_IM:-1 10 30 100 300}
DENSITIES=${DENSITIES:-random constant}
W2_RE=${W2_RE:-100}
W2_IM=${W2_IM:-10 30 60 100 300}
EPS=${EPS:-1e-3,1e-4,1e-5,1e-6,1e-7,1e-8}
COMMON=(--charges complex --m2l defaults --pruning default,off --threads "$cores")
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

for stage in "$@"; do
    case $stage in
    smoke)
        # shellcheck disable=SC2046
        record "smoke-$CLASS" $(mpi 1) "$X" --workload w1 --kd 30 --kim 100 --eps 1e-6 \
            --density random "${COMMON[@]}"
        ;;
    grid)
        for re in $GRID_RE; do
            for im in $GRID_IM; do
                for d in $DENSITIES; do
                    # shellcheck disable=SC2046
                    record "grid-w1-$re-$im-$d-$CLASS" $(mpi 1) "$X" --workload w1 --kd "$re" \
                        --kim "$im" --eps "$EPS" --density "$d" "${COMMON[@]}"
                done
            done
        done
        ;;
    w2)
        for im in $W2_IM; do
            # shellcheck disable=SC2046
            record "w2-$W2_RE-$im-constant-$CLASS" $(mpi 1) "$X" --workload w2 --kd "$W2_RE" \
                --kim "$im" --eps "$EPS" --density constant "${COMMON[@]}"
        done
        ;;
    *)
        echo "unknown stage $stage" >&2
        exit 2
        ;;
    esac
done
