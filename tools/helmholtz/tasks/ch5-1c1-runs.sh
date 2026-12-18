#!/bin/bash
# tools/helmholtz/tasks/ch5-1c1-runs.sh: the machine run of Helmholtz CH5.1c1, the damping factor's fit per
# pair in the input-relative measure (docs/helmholtz/tasks/CH5.1c1.md, "Machine runs"), from the
# repository root after
#
#     cargo build --release -p tetraleaf-validate --example helmholtz_diagonal_pairs
#     tools/helmholtz/tasks/ch5-1c1-runs.sh <out-dir> <stage…>
#
# On Kathleen <out-dir> lies outside the tree, at the root's runs/ch5-1c1 (/scratch/scratch/ucahtbe/
# fmm/runs/…): tools/kathleen/sync.sh deletes whatever exists only on Kathleen in the tree.
#
# Accuracy only, MPI-free, every core a thread (the units in parallel, the largest degree first):
#   smoke  the units of degree ≤ 14 of both sets (a check of the script; seconds)
#   pairs  every unit of both sets (S6's damped units and the FMM's levels on CH5.1a's damped W1
#          grid), both builds and placements: the fit's input
# TIMEOUT per launch (default 21000 s), DRY_RUN (print the launches only). Each launch writes
# <out-dir>/<name>.md and .err and a line in <out-dir>/runs.log. Then
#
#     python3 tools/helmholtz/tasks/ch5-1c1-tables.py check|fit|classes|worst <out-dir>/pairs.md
set -u
out=$1
shift
mkdir -p "$out"
out=$(cd "$out" && pwd)
target=${CARGO_TARGET_DIR:-target}/release/examples
X=$target/helmholtz_diagonal_pairs
if [ "$(uname)" = Darwin ]; then
    cores=$(sysctl -n hw.perflevel0.physicalcpu 2> /dev/null || echo 6)
else
    # GNU nproc honours OMP_NUM_THREADS: count the cores without it.
    cores=$(env -u OMP_NUM_THREADS nproc)
fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 \
    BLIS_NUM_THREADS=1
TIMEOUT=${TIMEOUT:-21000}

# `record <name> <command…>`: one launch under the timeout, its output in <name>.md and .err.
record() {
    local n=$1
    shift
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
    smoke) record smoke "$X" --max-degree 14 --threads "$cores" ;;
    pairs) record pairs "$X" --threads "$cores" ;;
    *)
        echo "unknown stage $stage" >&2
        exit 2
        ;;
    esac
done
