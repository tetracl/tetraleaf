#!/bin/bash
# tools/helmholtz/tasks/ch2-1d2-runs.sh: the machine runs of Helmholtz CH2.1d2, Yukawa's exponential M2L
# (docs/helmholtz/tasks/CH2.1d2.md, "Machine runs"), from the repository root after
#
#     cargo build --release -p tetraleaf-validate --example helmholtz_accuracy \
#         --example helmholtz_boxes
#     tools/helmholtz/tasks/ch2-1d2-runs.sh <out-dir> <stage…>
#
# On Kathleen <out-dir> lies outside the tree, at the root's runs/ch2-1d2/<stage>
# (/scratch/scratch/ucahtbe/fmm/runs/…): tools/kathleen/sync.sh deletes whatever exists only on
# Kathleen in the tree, outputs of running jobs included.
#
# Every launch runs one rank with every core (1 x 40 on a Kathleen node), Yukawa as `--kd 0 --kim κ`
# (D = 1, so κD is κ), real charges, gradients, §9.1's samples, the library's degrees and pruning
# (`--pruning default`), the near rules of the cost model, Rotation and PlaneWave in one launch
# (accuracy only: no time is read). `tools/helmholtz/tasks/ch2-1d2-tables.py` makes the report's tables.
# Stages:
#   smoke     W1 at 20,000 points, κD = 30, 10⁻⁶ (a check of the script)
#   accuracy  CH2.1b's 114 cases: W1 at 10⁵ points (`w1:100000`), W3 at 10⁵ and W4's four
#             distributions at 10⁵, at κD = KAPPAS (default 0.01 0.1 1 10 100 1000) and ε = 10⁻³,
#             10⁻⁶, 10⁻⁸ in one launch per (workload, κD); W3 at 10⁶ at 10⁻⁶ (one launch per κD);
#             each `--m2l rotation,planewave` with `--levels` (the levels with waves)
#   worst     the record's worst cases (CH2.3d2): `helmholtz_boxes --m2l defaults,planewave` on
#             WORST_TREES (default W1 at 10⁵ with 16 points per leaf, W2 at n = 10⁵ with the cap at
#             10x and at 100x), κD = WORST_KAPPAS (default 3 30 100 300 1000), the constant density,
#             ε = WORST_EPS (default 1e-6,1e-8): the errors and §9.1's box measure
#   real      (Helmholtz CH2.1d2b) the near-Laplace ratio's trees on the real path: W1 at 10⁵ and
#             W4's clusters at 10⁵, real kD = REAL_KDS (default 0.01 0.1 1), 10⁻⁶, Rotation and
#             PlaneWave
# Helmholtz CH2.1d2b reran `accuracy` and `worst` on its branch, `worst` at D1's six ε
# (WORST_EPS=1e-3,1e-4,1e-5,1e-6,1e-7,1e-8), and `real`.
# TIMEOUT per launch (default 3600 s), ONLY (a regular expression on the launch names), DRY_RUN
# (print the launches only). Each launch writes <out-dir>/<name>.md and .err and a line in
# <out-dir>/runs.log. No run on the M6 without the user's go-ahead.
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
KAPPAS=${KAPPAS:-0.01 0.1 1 10 100 1000}
N=100000
W4S="cube sphere plummer clusters"
WORST_TREES=${WORST_TREES:-w1:$N@16 w2:${N}x10 w2:${N}x100}
WORST_KAPPAS=${WORST_KAPPAS:-3 30 100 300 1000}
WORST_EPS=${WORST_EPS:-1e-6,1e-8}
REAL_KDS=${REAL_KDS:-0.01 0.1 1}
COMMON=(--near-v cost --near-wx cost --pruning default --charges real --threads "$cores")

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

# `yukawa <name> <workload> <κ> <arguments…>`: a Yukawa launch at one rank, every core, Rotation
# and PlaneWave.
yukawa() {
    local n=$1 w=$2 kappa=$3
    shift 3
    # shellcheck disable=SC2046
    record "$n" $(mpi 1) "$B" "${COMMON[@]}" --m2l rotation,planewave --levels \
        --workload "$w" --kd 0 --kim "$kappa" "$@"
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

for stage in "$@"; do
    case $stage in
    smoke)
        yukawa smoke w1:20000 30 --eps 1e-6
        ;;
    accuracy)
        for kappa in $KAPPAS; do
            yukawa "acc-w1-$kappa" "w1:$N" "$kappa" --eps 1e-3,1e-6,1e-8
            yukawa "acc-w3-$kappa" "w3:$N" "$kappa" --eps 1e-3,1e-6,1e-8
            for d in $W4S; do
                yukawa "acc-w4-$d-$kappa" "w4-$d:$N" "$kappa" --eps 1e-3,1e-6,1e-8
            done
        done
        for kappa in $KAPPAS; do
            yukawa "acc-w3large-$kappa" w3:1000000 "$kappa" --eps 1e-6
        done
        ;;
    worst)
        for t in $WORST_TREES; do
            for kappa in $WORST_KAPPAS; do
                # shellcheck disable=SC2046
                record "worst-$(tag "$t")-$kappa" $(mpi 1) "$X" $(tree_args "$t") --kd 0 \
                    --kim "$kappa" --eps "$WORST_EPS" --density constant --charges real \
                    --m2l defaults,planewave --pruning default --threads "$cores"
            done
        done
        ;;
    real)
        for kd in $REAL_KDS; do
            for w in "w1:$N" "w4-clusters:$N"; do
                # shellcheck disable=SC2046
                record "acc-real-$(tag "$w")-$kd" $(mpi 1) "$B" "${COMMON[@]}" \
                    --m2l rotation,planewave --levels --workload "$w" --kd "$kd" --kim 0 \
                    --eps 1e-6
            done
        done
        ;;
    *)
        echo "ch2-1d2-runs.sh: unknown stage $stage" >&2
        exit 2
        ;;
    esac
done
