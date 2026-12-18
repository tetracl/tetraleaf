#!/bin/bash
# tools/helmholtz/tasks/ch2-3d1-runs.sh: the machine runs of Helmholtz CH2.3d1, Yukawa's degrees measured
# and a rule in κ a (docs/helmholtz/tasks/CH2.3d1.md, "Machine runs"), from the repository root
# after
#
#     cargo build --release -p tetraleaf-validate --example helmholtz_calibrate --example helmholtz_accuracy
#     tools/helmholtz/tasks/ch2-3d1-runs.sh <out-dir> <stage…>
#
# On Kathleen <out-dir> lies outside the tree, at the root's runs/ch2-3d1/<stage>
# (/scratch/scratch/ucahtbe/fmm/runs/…): tools/kathleen/sync.sh deletes whatever exists only on
# Kathleen in the tree, outputs of running jobs included.
#
# Every launch runs one rank with every core (1 x 40 on a Kathleen node), Yukawa as `--kd 0 --kim κ`
# (D = 1, so κD is κ), real charges, gradients and §9.1's samples. `tools/helmholtz/tasks/ch2-3d1-tables.py`
# makes the report's tables. Stages:
#   smoke    a level scan of W1 at 20,000 points, κD = 100, 10⁻³ and 10⁻⁶, the constant density
#            (a check of the script)
#   scans    `helmholtz_calibrate --scan levels` on Yukawa (pruning off; every level ≥ 2 scanned
#            from degree 1 with the others at S7's degree at the smallest ε, the plateau's per-pair
#            bound): TREES (default W1's sphere, W3, W4's sphere and clusters at N = 10⁵ with the
#            default leaves, and W1 and W3 at 10⁵ with 16 points per leaf; `<workload>[@<leaf>]`),
#            κD = KAPPAS (default 0.01 1 3 10 30 50 100 300 1000), DENSITIES (default random
#            constant), ε = EPS (D1's six; one scan covers them); one launch per tree, κD, density;
#            SCAN_ARGS adds options to every scan (the 16-point leaves' W3 ran with `--hold
#            0.30,0.25,2.60,1 --hold-eps 1e-10 --min-x 0.25 --first 3`: the held levels at the
#            plateau at 10⁻¹⁰, 36, not S7's 46, which made each W3@16 launch about an hour)
#   verify   `helmholtz_accuracy` under RULES (default `calibrated,ch2-3d1`, one launch each) at the
#            library's defaults (pruning included): CH2.1b's matrix (W1, W3 and W4's sphere, Plummer
#            sphere and clusters at 10⁵, κD = VERIFY_KAPPAS, default 0.01 0.1 1 3 10 30 100 300
#            1000) and the deeper trees of `scans`, both densities, every ε; and W1 at 10⁶, κD = 100
#            (CH2.1c's miss), both densities
# TIMEOUT per launch (default 3600 s), ONLY (a regular expression on the launch names), DRY_RUN
# (print the launches only). Each launch writes <out-dir>/<name>.md and .err and a line in
# <out-dir>/runs.log. Nothing here is timed for a decision.
set -u
out=$1
shift
mkdir -p "$out"
out=$(cd "$out" && pwd)
target=${CARGO_TARGET_DIR:-target}/release/examples
C=$target/helmholtz_calibrate
B=$target/helmholtz_accuracy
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
N=100000
TREES=${TREES:-w1:$N w3:$N w4-sphere:$N w4-clusters:$N w1:$N@16 w3:$N@16}
KAPPAS=${KAPPAS:-0.01 1 3 10 30 50 100 300 1000}
VERIFY_TREES=${VERIFY_TREES:-w1:$N w3:$N w4-sphere:$N w4-plummer:$N w4-clusters:$N w1:$N@16 w3:$N@16}
VERIFY_KAPPAS=${VERIFY_KAPPAS:-0.01 0.1 1 3 10 30 100 300 1000}
DENSITIES=${DENSITIES:-random constant}
EPS=${EPS:-1e-3,1e-4,1e-5,1e-6,1e-7,1e-8}
RULES=${RULES:-calibrated,ch2-3d1}
SCAN_ARGS=${SCAN_ARGS:-}
COMMON=(--near-v cost --near-wx cost --m2l auto-pw --diagonal auto --diagonal-build interpolated)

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

# `tree_args <tree>`: the workload and, if named, the leaf size of `<workload>[@<leaf>]`.
tree_args() {
    local w=${1%@*}
    if [ "$w" = "$1" ]; then
        echo "--workload $w"
    else
        echo "--workload $w --leaf-size ${1#*@}"
    fi
}

# `tag <tree>`: a launch name's part for a tree (`w3:100000@16` → `w3-100000-n16`).
tag() {
    echo "$1" | sed -e 's/:/-/' -e 's/@/-n/'
}

for stage in "$@"; do
    case $stage in
    smoke)
        # shellcheck disable=SC2046
        record smoke $(mpi 1) "$C" --workload w1:20000 --kd 0 --kim 100 --scan levels \
            --density constant --charges real --eps 1e-3,1e-6 --threads "$cores"
        ;;
    scans)
        for d in $DENSITIES; do
            for t in $TREES; do
                for kappa in $KAPPAS; do
                    # shellcheck disable=SC2046
                    # shellcheck disable=SC2086
                    record "scans-$(tag "$t")-$kappa-$d" $(mpi 1) "$C" $(tree_args "$t") --kd 0 \
                        --kim "$kappa" --scan levels --density "$d" --charges real --eps "$EPS" \
                        $SCAN_ARGS --threads "$cores"
                done
            done
        done
        ;;
    verify)
        for d in $DENSITIES; do
            for t in $VERIFY_TREES "w1:1000000"; do
                kappas=$VERIFY_KAPPAS
                [ "$t" = w1:1000000 ] && kappas=100
                for kappa in $kappas; do
                    for r in ${RULES//,/ }; do
                        # shellcheck disable=SC2046
                        record "verify-$(tag "$t")-$kappa-$d-$r" $(mpi 1) "$B" "${COMMON[@]}" \
                            $(tree_args "$t") --kd 0 --kim "$kappa" --charges real --eps "$EPS" \
                            --density "$d" --pruning default --rule "$r" --threads "$cores"
                    done
                done
            done
        done
        ;;
    *)
        echo "ch2-3d1-runs.sh: unknown stage $stage" >&2
        exit 2
        ;;
    esac
done
