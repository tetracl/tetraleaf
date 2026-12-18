#!/bin/bash
# tools/helmholtz/tasks/ch2-3d2-runs.sh: the machine runs of Helmholtz CH2.3d2, Yukawa's degrees on the
# worst cases and the default (docs/helmholtz/tasks/CH2.3d2.md, "Machine runs"), from the
# repository root after
#
#     cargo build --release -p tetraleaf-validate --example helmholtz_calibrate \
#         --example helmholtz_accuracy --example helmholtz_boxes
#     tools/helmholtz/tasks/ch2-3d2-runs.sh <out-dir> <stage…>
#
# On Kathleen <out-dir> lies outside the tree, at the root's runs/ch2-3d2/<stage>
# (/scratch/scratch/ucahtbe/fmm/runs/…): tools/kathleen/sync.sh deletes whatever exists only on
# Kathleen in the tree, outputs of running jobs included.
#
# Every launch runs one rank with every core (1 x 40 on a Kathleen node), Yukawa as `--kd 0 --kim κ`
# (D = 1, so κD is κ), real charges, gradients, §9.1's samples and pruning at the library's default.
# The rules: `calibrated` the library's default (CH2.3d1's Yukawa term since CH2.3d2), `ch4-8b` the
# default before (Yukawa on the plateau). `tools/helmholtz/tasks/ch2-3d2-tables.py` makes the report's
# tables. Stages:
#   smoke    W2 at n = 20,000 with the cap refined 100x, κD = 100, 10⁻³ and 10⁻⁶, the constant
#            density, both rules; and its box measure (a check of the script)
#   verify   `helmholtz_accuracy` under RULES (default `calibrated ch4-8b`, one launch each) on
#            VERIFY_TREES (default W2 at n = 10⁵ with the cap at 10x and at 100x the density),
#            κD = KAPPAS (default 0.01 0.1 1 3 10 30 100 300 1000), DENSITIES (default random
#            constant), the six ε, `--levels` (the degrees and the pruned levels per level)
#   boxes    the box measure: `helmholtz_boxes --m2l defaults` under BOX_RULES (default
#            `calibrated ch4-8b`) on BOX_TREES (default W1 at 10⁵ with 16 points per leaf, W2 at
#            n = 10⁵ with both caps, W3 at 10⁵; `<workload>[@<leaf>]`), κD = BOX_KAPPAS (default 3
#            30 100 300 1000), DENSITIES, the six ε (the full reference at N ≤ 200,000, else §9.1's
#            samples and two targets per box of the deepest level)
#   scans    `helmholtz_calibrate --scan levels` (pruning off) on SCAN_TREES (default W2 at
#            n = 3 × 10⁴ with the cap at 100x, 16 points per leaf: the deepest tree), κD =
#            SCAN_KAPPAS (default 3 10 30 100 300), DENSITIES, the six ε, with SCAN_ARGS (default
#            CH2.3d1's cheap hold: the other levels at the plateau at 10⁻¹⁰, levels at κ a < 0.25
#            not scanned, from degree 3)
#   domain   κ a₀ of a domain larger than the points: `helmholtz_boxes --margin MARGIN` (default
#            1.5, a domain 4 wide) on W1 at 10⁵, κD = DOMAIN_KAPPAS (default 3 30 100 300),
#            DENSITIES, the six ε, under each of BOX_RULES
#   time     one setting per launch: `helmholtz_accuracy` on W1 and W3 at 10⁶, random charges, κD =
#            TIME_KAPPAS (default 10 30 100 300 1000), ε = TIME_EPS (default 1e-3 1e-6 1e-8), two
#            evaluations, the default and `ch4-8b` in the order calibrated, ch4-8b, ch4-8b,
#            calibrated (two launches of each per case)
# TIMEOUT per launch (default 3600 s), ONLY (a regular expression on the launch names), DRY_RUN
# (print the launches only). Each launch writes <out-dir>/<name>.md and .err and a line in
# <out-dir>/runs.log. Only `time` is timed for a decision (the cost against the plateau).
set -u
out=$1
shift
mkdir -p "$out"
out=$(cd "$out" && pwd)
target=${CARGO_TARGET_DIR:-target}/release/examples
C=$target/helmholtz_calibrate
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
N=100000
VERIFY_TREES=${VERIFY_TREES:-w2:$N w2:${N}x100}
KAPPAS=${KAPPAS:-0.01 0.1 1 3 10 30 100 300 1000}
BOX_TREES=${BOX_TREES:-w1:$N@16 w2:$N w2:${N}x100 w3:$N}
BOX_KAPPAS=${BOX_KAPPAS:-3 30 100 300 1000}
SCAN_TREES=${SCAN_TREES:-w2:30000x100@16}
SCAN_KAPPAS=${SCAN_KAPPAS:-3 10 30 100 300}
SCAN_ARGS=${SCAN_ARGS:---hold 0.30,0.25,2.60,1 --hold-eps 1e-10 --min-x 0.25 --first 3}
DOMAIN_KAPPAS=${DOMAIN_KAPPAS:-3 30 100 300}
MARGIN=${MARGIN:-1.5}
TIME_KAPPAS=${TIME_KAPPAS:-10 30 100 300 1000}
TIME_EPS=${TIME_EPS:-1e-3 1e-6 1e-8}
DENSITIES=${DENSITIES:-random constant}
EPS=${EPS:-1e-3,1e-4,1e-5,1e-6,1e-7,1e-8}
RULES=${RULES:-calibrated ch4-8b}
BOX_RULES=${BOX_RULES:-calibrated ch4-8b}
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

# `tag <tree>`: a launch name's part for a tree (`w2:100000x100@16` → `w2-100000x100-n16`).
tag() {
    echo "$1" | sed -e 's/:/-/' -e 's/@/-n/'
}

for stage in "$@"; do
    case $stage in
    smoke)
        for r in $RULES; do
            # shellcheck disable=SC2046
            record "smoke-accuracy-$r" $(mpi 1) "$B" "${COMMON[@]}" --workload w2:20000x100 --kd 0 \
                --kim 100 --charges real --eps 1e-3,1e-6 --density constant --pruning default \
                --rule "$r" --levels --threads "$cores"
        done
        # shellcheck disable=SC2046
        record smoke-boxes $(mpi 1) "$X" --workload w2:20000x100 --kd 0 --kim 100 --eps 1e-3,1e-6 \
            --density constant --charges real --m2l defaults --pruning default --threads "$cores"
        ;;
    verify)
        for d in $DENSITIES; do
            for t in $VERIFY_TREES; do
                for kappa in $KAPPAS; do
                    for r in $RULES; do
                        # shellcheck disable=SC2046
                        record "verify-$(tag "$t")-$kappa-$d-$r" $(mpi 1) "$B" "${COMMON[@]}" \
                            $(tree_args "$t") --kd 0 --kim "$kappa" --charges real --eps "$EPS" \
                            --density "$d" --pruning default --rule "$r" --levels \
                            --threads "$cores"
                    done
                done
            done
        done
        ;;
    boxes)
        for d in $DENSITIES; do
            for t in $BOX_TREES; do
                for kappa in $BOX_KAPPAS; do
                    for r in $BOX_RULES; do
                        # shellcheck disable=SC2046
                        record "boxes-$(tag "$t")-$kappa-$d-$r" $(mpi 1) "$X" $(tree_args "$t") \
                            --kd 0 --kim "$kappa" --eps "$EPS" --density "$d" --charges real \
                            --m2l defaults --pruning default --rule "$r" --threads "$cores"
                    done
                done
            done
        done
        ;;
    scans)
        for d in $DENSITIES; do
            for t in $SCAN_TREES; do
                for kappa in $SCAN_KAPPAS; do
                    # shellcheck disable=SC2046
                    # shellcheck disable=SC2086
                    record "scans-$(tag "$t")-$kappa-$d" $(mpi 1) "$C" $(tree_args "$t") --kd 0 \
                        --kim "$kappa" --scan levels --density "$d" --charges real --eps "$EPS" \
                        $SCAN_ARGS --threads "$cores"
                done
            done
        done
        ;;
    domain)
        for d in $DENSITIES; do
            for kappa in $DOMAIN_KAPPAS; do
                for r in $BOX_RULES; do
                    # shellcheck disable=SC2046
                    record "domain-w1-$N-m$MARGIN-$kappa-$d-$r" $(mpi 1) "$X" --workload "w1:$N" \
                        --margin "$MARGIN" --kd 0 --kim "$kappa" --eps "$EPS" --density "$d" \
                        --charges real --m2l defaults --pruning default --rule "$r" \
                        --threads "$cores"
                done
            done
        done
        ;;
    time)
        for t in w1:1000000 w3:1000000; do
            for kappa in $TIME_KAPPAS; do
                for e in $TIME_EPS; do
                    for o in calibrated:a ch4-8b:a ch4-8b:b calibrated:b; do
                        IFS=: read -r r j <<< "$o"
                        # shellcheck disable=SC2046
                        record "time-$(tag "$t")-$kappa-$e-$r-$j" $(mpi 1) "$B" "${COMMON[@]}" \
                            --workload "$t" --kd 0 --kim "$kappa" --charges real --eps "$e" \
                            --density random --pruning default --rule "$r" --evaluations 2 \
                            --threads "$cores"
                    done
                done
            done
        done
        ;;
    *)
        echo "ch2-3d2-runs.sh: unknown stage $stage" >&2
        exit 2
        ;;
    esac
done
