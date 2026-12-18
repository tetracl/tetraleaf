#!/bin/bash
# tools/helmholtz/tasks/ch2-3f1-runs.sh: the machine runs of Helmholtz CH2.3f1, what Yukawa's degree term
# compensates and the levels under Auto per machine class (docs/helmholtz/tasks/CH2.3f1.md,
# "Machine runs"), from the repository root after
#
#     cargo build --release -p tetraleaf-validate --example helmholtz_boxes
#     tools/helmholtz/tasks/ch2-3f1-runs.sh <out-dir> <stage…>
#
# On Kathleen <out-dir> lies outside the tree, at the root's runs/ch2-3f1/<stage>
# (/scratch/scratch/ucahtbe/fmm/runs/…): tools/kathleen/sync.sh deletes whatever exists only on
# Kathleen in the tree; on locust likewise outside the synced copy.
#
# Accuracy only: every launch runs `helmholtz_boxes` on one rank with every core, Yukawa as
# `--kd 0 --kim κ` (D = 1, so κD is κ), real charges, gradients, the constant density (CH2.3d2's
# worst), the box measure of the deepest level against the direct sum at every point (N ≤ 200,000),
# pruning at the library's default. The rules: `calibrated` the library's default (Yukawa's term,
# c₂ = 0.10, since CH2.3d2), `ch4-8b` the plateau (the default before). P2P names the P2P kernel
# and with it the machine class (`--p2p`; empty: the machine's own, `auto`); the launch names end
# with CLASS (default: P2P, or `native`). Stages:
#   smoke    W1 at 20,000 points, 16 per leaf, κD = 300, 10⁻⁶: Rotation on the plateau with level 4's
#            M2L left out, and the defaults (a check of the script)
#   m24      review 2026-12-03, M24's three runs on W1@16 (W1 at 10⁵, 16 points per leaf), κD =
#            M24_KAPPAS (default 300 500 1000), the six ε, one launch each:
#              rot-plateau, rot-default   Rotation on every level, the plateau and the default
#              rot-plateau-off<l>         the plateau with level l's M2L left out, l in OFF_LEVELS
#                                         (default 4 5; pruning cannot prune the coarsest occupied
#                                         leaf level, A15)
#              rot-plateau-raise          the plateau at 10⁻⁸ with `--study levels` (each level's
#                                         share) and the level of the largest share raised by
#                                         RAISE_BY (default 1,2,3,4,6,8) under Rotation
#              pw-plateau, pw-default     named PlaneWave (Case::defaults under PlaneWave)
#              auto-plateau, auto-default the library's defaults (Auto)
#   classes  the plateau and the default under the library's defaults (`--m2l defaults`) on
#            CLASS_TREES (default W1@16, W2 at n = 10⁵ with the cap at 10x and 100x), κD =
#            CLASS_KAPPAS (default 3 30 100 300 400 500 1000), the six ε, one launch per rule
#   rescan   under the defaults on the plateau at RESCAN_EPS (default 1e-8, then 1e-6): `--study
#            levels` and the level of the largest share raised by RAISE_BY under Auto's M2L
#            (`OverrideM2l::Setting`), on RESCAN_CASES (default W1@16 at κD 100 300 500 1000;
#            `<tree>:<κ>` items)
#   rescan2  the same per case at the ε where the plateau missed most (the self-review's widening:
#            every plateau miss of `classes`), RESCAN2_CASES of `<tree>/<κ>/<ε>[/<levels>]` items
#            (default: NEON's misses, W1@16, W2 and W2 at 100x); with <levels> (e.g. `4,5`) those
#            levels raised together (`--raise-levels … --raise-together`) instead of the binding one;
#            and Rotation on the plateau with level 5 alone raised at κD = 300, 10⁻⁸ (M24's third run)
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
N=100000
W1=w1:$N@16
P2P=${P2P:-}
CLASS=${CLASS:-${P2P:-native}}
M24_KAPPAS=${M24_KAPPAS:-300 500 1000}
OFF_LEVELS=${OFF_LEVELS:-4 5}
RAISE_BY=${RAISE_BY:-1,2,3,4,6,8}
CLASS_TREES=${CLASS_TREES:-$W1 w2:$N w2:${N}x100}
CLASS_KAPPAS=${CLASS_KAPPAS:-3 30 100 300 400 500 1000}
RESCAN_CASES=${RESCAN_CASES:-$W1:100 $W1:300 $W1:500 $W1:1000}
RESCAN_EPS=${RESCAN_EPS:-1e-8 1e-6}
W2=w2:$N
W2C=w2:${N}x100
RESCAN2_CASES=${RESCAN2_CASES:-$W1/30/1e-4 $W1/30/1e-8 $W1/100/1e-6/4,5 $W1/300/1e-7 $W1/400/1e-7 \
$W1/500/1e-4 $W1/500/1e-7 $W1/1000/1e-4 $W2/100/1e-8 $W2/300/1e-8 $W2/400/1e-8 $W2/500/1e-8 \
$W2C/100/1e-4 $W2C/300/1e-4 $W2C/400/1e-4 $W2C/500/1e-6}
EPS=${EPS:-1e-3,1e-4,1e-5,1e-6,1e-7,1e-8}
COMMON=(--kd 0 --charges real --density constant --pruning default --threads "$cores")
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

# `rule <name>`: the `--rule` of a launch name's rule part.
rule() {
    case $1 in
    plateau) echo ch4-8b ;;
    default) echo calibrated ;;
    esac
}

for stage in "$@"; do
    case $stage in
    smoke)
        # shellcheck disable=SC2046
        record "smoke-rot-off4-$CLASS" $(mpi 1) "$X" --workload w1:20000 --leaf-size 16 \
            --kim 300 --eps 1e-6 "${COMMON[@]}" --m2l rotation --rule ch4-8b --m2l-off 4
        # shellcheck disable=SC2046
        record "smoke-auto-$CLASS" $(mpi 1) "$X" --workload w1:20000 --leaf-size 16 --kim 300 \
            --eps 1e-6 "${COMMON[@]}" --m2l defaults
        ;;
    m24)
        for kappa in $M24_KAPPAS; do
            for r in plateau default; do
                # shellcheck disable=SC2046
                record "m24-$kappa-rot-$r-$CLASS" $(mpi 1) "$X" $(tree_args "$W1") --kim "$kappa" \
                    --eps "$EPS" "${COMMON[@]}" --m2l rotation --rule "$(rule $r)"
                # shellcheck disable=SC2046
                record "m24-$kappa-pw-$r-$CLASS" $(mpi 1) "$X" $(tree_args "$W1") --kim "$kappa" \
                    --eps "$EPS" "${COMMON[@]}" --m2l planewave --rule "$(rule $r)"
                # shellcheck disable=SC2046
                record "m24-$kappa-auto-$r-$CLASS" $(mpi 1) "$X" $(tree_args "$W1") \
                    --kim "$kappa" --eps "$EPS" "${COMMON[@]}" --m2l defaults --rule "$(rule $r)"
            done
            for l in $OFF_LEVELS; do
                # shellcheck disable=SC2046
                record "m24-$kappa-rot-plateau-off$l-$CLASS" $(mpi 1) "$X" $(tree_args "$W1") \
                    --kim "$kappa" --eps "$EPS" "${COMMON[@]}" --m2l rotation --rule ch4-8b \
                    --m2l-off "$l"
            done
            # shellcheck disable=SC2046
            record "m24-$kappa-rot-plateau-raise-$CLASS" $(mpi 1) "$X" $(tree_args "$W1") \
                --kim "$kappa" --eps 1e-8 "${COMMON[@]}" --m2l rotation --rule ch4-8b \
                --study levels --raise-by "$RAISE_BY"
        done
        ;;
    classes)
        for t in $CLASS_TREES; do
            for kappa in $CLASS_KAPPAS; do
                for r in plateau default; do
                    # shellcheck disable=SC2046
                    record "classes-$(tag "$t")-$kappa-$r-$CLASS" $(mpi 1) "$X" $(tree_args "$t") \
                        --kim "$kappa" --eps "$EPS" "${COMMON[@]}" --m2l defaults \
                        --rule "$(rule $r)"
                done
            done
        done
        ;;
    rescan)
        for c in $RESCAN_CASES; do
            t=${c%:*}
            kappa=${c##*:}
            for e in $RESCAN_EPS; do
                # shellcheck disable=SC2046
                record "rescan-$(tag "$t")-$kappa-$e-$CLASS" $(mpi 1) "$X" $(tree_args "$t") \
                    --kim "$kappa" --eps "$e" "${COMMON[@]}" --m2l defaults --rule ch4-8b \
                    --study levels --raise-by "$RAISE_BY"
            done
        done
        ;;
    rescan2)
        for c in $RESCAN2_CASES; do
            IFS=/ read -r t kappa e levels <<< "$c"
            raise=()
            name="rescan2-$(tag "$t")-$kappa-$e"
            if [ -n "$levels" ]; then
                raise=(--raise-levels "$levels" --raise-together)
                name="$name-l${levels//,/-}"
            fi
            # shellcheck disable=SC2046
            record "$name-$CLASS" $(mpi 1) "$X" $(tree_args "$t") --kim "$kappa" --eps "$e" \
                "${COMMON[@]}" --m2l defaults --rule ch4-8b --study levels --raise-by "$RAISE_BY" \
                ${raise[@]+"${raise[@]}"}
        done
        # shellcheck disable=SC2046
        record "rescan2-m24-300-rot-plateau-raise5-$CLASS" $(mpi 1) "$X" $(tree_args "$W1") \
            --kim 300 --eps 1e-8 "${COMMON[@]}" --m2l rotation --rule ch4-8b --raise-levels 5 \
            --raise-by "$RAISE_BY"
        ;;
    *)
        echo "ch2-3f1-runs.sh: unknown stage $stage" >&2
        exit 2
        ;;
    esac
done
