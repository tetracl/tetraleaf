#!/bin/bash
# tools/helmholtz/tasks/ch5-1b-runs.sh: the machine runs of Helmholtz CH5.1b, the degree term under damping
# for complex k (docs/helmholtz/tasks/CH5.1b.md, "Machine runs"), from the repository root after
#
#     cargo build --release -p tetraleaf-validate --example helmholtz_boxes --example helmholtz_calibrate
#     tools/helmholtz/tasks/ch5-1b-runs.sh <out-dir> <stage…>
#
# On Kathleen <out-dir> lies outside the tree, at the root's runs/ch5-1b/<class>
# (/scratch/scratch/ucahtbe/fmm/runs/…): tools/kathleen/sync.sh deletes whatever exists only on
# Kathleen in the tree; on locust likewise outside the synced copy.
#
# Accuracy only: every launch runs on one rank with every core, complex charges, gradients, the
# constant density unless named, pruning the library's (θ_D = 0.01 on complex k since CH5.1a), the
# box measure of the deepest level against the direct sum (at every point for N ≤ 200,000, else §9.1's
# samples and two targets per box). W1@16 is W1's sphere at 10⁵ points with 16 per leaf, W2 and
# W2x100 W2's sphere at 10⁵ points with the cap at 10× and 100×. P2P names the P2P kernel and with it
# the machine class (`--p2p`; empty: the machine's own); the launch names end with CLASS (default:
# P2P, or `native`). The references are cached per case in <out-dir>/cache (`--reference-cache`), so
# that the launches of one case share one. Stages:
#   smoke  W1@16 at 100 + 10i, 10⁻⁶, under `--complex real` and `tightened` (a check of the script)
#   study  STUDY_CASES (default CH5.1a's worst misses on W1, 500 + 10i at 10⁻⁶ and 300 + 30i at
#          10⁻⁷, and W1@16 at the same; `<tree>/<re>/<im>/<ε>` items) under the defaults with `--study
#          levels,m2l` and the binding level raised by RAISE_BY (default 1,2,3,4,6,8), then under
#          Rotation on every level with `--study levels` (truncation alone)
#   scans  `helmholtz_calibrate --scan levels` (Rotation, pruning off, the constant density, D1's six
#          ε) on W1@16 at SCAN_CASES (default 500/10 300/30 100/10 100/100; `<re>/<im>[/<level>]`,
#          a level named scans that level alone)
#   grid   GRID_TREES (default W1@16, W2, W2x100) at Re kD in GRID_RE (default 30 100 300 500) × Im kD
#          in GRID_IM (default 1 10 30 100 300), D1's six ε, under each rule of RULES (default real
#          larger tightened scaled:12,0.1,100 scaled:12,0,100; `--complex`, `scaled:c,c₂,F` a complex-k term, named `scaled_c_c₂_F`),
#          one launch per tree, k and rule
#   factor the tightening each miss needs: FACTOR_TREES (default W1, W1@16) at Re kD in FACTOR_RE
#          (default 100 300 500) × Im kD in FACTOR_IM (default 10 30 100 300), D1's six ε, under
#          `--complex tightened --yukawa c,0` with c = f / (Im kD · √3/2) for f in FACTORS (default
#          10 100 1000): every level's degree at ε / f (W1's domain about the unit cube, a₀ = √3/2;
#          c₂ = 0, no loosening), one launch per tree, k and f
#   w1     CH5.1a's grid: W1 (§9.1's N from Re kD) at Re kD in W1_RE (default 10 30 100 300 500) × Im
#          kD in GRID_IM, the densities of DENSITIES (default random constant), under each rule of
#          W1_RULES (default real)
# TIMEOUT per launch (default 3600 s), ONLY (a regular expression on the launch names), DRY_RUN
# (print the launches only). Each launch writes <out-dir>/<name>.md and .err and a line in
# <out-dir>/runs.log. Nothing here is timed for a decision.
set -u
out=$1
shift
mkdir -p "$out/cache"
out=$(cd "$out" && pwd)
target=${CARGO_TARGET_DIR:-target}/release/examples
X=$target/helmholtz_boxes
C=$target/helmholtz_calibrate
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
W2=w2:$N
W2C=w2:${N}x100
P2P=${P2P:-}
CLASS=${CLASS:-${P2P:-native}}
STUDY_CASES=${STUDY_CASES:-w1/500/10/1e-6 w1/300/30/1e-7 $W1/500/10/1e-6 $W1/300/30/1e-7}
RAISE_BY=${RAISE_BY:-1,2,3,4,6,8}
SCAN_CASES=${SCAN_CASES:-500/10 300/30 100/10 100/100}
GRID_TREES=${GRID_TREES:-$W1 $W2 $W2C}
GRID_RE=${GRID_RE:-30 100 300 500}
GRID_IM=${GRID_IM:-1 10 30 100 300}
RULES=${RULES:-real larger tightened scaled:12,0.1,100 scaled:12,0,100}
FACTOR_TREES=${FACTOR_TREES:-w1 $W1}
FACTOR_RE=${FACTOR_RE:-100 300 500}
FACTOR_IM=${FACTOR_IM:-10 30 100 300}
FACTORS=${FACTORS:-10 100 1000}
W1_RE=${W1_RE:-10 30 100 300 500}
W1_RULES=${W1_RULES:-real}
DENSITIES=${DENSITIES:-random constant}
EPS=${EPS:-1e-3,1e-4,1e-5,1e-6,1e-7,1e-8}
COMMON=(--charges complex --pruning default --threads "$cores")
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

# `rule_tag <rule>`: a launch name's part for a `--complex` rule (`scaled:12,0.1,100` →
# `scaled_12_0.1_100`).
rule_tag() {
    echo "$1" | tr ':,' '__'
}

# `cache <tree> <re> <im> <density>`: the reference cache of a case (one directory per case, so that
# a launch of another case never reads it).
cache() {
    local d="$out/cache/$(tag "$1")-$2-$3-$4"
    mkdir -p "$d"
    echo "--reference-cache $d"
}

for stage in "$@"; do
    case $stage in
    smoke)
        for r in real tightened; do
            # shellcheck disable=SC2046
            record "smoke-$r-$CLASS" $(mpi 1) "$X" $(tree_args "$W1") --kd 100 --kim 10 \
                --eps 1e-6 --density constant "${COMMON[@]}" --m2l defaults --complex "$r"
        done
        ;;
    study)
        for c in $STUDY_CASES; do
            IFS=/ read -r t re im e <<< "$c"
            name="study-$(tag "$t")-$re-$im-$e"
            # shellcheck disable=SC2046
            record "$name-defaults-$CLASS" $(mpi 1) "$X" $(tree_args "$t") --kd "$re" --kim "$im" \
                --eps "$e" --density constant "${COMMON[@]}" $(cache "$t" "$re" "$im" constant) \
                --m2l defaults --study levels,m2l --raise-by "$RAISE_BY"
            # shellcheck disable=SC2046
            record "$name-rotation-$CLASS" $(mpi 1) "$X" $(tree_args "$t") --kd "$re" --kim "$im" \
                --eps "$e" --density constant "${COMMON[@]}" $(cache "$t" "$re" "$im" constant) \
                --m2l rotation --study levels
        done
        ;;
    scans)
        for c in $SCAN_CASES; do
            IFS=/ read -r re im level <<< "$c"
            only=()
            name="scans-$(tag "$W1")-$re-$im"
            if [ -n "$level" ]; then
                only=(--level "$level")
                name="$name-l$level"
            fi
            # shellcheck disable=SC2046
            record "$name-$CLASS" $(mpi 1) "$C" --workload "${W1%@*}" --leaf-size "${W1#*@}" \
                --kd "$re" --kim "$im" --eps "$EPS" --density constant --charges complex \
                --scan levels --threads "$cores" ${only[@]+"${only[@]}"}
        done
        ;;
    grid)
        for t in $GRID_TREES; do
            for re in $GRID_RE; do
                for im in $GRID_IM; do
                    for r in $RULES; do
                        # shellcheck disable=SC2046
                        record "grid-$(tag "$t")-$re-$im-$(rule_tag "$r")-$CLASS" $(mpi 1) "$X" $(tree_args "$t") \
                            --kd "$re" --kim "$im" --eps "$EPS" --density constant "${COMMON[@]}" \
                            $(cache "$t" "$re" "$im" constant) --m2l defaults --complex "$r"
                    done
                done
            done
        done
        ;;
    factor)
        for t in $FACTOR_TREES; do
            for re in $FACTOR_RE; do
                for im in $FACTOR_IM; do
                    for f in $FACTORS; do
                        c=$(awk -v f="$f" -v im="$im" 'BEGIN { printf "%.6g", f / (im * sqrt(3) / 2) }')
                        # shellcheck disable=SC2046
                        record "factor-$(tag "$t")-$re-$im-f$f-$CLASS" $(mpi 1) "$X" $(tree_args "$t") \
                            --kd "$re" --kim "$im" --eps "$EPS" --density constant "${COMMON[@]}" \
                            $(cache "$t" "$re" "$im" constant) --m2l defaults --complex tightened \
                            --yukawa "$c,0"
                    done
                done
            done
        done
        ;;
    w1)
        for re in $W1_RE; do
            for im in $GRID_IM; do
                for d in $DENSITIES; do
                    for r in $W1_RULES; do
                        # shellcheck disable=SC2046
                        record "w1-$re-$im-$d-$(rule_tag "$r")-$CLASS" $(mpi 1) "$X" --workload w1 --kd "$re" \
                            --kim "$im" --eps "$EPS" --density "$d" "${COMMON[@]}" \
                            $(cache w1 "$re" "$im" "$d") --m2l defaults --complex "$r"
                    done
                done
            done
        done
        ;;
    *)
        echo "ch5-1b-runs.sh: unknown stage $stage" >&2
        exit 2
        ;;
    esac
done
