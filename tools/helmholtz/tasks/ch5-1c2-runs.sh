#!/bin/bash
# tools/helmholtz/tasks/ch5-1c2-runs.sh: the machine runs of Helmholtz CH5.1c2, the diagonal form's damping
# factor in the FMM (docs/helmholtz/tasks/CH5.1c2.md, "Machine runs"), from the repository root after
#
#     cargo build --release -p tetraleaf-validate --example helmholtz_boxes
#     tools/helmholtz/tasks/ch5-1c2-runs.sh <out-dir> <stage…>
#
# On Kathleen <out-dir> lies outside the tree, at the root's runs/ch5-1c2/<class>
# (/scratch/scratch/ucahtbe/fmm/runs/…): tools/kathleen/sync.sh deletes whatever exists only on
# Kathleen in the tree; on locust likewise outside the synced copy.
#
# Every launch runs `helmholtz_boxes` on one rank with every core, complex charges, gradients, the
# library's defaults (`--m2l defaults`: CH5.1b's complex-k degrees, pruning on, Auto with the waves and
# the diagonal form's time rule), D1's six ε, the box measure of the deepest level against the direct
# sum (at every point for N ≤ 200,000, else §9.1's samples and two targets per box). The diagonal
# settings of FORMS (default off,s6,0.5:1,radii: the form off, S6's factor, e^{Im(k)(0.5|t| + 2a)}, the
# factor of the radii) run in one launch (`--diagonal`), accuracy and classes only. W1@16 is W1's sphere at 10⁵ points with 16 per
# leaf, W2 W2's sphere at 10⁵ points with the cap at 10×. P2P names the P2P kernel and with it the
# machine class (`--p2p`; empty: the machine's own); the launch names end with CLASS (default: P2P, or
# `native`). The references are cached per case in <out-dir>/cache (`--reference-cache`). Stages:
#   smoke  W1@16 at 100 + 10i, 10⁻⁶ (a check of the script)
#   w1     CH5.1a's W1 grid: W1 (§9.1's N from Re kD) at Re kD in W1_RE (default 10 30 100 300 500) ×
#          Im kD in W1_IM (default 1 3 10 30 100 300), the densities of DENSITIES (default random
#          constant)
#   grid   GRID_TREES (default W1@16, W2) at Re kD in GRID_RE (default 30 100 300 500) × Im kD in
#          GRID_IM (default 1 10 30 100 300), the densities of DENSITIES
#   real   the real-k cases (Im kD = 0; every damping factor is 1 there): W1 at W1_RE, GRID_TREES at
#          GRID_RE, the densities of DENSITIES, `--diagonal off,default`
#   also   CH5.1c's second Also: W1 at ALSO_CASE (default 500/10/1e-6, `<re>/<im>/<ε>`), the constant
#          density, every level's degree at ε/f for f in ALSO_FACTORS (default 100 1000) (`--complex
#          tightened --yukawa c,0`, c = f / (Im kD √3/2), CH5.1b's factor stage) under FORMS; then at the
#          last f and under the defaults' own degrees `--study levels,m2l` with the form off and with
#          each factor (s6, 0.5:1, radii), one launch each
#   times  one setting per launch for the times the factor gains: TIME_CASES (`<tree>/<re>/<im>/<ε>`;
#          default chosen after the w1 stage), the random density, `--diagonal s6`, `radii`, `radii`,
#          `s6` (A B B A), one ε each
# TIMEOUT per launch (default 3600 s), ONLY (a regular expression on the launch names), DRY_RUN
# (print the launches only). Each launch writes <out-dir>/<name>.md and .err and a line in
# <out-dir>/runs.log. Only the `times` stage is read for a time.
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
N=100000
W1=w1:$N@16
W2=w2:$N
P2P=${P2P:-}
CLASS=${CLASS:-${P2P:-native}}
FORMS=${FORMS:-off,s6,0.5:1,radii}
W1_RE=${W1_RE:-10 30 100 300 500}
W1_IM=${W1_IM:-1 3 10 30 100 300}
GRID_TREES=${GRID_TREES:-$W1 $W2}
GRID_RE=${GRID_RE:-30 100 300 500}
GRID_IM=${GRID_IM:-1 10 30 100 300}
DENSITIES=${DENSITIES:-random constant}
ALSO_CASE=${ALSO_CASE:-500/10/1e-6}
ALSO_FACTORS=${ALSO_FACTORS:-100 1000}
TIME_CASES=${TIME_CASES:-}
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

# `tag <tree>`: a launch name's part for a tree (`w2:100000@16` → `w2-100000-n16`).
tag() {
    echo "$1" | sed -e 's/:/-/' -e 's/@/-n/'
}

# `cache <tree> <re> <im> <density>`: the reference cache of a case (one directory per case, so that
# a launch of another case never reads it).
cache() {
    local d
    d="$out/cache/$(tag "$1")-$2-$3-$4"
    mkdir -p "$d"
    echo "--reference-cache $d"
}

# `case <stage> <tree> <re> <im> <density> <forms>`: one launch of a case at D1's six ε.
case_launch() {
    local stage=$1 t=$2 re=$3 im=$4 d=$5 forms=$6
    # shellcheck disable=SC2046
    record "$stage-$(tag "$t")-$re-$im-$d-$CLASS" $(mpi 1) "$X" $(tree_args "$t") --kd "$re" \
        --kim "$im" --eps "$EPS" --density "$d" "${COMMON[@]}" $(cache "$t" "$re" "$im" "$d") \
        --diagonal "$forms"
}

for stage in "$@"; do
    case $stage in
    smoke)
        # shellcheck disable=SC2046
        record "smoke-$CLASS" $(mpi 1) "$X" $(tree_args "$W1") --kd 100 --kim 10 --eps 1e-6 \
            --density constant "${COMMON[@]}" --diagonal "$FORMS"
        ;;
    w1)
        for re in $W1_RE; do
            for im in $W1_IM; do
                for d in $DENSITIES; do
                    case_launch w1 w1 "$re" "$im" "$d" "$FORMS"
                done
            done
        done
        ;;
    grid)
        for t in $GRID_TREES; do
            for re in $GRID_RE; do
                for im in $GRID_IM; do
                    for d in $DENSITIES; do
                        case_launch grid "$t" "$re" "$im" "$d" "$FORMS"
                    done
                done
            done
        done
        ;;
    real)
        for re in $W1_RE; do
            for d in $DENSITIES; do
                case_launch real w1 "$re" 0 "$d" off,default
            done
        done
        for t in $GRID_TREES; do
            for re in $GRID_RE; do
                for d in $DENSITIES; do
                    case_launch real "$t" "$re" 0 "$d" off,default
                done
            done
        done
        ;;
    also)
        IFS=/ read -r re im e <<< "$ALSO_CASE"
        last=
        for f in $ALSO_FACTORS; do
            c=$(awk -v f="$f" -v im="$im" 'BEGIN { printf "%.6g", f / (im * sqrt(3) / 2) }')
            last=$c
            # shellcheck disable=SC2046
            record "also-w1-$re-$im-$e-f$f-$CLASS" $(mpi 1) "$X" --workload w1 --kd "$re" --kim "$im" \
                --eps "$e" --density constant "${COMMON[@]}" $(cache w1 "$re" "$im" constant) \
                --complex tightened --yukawa "$c,0" --diagonal "$FORMS"
        done
        for form in off s6 0.5:1 radii; do
            # shellcheck disable=SC2046
            record "also-study-w1-$re-$im-$e-f${ALSO_FACTORS##* }-${form/:/_}-$CLASS" $(mpi 1) "$X" --workload w1 \
                --kd "$re" --kim "$im" --eps "$e" --density constant "${COMMON[@]}" \
                $(cache w1 "$re" "$im" constant) --complex tightened --yukawa "$last,0" \
                --diagonal "$form" --study levels,m2l
            # shellcheck disable=SC2046
            record "also-study-w1-$re-$im-$e-defaults-${form/:/_}-$CLASS" $(mpi 1) "$X" --workload w1 \
                --kd "$re" --kim "$im" --eps "$e" --density constant "${COMMON[@]}" \
                $(cache w1 "$re" "$im" constant) --diagonal "$form" --study levels,m2l
        done
        ;;
    times)
        if [ -z "$TIME_CASES" ]; then
            echo "ch5-1c2-runs.sh: times needs TIME_CASES" >&2
            exit 2
        fi
        for c in $TIME_CASES; do
            IFS=/ read -r t re im e <<< "$c"
            i=0
            for form in s6 radii radii s6; do
                i=$((i + 1))
                # shellcheck disable=SC2046
                record "times-$(tag "$t")-$re-$im-$e-$i-$form-$CLASS" $(mpi 1) "$X" $(tree_args "$t") \
                    --kd "$re" --kim "$im" --eps "$e" --density random "${COMMON[@]}" \
                    $(cache "$t" "$re" "$im" random) --diagonal "$form"
            done
        done
        ;;
    *)
        echo "ch5-1c2-runs.sh: unknown stage $stage" >&2
        exit 2
        ;;
    esac
done
