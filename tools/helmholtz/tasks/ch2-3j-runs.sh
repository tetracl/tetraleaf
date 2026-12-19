#!/bin/bash
# tools/helmholtz/tasks/ch2-3j-runs.sh: the machine runs of Helmholtz CH2.3j, Auto's waves below their quadrature
# range (docs/helmholtz/tasks/CH2.3j.md, "Machine runs"), from the repository root after
#
#     cargo build --release -p tetraleaf-validate --example helmholtz_boxes --example helmholtz_accuracy
#     tools/helmholtz/tasks/ch2-3j-runs.sh <out-dir> <stage…>
#
# On Kathleen <out-dir> lies outside the tree, at the root's runs/ch2-3j/<stage>
# (/scratch/scratch/ucahtbe/fmm/runs/…): tools/kathleen/sync.sh deletes whatever exists only on Kathleen in the
# tree.
#
# Every `helmholtz_boxes` launch runs on one rank with every core (THREADS), real charges, `--m2l defaults
# --pruning default` (every setting the library's, its pruning included), the ε of EPS (default 2e-8, 1.5e-8 and
# 1e-8: the band ε < 2·10⁻⁸ where the change applies and its edge; above it the default is the rule before bit for
# bit by construction), the reference at every point (N = 10⁵ ≤ `--full-max`). Each case runs once per setting of FLOORS
# (default `default kept`: `--wave-floor default`, the library's since CH2.3j, and `--wave-floor kept`, the rule
# before), one setting per launch, the launch named `<stage>-<floor>-<case>`. The errors decide; the build and
# evaluation seconds are reported (one launch per setting, not a decision). Stages:
#   verify   Yukawa (`--kd 0 --kim κ`) on CH2.3i's set: TREES (default W1 and W3 at 10⁵ with 2 and 4 points per leaf)
#            at κD = KAPPAS (default 30 100 300 1000), DENSITIES (default random constant)
#   edge     the trees between F's fit points: E_TREES (default W1 at 10⁵ with 2 and 4 points per leaf) at κD = E_KAPPAS
#            (default 500 700), DENSITIES
#   dense    Yukawa on the default leaves: D_TREES (default W1, W3, W4's Plummer and clusters at 10⁵) at κD = KAPPAS,
#            the constant density (the term's worst)
#   avx2     the miss (Yukawa W1@2 at κD = 1000, the constant density) with the P2P kernel, and so the machine
#            class, AVX2's (`--p2p avx2`)
# Complex k never changes (the rule is Yukawa's), so no stage runs it.
# Every stage shares each case's direct sum through `--reference-cache` in REFS (default <out-dir>/../refs/<case>).
# ONLY (a regular expression on the launch names), DRY_RUN (print the launches only), TIMEOUT per launch (default
# 3600 s). Each launch writes <out-dir>/<name>.md and .err and a line in <out-dir>/runs.log;
# `tools/helmholtz/tasks/ch2-3j-tables.py` makes the report's tables.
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
    mpi="mpirun --mca btl_tcp_if_include lo0 --mca oob_tcp_if_include lo0 --bind-to none --host localhost:$cores --map-by slot -n 1"
else
    cores=$(env -u OMP_NUM_THREADS nproc)
    mpi="mpirun --map-by slot:PE=$cores --bind-to core -n 1"
fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 \
    BLIS_NUM_THREADS=1
TIMEOUT=${TIMEOUT:-3600}
THREADS=${THREADS:-$cores}
N=100000
EPS=${EPS:-2e-8,1.5e-8,1e-8}
FLOORS=${FLOORS:-default kept}
TREES=${TREES:-w1:$N@2 w1:$N@4 w3:$N@2 w3:$N@4}
D_TREES=${D_TREES:-w1:$N@default w3:$N@default w4-plummer:$N@default w4-clusters:$N@default}
KAPPAS=${KAPPAS:-30 100 300 1000}
E_TREES=${E_TREES:-w1:$N@2 w1:$N@4}
E_KAPPAS=${E_KAPPAS:-500 700}
DENSITIES=${DENSITIES:-random constant}
REFS=${REFS:-$out/../refs}

record() {
    local n=$1
    shift
    if [ -n "${ONLY:-}" ] && ! [[ $n =~ $ONLY ]]; then
        return
    fi
    if [ -n "${DRY_RUN:-}" ]; then
        echo "$n: $*"
        return
    fi
    local start=$SECONDS
    {
        echo "# $(date '+%Y-%m-%d %H:%M:%S') $(hostname) job ${SLURM_JOB_ID:-none}"
        echo "# $*"
    } > "$out/$n.err"
    timeout "$TIMEOUT" "$@" < /dev/null > "$out/$n.md" 2>> "$out/$n.err"
    echo "$n: exit $?, $((SECONDS - start)) s, $(date +%T)" | tee -a "$out/runs.log"
}

# One case under each floor: boxes <stage> <case> <reference case> <arguments…>.
boxes() {
    local stage=$1 case=$2 ref=$3
    shift 3
    local r=$REFS/$ref
    [ -n "${DRY_RUN:-}" ] || mkdir -p "$r"
    for floor in $FLOORS; do
        record "$stage-$floor-$case" $mpi "$X" --eps "$EPS" --charges real --m2l defaults --pruning default \
            --threads "$THREADS" --wave-floor "$floor" --reference-cache "$r" "$@"
    done
}

tree_args() {
    if [ "${1#*@}" = default ]; then
        echo "--workload ${1%@*}"
    else
        echo "--workload ${1%@*} --leaf-size ${1#*@}"
    fi
}

tag() {
    echo "$1" | sed -e 's/:/-/g' -e 's/@/-n/'
}

for stage in "$@"; do
    case $stage in
    verify)
        for d in $DENSITIES; do
            for t in $TREES; do
                for kappa in $KAPPAS; do
                    c="$(tag "$t")-$kappa-$d"
                    # shellcheck disable=SC2046
                    boxes verify "$c" "$c" $(tree_args "$t") --kd 0 --kim "$kappa" --density "$d"
                done
            done
        done
        ;;
    edge)
        for d in $DENSITIES; do
            for t in $E_TREES; do
                for kappa in $E_KAPPAS; do
                    c="$(tag "$t")-$kappa-$d"
                    # shellcheck disable=SC2046
                    boxes edge "$c" "$c" $(tree_args "$t") --kd 0 --kim "$kappa" --density "$d"
                done
            done
        done
        ;;
    dense)
        for t in $D_TREES; do
            for kappa in $KAPPAS; do
                c="$(tag "$t")-$kappa-constant"
                # shellcheck disable=SC2046
                boxes dense "$c" "$c" $(tree_args "$t") --kd 0 --kim "$kappa" --density constant
            done
        done
        ;;
    avx2)
        boxes avx2 "w1-$N-n2-1000-constant" "w1-$N-n2-1000-constant" --workload "w1:$N" --leaf-size 2 \
            --kd 0 --kim 1000 --density constant --p2p avx2
        ;;
    *)
        echo "ch2-3j-runs.sh: unknown stage $stage" >&2
        exit 2
        ;;
    esac
done
