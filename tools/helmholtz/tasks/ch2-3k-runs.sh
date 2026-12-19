#!/bin/bash
# tools/helmholtz/tasks/ch2-3k-runs.sh: the machine runs of Helmholtz CH2.3k, CH2.3i's factor on volume trees and
# complex k on sparse trees (docs/helmholtz/tasks/CH2.3k.md, "Machine runs"), from the repository root after
#
#     cargo build --release -p tetraleaf-validate --example helmholtz_boxes --example helmholtz_accuracy
#     tools/helmholtz/tasks/ch2-3k-runs.sh <out-dir> <stage…>
#
# On Kathleen <out-dir> lies outside the tree, at the root's runs/ch2-3k/<stage>
# (/scratch/scratch/ucahtbe/fmm/runs/…): tools/kathleen/sync.sh deletes whatever exists only on Kathleen in the
# tree.
#
# Every `helmholtz_boxes` launch runs on one rank with every core (THREADS), real charges, `--m2l defaults
# --pruning default` (every setting the library's, its pruning included), the six ε of D1, the reference at every
# point (N = 10⁵ ≤ `--full-max`). Accuracy only: nothing here is timed for a decision (the build and evaluation
# seconds are reported). Stages:
#   complex  complex k on the sparse trees C_TREES (default W1 at 10⁵ with 2 and 4 points per leaf,
#            `<workload>@<leaf>`), C_DENSITIES (default constant, the density the complex-k term serves), at CH5.4b2's
#            `ends` (Re kD 100–500 × Im kD 1, 2.5; Re kD 30–500 × Im kD 500, 1000) and CH5.1b's grid (Re kD 30–500 × Im
#            kD 1–300), each (Re, Im) once; `COMPLEX_ARGS` appended (e.g. `--rule ch2-3h` for the rule before a mend)
#   verify   Yukawa (`--kd 0 --kim κ`) under the default: TREES (default W1 and W3 at 10⁵ with 2 and 4 points per
#            leaf) at κD = KAPPAS (default 30 100 300 1000), DENSITIES (default random constant): CH2.3i's set, so
#            that W3's rows are CH2.3i's `before` and W1's CH2.3i's `verify`
#   census   the volume test's input per tree (`helmholtz_accuracy`'s "Leaves" table, its last column): Yukawa at
#            κD = 300, ε = 10⁻³, the trees of CENSUS (default W1, W2, W3 and W4's distributions at 10⁵ with 2, 4, 16 points
#            per leaf and the default leaves, W1 and W3 at 300, 10³, 3·10³ and 10⁴ with 2 points per leaf, the grid at 46³)
# `complex` and `verify` share each case's direct sum through `--reference-cache` in REFS (default
# <out-dir>/../refs/<case>). ONLY (a regular expression on the launch names), DRY_RUN (print the launches only),
# TIMEOUT per launch (default 3600 s). Each launch writes <out-dir>/<name>.md and .err and a line in
# <out-dir>/runs.log; `tools/helmholtz/tasks/ch2-3k-tables.py` makes the report's tables.
set -u
out=$1
shift
mkdir -p "$out"
out=$(cd "$out" && pwd)
target=${CARGO_TARGET_DIR:-target}/release/examples
X=$target/helmholtz_boxes
A=$target/helmholtz_accuracy
if [ "$(uname)" = Darwin ]; then
    export HWLOC_COMPONENTS=${HWLOC_COMPONENTS--darwin}
    cores=$(sysctl -n hw.perflevel0.physicalcpu 2> /dev/null || echo 6)
    mpi="mpirun --mca btl_tcp_if_include lo0 --mca oob_tcp_if_include lo0 --bind-to none --host localhost:$cores --map-by slot -n 1"
else
    # GNU nproc honours OMP_NUM_THREADS: count the cores without it.
    cores=$(env -u OMP_NUM_THREADS nproc)
    mpi="mpirun --map-by slot:PE=$cores --bind-to core -n 1"
fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 \
    BLIS_NUM_THREADS=1
TIMEOUT=${TIMEOUT:-3600}
THREADS=${THREADS:-$cores}
N=100000
SIX=1e-3,1e-4,1e-5,1e-6,1e-7,1e-8
TREES=${TREES:-w1:$N@2 w1:$N@4 w3:$N@2 w3:$N@4}
KAPPAS=${KAPPAS:-30 100 300 1000}
DENSITIES=${DENSITIES:-random constant}
C_TREES=${C_TREES:-w1:$N@2 w1:$N@4}
C_DENSITIES=${C_DENSITIES:-constant}
COMPLEX_ARGS=${COMPLEX_ARGS:-}
CENSUS=${CENSUS:-}
REFS=${REFS:-$out/../refs}

if [ -z "$CENSUS" ]; then
    for w in w1:$N w2:$N w3:$N w4-plummer:$N w4-clusters:$N; do
        for leaf in 2 4 16 default; do CENSUS="$CENSUS $w@$leaf"; done
    done
    CENSUS="$CENSUS w1:300@2 w1:1000@2 w1:3000@2 w1:10000@2 w3:300@2 w3:1000@2 w3:3000@2 w3:10000@2 grid:97336@2 grid:97336@default"
fi

# `record <name> <command…>`: one launch under the timeout, its output in <name>.md and .err.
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

# `boxes <name> <arguments…>`: one `helmholtz_boxes` launch under the library's settings.
boxes() {
    local n=$1
    shift
    # shellcheck disable=SC2086
    record "$n" $mpi "$X" --eps "$SIX" --charges real --m2l defaults --pruning default --threads "$THREADS" "$@"
}

# `tree_args <tree>`: the workload and the leaf size of `<workload>@<leaf>` (`default`: the library's leaves).
tree_args() {
    if [ "${1#*@}" = default ]; then
        echo "--workload ${1%@*}"
    else
        echo "--workload ${1%@*} --leaf-size ${1#*@}"
    fi
}

# `tag <tree>`: a launch name's part for a tree (`w1:100000@2` → `w1-100000-n2`).
tag() {
    echo "$1" | sed -e 's/:/-/g' -e 's/@/-n/'
}

# `complex_cases`: CH5.4b2's ends and CH5.1b's grid as `<re> <im>` lines, each pair once.
complex_cases() {
    {
        for re in 100 200 300 400 500; do
            for im in 1 2.5; do echo "$re $im"; done
        done
        for re in 30 100 300 500; do
            for im in 500 1000; do echo "$re $im"; done
            for im in 1 10 30 100 300; do echo "$re $im"; done
        done
    } | sort -n -k1,1 -k2,2 -u
}

refs_of() {
    local r=$REFS/$1
    [ -n "${DRY_RUN:-}" ] || mkdir -p "$r"
    echo "$r"
}

for stage in "$@"; do
    case $stage in
    complex)
        for d in $C_DENSITIES; do
            for t in $C_TREES; do
                while read -r re im; do
                    # shellcheck disable=SC2046,SC2086
                    boxes "complex-$(tag "$t")-$re-$im-$d" $(tree_args "$t") --kd "$re" --kim "$im" \
                        --density "$d" --reference-cache "$(refs_of "$(tag "$t")-$re-$im-$d")" $COMPLEX_ARGS
                done < <(complex_cases)
            done
        done
        ;;
    verify)
        for d in $DENSITIES; do
            for t in $TREES; do
                for kappa in $KAPPAS; do
                    # shellcheck disable=SC2046
                    boxes "verify-$(tag "$t")-$kappa-$d" $(tree_args "$t") --kd 0 --kim "$kappa" \
                        --density "$d" --reference-cache "$(refs_of "$(tag "$t")-$kappa-$d")"
                done
            done
        done
        ;;
    census)
        for t in $CENSUS; do
            # shellcheck disable=SC2046,SC2086
            record "census-$(tag "$t")" $mpi "$A" --settings defaults --charges real $(tree_args "$t") \
                --kd 0 --kim 300 --eps 1e-3 --threads "$THREADS"
        done
        ;;
    *)
        echo "ch2-3k-runs.sh: unknown stage $stage" >&2
        exit 2
        ;;
    esac
done
