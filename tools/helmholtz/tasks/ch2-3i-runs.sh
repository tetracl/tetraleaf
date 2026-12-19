#!/bin/bash
# tools/helmholtz/tasks/ch2-3i-runs.sh: the machine runs of Helmholtz CH2.3i, Yukawa's term on trees
# sparser than its calibration's (docs/helmholtz/tasks/CH2.3i.md, "Machine runs"), from the repository
# root after
#
#     cargo build --release -p tetraleaf-validate --example helmholtz_boxes
#     tools/helmholtz/tasks/ch2-3i-runs.sh <out-dir> <stage…>
#
# On Kathleen <out-dir> lies outside the tree, at the root's runs/ch2-3i/<stage>
# (/scratch/scratch/ucahtbe/fmm/runs/…): tools/kathleen/sync.sh deletes whatever exists only on Kathleen
# in the tree.
#
# Every launch is `helmholtz_boxes` on one rank with every core (THREADS), Yukawa (`--kd 0 --kim κ`, D = 1),
# real charges, `--m2l defaults --pruning default` (every setting the library's, its pruning included), the
# six ε of D1, the reference at every point (N = 10⁵ ≤ `--full-max`). Accuracy only: nothing here is timed
# for a decision (the build and evaluation seconds are reported). Stages:
#   grid     the term's scale on W1 at 10⁵ with 2 points per leaf, the constant density, κD = GRID_KAPPAS
#            (default 300 1000): the rule before CH2.3i (`--rule ch2-3h`) with the Yukawa term at c = 0.5 f
#            (`--yukawa c,0.10`) for f in FACTORS (default 1 4 8 16 32): the factor each case needs
#   verify   the default (the factor on): TREES (default W1 and W3 at 10⁵ with 2 and 4 points per leaf,
#            `<workload>@<leaf>`) at κD = KAPPAS (default 30 100 300 1000), DENSITIES (default random
#            constant)
#   before   the same launches as `verify` with `--sparse-leaves off` (the rule before CH2.3i): the degrees
#            and seconds it replaces
# `verify` and `before` share each case's direct sum through `--reference-cache` in REFS (default
# <out-dir>/../refs/<case>). ONLY (a regular expression on the launch names), DRY_RUN (print the launches only), TIMEOUT per launch
# (default 3600 s). Each launch writes <out-dir>/<name>.md and .err and a line in <out-dir>/runs.log;
# `tools/helmholtz/tasks/ch2-3i-tables.py` makes the report's tables.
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
GRID_KAPPAS=${GRID_KAPPAS:-300 1000}
FACTORS=${FACTORS:-1 4 8 16 32}
REFS=${REFS:-$out/../refs}

# `record <name> <arguments…>`: one launch of helmholtz_boxes under the timeout, its output in <name>.md
# and .err.
record() {
    local n=$1
    shift
    if [ -n "${ONLY:-}" ] && ! [[ $n =~ $ONLY ]]; then
        return
    fi
    # shellcheck disable=SC2086
    set -- $mpi "$X" --kd 0 --eps "$SIX" --charges real --m2l defaults --pruning default \
        --threads "$THREADS" "$@"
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

# `tree_args <tree>`: the workload and the leaf size of `<workload>@<leaf>`.
tree_args() {
    echo "--workload ${1%@*} --leaf-size ${1#*@}"
}

# `tag <tree>`: a launch name's part for a tree (`w1:100000@2` → `w1-100000-n2`).
tag() {
    echo "$1" | sed -e 's/:/-/' -e 's/@/-n/'
}

for stage in "$@"; do
    case $stage in
    grid)
        for kappa in $GRID_KAPPAS; do
            for f in $FACTORS; do
                c=$(awk -v f="$f" 'BEGIN { print 0.5 * f }')
                # shellcheck disable=SC2046
                record "grid-w1-$N-n2-$kappa-f$f" $(tree_args "w1:$N@2") --kim "$kappa" \
                    --density constant --rule ch2-3h --yukawa "$c,0.10"
            done
        done
        ;;
    verify | before)
        extra=()
        [ "$stage" = before ] && extra=(--sparse-leaves off)
        for d in $DENSITIES; do
            for t in $TREES; do
                for kappa in $KAPPAS; do
                    case_refs=$REFS/$(tag "$t")-$kappa-$d
                    [ -n "${DRY_RUN:-}" ] || mkdir -p "$case_refs"
                    # shellcheck disable=SC2046
                    record "$stage-$(tag "$t")-$kappa-$d" $(tree_args "$t") --kim "$kappa" \
                        --density "$d" --reference-cache "$case_refs" ${extra[@]+"${extra[@]}"}
                done
            done
        done
        ;;
    *)
        echo "ch2-3i-runs.sh: unknown stage $stage" >&2
        exit 2
        ;;
    esac
done
