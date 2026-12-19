#!/bin/bash
# tools/helmholtz/tasks/ch6-1i-runs.sh: the runs of Helmholtz CH6.1i, with CH9.1d2 (docs/helmholtz/tasks/CH9.1d.md,
# "CH9.1d2"): the waves' rule (iprec 2 at the level's degree at ε ≥ 10⁻⁶, CH6.1e) near Laplace, and A22's box run. From
# the repository root after
#
#     cargo build --release -p tetraleaf-validate --example helmholtz_accuracy --example helmholtz_boxes
#     tools/helmholtz/tasks/ch6-1i-runs.sh <out-dir> <stage…>
#
# Accuracy only, nothing timed: no quiet gate, the M6 allowed. One rank × THREADS threads (default every core), BLAS
# threads 1, `--settings defaults` (every setting the library's: group D's Yukawa defaults, the waves' halving among
# them); each launch's output <out-dir>/<stage>-<case>.md, a line per launch in <out-dir>/runs.log. Stages:
#   fmm    W1 and W4's clusters at N = 10⁵, real k at kD 0.01, 0.1, 1 and Yukawa at κD 0.01, 0.1, 1 (`--kd 0 --kim κ`, real charges),
#          ε 10⁻³ to 10⁻⁶, `--m2l rotation,planewave`: Rotation, then the waves by the rule (CH2.1d2b §3.3's cases)
#   scan   the same trees at ε = 10⁻⁶, `--m2l planewave-scan`: Rotation, then each level with a quadrature at iprec 1, 2
#          and 3 alone (CH6.1e's level scan: which level carries the FMM's excess)
#   a22    A22 (review 2026-12-08): W1@16 (W1 at 10⁵, 16 points per leaf) at kD = 500 + 3i, the constant density (CH5.4b1's
#          window case), ε = 10⁻⁸, `helmholtz_boxes
#          --study levels` with the diagonal form off and on (`--diagonal off`, the default), the box measure by level;
#          on an x86 node also AVX2's class (`--p2p avx2`, CH5.4's)
set -u
out=$1
shift
mkdir -p "$out"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
target=${CARGO_TARGET_DIR:-target}/release/examples
A=$target/helmholtz_accuracy
X=$target/helmholtz_boxes
if [ "$(uname)" = Darwin ]; then
    export HWLOC_COMPONENTS=${HWLOC_COMPONENTS--darwin}
    T=${THREADS:-6}
    M="mpirun --mca btl_tcp_if_include lo0 --mca oob_tcp_if_include lo0 --bind-to none --host localhost:$T --map-by slot -n 1"
else
    T=${THREADS:-$(env -u OMP_NUM_THREADS nproc)}
    M="mpirun --map-by slot:PE=$T --bind-to core -n 1"
fi
# `launch <name> <command…>`: one launch, its output and a line in runs.log.
launch() {
    local name=$1 start=$SECONDS
    shift
    "$@" > "$out/$name.md" 2> "$out/$name.err"
    echo "$name: exit $?, $((SECONDS - start)) s, $(date +%T)" | tee -a "$out/runs.log"
}
trees=("w1|--workload w1:100000" "clusters|--workload w4-clusters:100000")
# `cases <stage> <eps> <m2l>`: every tree at real kD 0.01, 0.1, 1 (one launch) and at each Yukawa κD.
cases() {
    local stage=$1 eps=$2 m2l=$3 tree k
    for tree in "${trees[@]}"; do
        # Word splitting of the launcher and the tree's arguments is intended.
        # shellcheck disable=SC2086
        launch "$stage-${tree%%|*}-real" $M "$A" ${tree#*|} --kd 0.01,0.1,1 --eps "$eps" --settings defaults \
            --m2l "$m2l" --threads "$T"
        for k in 0.01 0.1 1; do
            # shellcheck disable=SC2086
            launch "$stage-${tree%%|*}-yukawa-$k" $M "$A" ${tree#*|} --kd 0 --kim "$k" --charges real --eps "$eps" --settings defaults \
                --m2l "$m2l" --threads "$T"
        done
    done
}
for stage in "$@"; do
    case $stage in
        fmm) cases fmm 1e-3,1e-4,1e-5,1e-6 rotation,planewave ;;
        scan) cases scan 1e-6 planewave-scan ;;
        a22)
            classes=native
            grep -q avx512f /proc/cpuinfo 2> /dev/null && classes="native avx2"
            for c in $classes; do
                for form in off default; do
                    p2p=()
                    [ "$c" = native ] || p2p=(--p2p "$c")
                    # shellcheck disable=SC2086
                    launch "a22-$c-$form" $M "$X" --m2l defaults --pruning default --study levels --refine 8 \
                        --refine-faces --worst 8 --workload w1:100000 --leaf-size 16 --kd 500 --kim 3 --density constant --eps 1e-8 \
                        --diagonal "$form" --threads "$T" ${p2p[@]+"${p2p[@]}"}
                done
            done
            ;;
        *) echo "ch6-1i-runs.sh: unknown stage $stage (fmm scan a22)" >&2; exit 2 ;;
    esac
done
