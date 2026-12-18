#!/usr/bin/env bash
# tools/helmholtz/tasks/ch5-5-runs.sh: Helmholtz CH5.5's runs (docs/helmholtz/tasks/CH5.5.md), complex k's f64
# range on the diagonal form's levels. Accuracy only, nothing timed: every launch runs `helmholtz_boxes`
# on one rank with every core's threads, D1's six ε, the constant density, complex charges.
#
#     cargo build --release -p tetraleaf-validate --example helmholtz_boxes
#     tools/helmholtz/tasks/ch5-5-runs.sh <out-dir> <stage>…
#
# Stages:
#   g1    the H5 gate's G1: W1@16 (10⁵ points, 16 per leaf) at Re kD 30 × Im kD 700, 800, 1,000 with
#         pruning off, the form by the default (S6's factor), the radii's factor and off (one launch each)
#   ends  CH5.4b2's `ends` at Im kD ≥ 500 under today's defaults (no `--complex`, no `--diagonal`): W1 at
#         §9.1's N and W1@16 at Re kD 30, 100, 300, 500 × Im kD 500, 1,000, pruning by default
# BIN names the `helmholtz_boxes` binary (default target/release/examples/helmholtz_boxes), so that one
# out-dir per binary compares `main`'s with this branch's (`tools/helmholtz/tasks/ch5-5-tables.py same`). Each
# launch writes <out-dir>/<name>.md and .err and a line in <out-dir>/runs.log. TIMEOUT per launch
# (default 3600 s), CORES (the threads; default the M6's first core level, or nproc), ONLY (a regular expression on the launch names), DRY_RUN (print the launches only).
set -u
out=$1
shift
mkdir -p "$out/cache"
out=$(cd "$out" && pwd)
X=${BIN:-${CARGO_TARGET_DIR:-target}/release/examples/helmholtz_boxes}
if [ "$(uname)" = Darwin ]; then
    export HWLOC_COMPONENTS=${HWLOC_COMPONENTS--darwin}
    cores=${CORES:-$(sysctl -n hw.perflevel0.physicalcpu 2> /dev/null || echo 6)}
    launch="mpirun --mca btl_tcp_if_include lo0 --mca oob_tcp_if_include lo0 --bind-to none --host localhost:$cores --map-by slot -n 1"
else
    # GNU nproc honours OMP_NUM_THREADS: count the cores without it.
    cores=${CORES:-$(env -u OMP_NUM_THREADS nproc)}
    launch="mpirun --map-by slot:PE=$cores --bind-to core -n 1"
fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 \
    BLIS_NUM_THREADS=1
TIMEOUT=${TIMEOUT:-3600}
EPS=1e-3,1e-4,1e-5,1e-6,1e-7,1e-8
COMMON=(--charges complex --threads "$cores" --eps "$EPS" --density constant --m2l defaults)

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
        echo "# $(date '+%Y-%m-%d %H:%M:%S') $(hostname)"
        echo "# load: $(uptime)"
        echo "# $*"
    } > "$out/$n.err"
    # shellcheck disable=SC2086
    timeout "$TIMEOUT" $launch "$@" < /dev/null > "$out/$n.md" 2>> "$out/$n.err"
    echo "$n: exit $?, $((SECONDS - start)) s, $(date +%T)" | tee -a "$out/runs.log"
}

# `boxes <name> <tree args> -- <re> <im> <extra>…`: one launch, the reference cached per case.
boxes() {
    local n=$1 tree=$2 re=$3 im=$4
    shift 4
    local cache="$out/cache/$tree-$re-$im"
    mkdir -p "$cache"
    local args
    case $tree in
    w1) args=(--workload w1) ;;
    w1-100000-n16) args=(--workload w1:100000 --leaf-size 16) ;;
    esac
    record "$n" "$X" "${args[@]}" --kd "$re" --kim "$im" "${COMMON[@]}" --reference-cache "$cache" "$@"
}

for stage in "$@"; do
    case $stage in
    g1)
        for im in 700 800 1000; do
            for d in default radii off; do
                boxes "g1-w1-100000-n16-30-$im-$d" w1-100000-n16 30 "$im" --pruning off --diagonal "$d"
            done
        done
        ;;
    ends)
        for t in w1 w1-100000-n16; do
            for re in 30 100 300 500; do
                for im in 500 1000; do
                    boxes "ends-$t-$re-$im" "$t" "$re" "$im" --pruning default
                done
            done
        done
        ;;
    *)
        echo "unknown stage $stage" >&2
        exit 2
        ;;
    esac
done
