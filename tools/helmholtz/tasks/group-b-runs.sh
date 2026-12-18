#!/bin/bash
# tools/helmholtz/tasks/group-b-runs.sh: the locust campaign of Helmholtz group B (docs/helmholtz/tasks/group-b.md, "Machine
# runs"; CH7.8, CH7.9, CH7.5g), from the branch's tree on locust:
#
#     tools/helmholtz/tasks/group-b-runs.sh <out-dir> <base-tree> <stage…>
#
# <base-tree> is a checkout of `main` before the group (its own target/). Stages:
#   build      the CUDA builds: `helmholtz_fmm3d` in both trees (target/cuda), `scaling` in this one (target/cuda);
#              the host's `helmholtz_fmm3d` in this one (target: the problem files, `kinds`' host launches)
#   residency  CH7.8's A/B: the device rows of CH7.6 (ROWS, default nine of its eighteen) at EPS (default T3) on one
#              rank × 72 threads, `main`'s build then this one's, each through `ch9-1-runs.sh ours` with no host split
#              (launches a and b), the GPU's used memory sampled every 100 ms (G7): <out-dir>/res-main, res-branch
#   kinds      CH7.9's device costs: this build with `--device-kind-sync on` (every device level call between two
#              syncs: the kind times a breakdown; the diagonal calls' S → F seconds, A33) beside the host at 1 × 72,
#              the same rows: <out-dir>/kinds
#   leaf       CH7.9's leaf size on the device: LEAF_ROWS (default w1-500, w2-500, w3u-200) at 1e-6, `--leaf-size` over
#              LEAF_SIZES (default 64 128 256 512 1024) forward then reversed (four launches per size with a and b):
#              <out-dir>/leaf-<size>-<pass>
#   cand-build the candidate tree's CUDA `helmholtz_fmm3d` (CAND, default /data/ucahtbe/fmm/group-b-cand: this branch with
#              a candidate CUDA table, B5)
#   ab         B5's A/B of a candidate CUDA table: this build (A) against the candidate's (B) on ROWS at EPS, A B B A
#              (each `ch9-1-runs.sh ours` launches a and b): <out-dir>/ab-<AB_NAME>-{a1,b1,b2,a2} (AB_NAME default wx: the
#              W and X costs; `leaf`: the points per leaf)
#   lalpha     CH7.5g's device constants: Laplace's `scaling --backend cuda --kinds --near off` (the fitted α per kind,
#              `alpha_ns`) on the Plummer sphere and the clusters at N = 10⁶, f64 p = 3, 6, 8, 12 and f32 p = 3, 6, 8,
#              one rank: <out-dir>/lalpha-<case>.log
#   lnear      CH7.5g's A/B: the same cases with the near rule of the host's constants (`--near cost`) against the
#              crossovers LNEAR (a file of `<case> W,X` lines from `group-b-tables.py lalpha`), three launches each in
#              A B B A A order: <out-dir>/lnear-<case>-<rule>-<n>.log
# GATE=1 (the default) waits for a quiet locust before each launch (`ch9-1-runs.sh`'s gate for its stages, the same
# `others` here). Release builds, the BLAS threads at 1. Times are read on a quiet locust only, never asserted.
set -u
out=$1 base=$2
shift 2
mkdir -p "$out"
out=$(cd "$out" && pwd)
root=$(CDPATH='' cd -- "$(dirname -- "$0")/../../.." && pwd)
base=$(cd "$base" && pwd)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RUST_MIN_STACK=8388608
GATE=${GATE:-1}
EPS=${EPS:-T3}
ROWS=${ROWS:-'^(w1-100|w1-500|w2-100|w2-500|w3-100|w3u-200|cube-10|clus-10|dp-w1-100)$'}
LEAF_ROWS=${LEAF_ROWS:-'^(w1-500|w2-500|w3u-200)$'}
LEAF_SIZES=${LEAF_SIZES:-64 128 256 512 1024}
QUIET=${QUIET:-50}
TIMEOUT=${TIMEOUT:-3600}
F_BRANCH=$root/target/cuda/release/examples/helmholtz_fmm3d
CAND=${CAND:-/data/ucahtbe/fmm/group-b-cand}
F_CAND=$CAND/target/cuda/release/examples/helmholtz_fmm3d
F_MAIN=$base/target/cuda/release/examples/helmholtz_fmm3d
SCALING=$root/target/cuda/release/examples/scaling
group=$(ps -o pgid= $$ | tr -d ' ')

note() { echo "$*" | tee -a "$out/runs.log"; }

# The CPU of every process but this script's group and this user's own launches, in % of a core (ch9-1-runs.sh's).
others() {
    ps -A -o %cpu=,pgid=,user=,comm= | awk -v me="$group" -v user="$(id -un)" \
        '$2 != me && $4 !~ /(^| |\/)ps$/ &&
         !($3 == user && $4 ~ /^(helmholtz_|scaling$|prterun|prted|fmm3d_driver|python3|nvidia-smi)/) { s += $1 }
         END { printf "%d", s }'
}

# `campaign <out> <binary> [VAR=value…]`: ch9-1-runs.sh's stage `ours`, device launches only, on ROWS at EPS.
campaign() {
    local dir=$1 binary=$2
    shift 2
    env "$@" SPLITS="${HOST_SPLITS:- }" DEVICE_SPLITS=1x72 F_DEVICE="$binary" EPS="$EPS" TIER=1,2 GATE="$GATE" \
        ROWS="$ROWS" F="$root/target/release/examples/helmholtz_fmm3d" bash "$root/tools/helmholtz/ch9-1-runs.sh" \
        "$dir" problems ours
}

# `scaling_launch <name> <arguments…>`: one launch of `scaling` on one rank, after the gate.
scaling_launch() {
    local n=$1
    shift
    if [ "$GATE" = 1 ]; then
        while [ "$(others)" -gt "$QUIET" ]; do sleep 10; done
    fi
    local start=$SECONDS
    {
        echo "# $(date '+%Y-%m-%d %H:%M:%S') $(hostname) load $(cut -d' ' -f1-3 /proc/loadavg)"
        echo "# $SCALING $*"
    } > "$out/$n.log"
    timeout "$TIMEOUT" mpirun -n 1 "$SCALING" "$@" >> "$out/$n.log" 2>&1 < /dev/null
    note "$n: exit $?, $((SECONDS - start)) s, $(date +%T), load $(cut -d' ' -f1-3 /proc/loadavg)"
}

# The cases of `lalpha` and `lnear`: <name> <arguments of scaling>.
laplace_cases() {
    local dist prec p
    for dist in plummer clusters; do
        for prec in f64:3 f64:6 f64:8 f64:12 f32:3 f32:6 f32:8; do
            p=${prec#*:}
            echo "$dist-n1000000-${prec%:*}-p$p --dist $dist --n 1000000 --precision ${prec%:*} --p $p"
        done
    done
}

for stage in "$@"; do
    note "=== $(date '+%Y-%m-%d %H:%M') stage $stage, source $(head -n 1 "$root/.source-revision" 2> /dev/null), base $(head -n 1 "$base/.source-revision" 2> /dev/null)"
    case $stage in
    build)
        (cd "$base" && CARGO_TARGET_DIR=target/cuda cargo build -q --release -p tetraleaf-validate --features cuda \
            --example helmholtz_fmm3d) > "$out/build-main.log" 2>&1
        note "build main: exit $?"
        (cd "$root" && CARGO_TARGET_DIR=target/cuda cargo build -q --release -p tetraleaf-validate --features cuda \
            --example helmholtz_fmm3d --example scaling) > "$out/build-branch.log" 2>&1
        note "build branch: exit $?"
        (cd "$root" && cargo build -q --release -p tetraleaf-validate --example helmholtz_fmm3d) \
            >> "$out/build-branch.log" 2>&1
        note "build branch host: exit $?"
        ;;
    cand-build)
        (cd "$CAND" && CARGO_TARGET_DIR=target/cuda cargo build -q --release -p tetraleaf-validate --features cuda \
            --example helmholtz_fmm3d) > "$out/build-cand.log" 2>&1
        note "build cand: exit $?"
        ;;
    wx | ab)
        name=${AB_NAME:-wx}
        campaign "$out/ab-$name-a1" "$F_BRANCH"
        campaign "$out/ab-$name-b1" "$F_CAND"
        campaign "$out/ab-$name-b2" "$F_CAND"
        campaign "$out/ab-$name-a2" "$F_BRANCH"
        ;;
    residency)
        campaign "$out/res-main" "$F_MAIN" DEVICE_MEMORY_MS=100
        campaign "$out/res-branch" "$F_BRANCH" DEVICE_MEMORY_MS=100
        ;;
    kinds)
        HOST_SPLITS=1x72 campaign "$out/kinds" "$F_BRANCH" DEVICE_ARGS="--device-kind-sync on"
        ;;
    leaf)
        for pass in fwd rev; do
            sizes=$LEAF_SIZES
            [ $pass = rev ] && sizes=$(echo "$LEAF_SIZES" | tr ' ' '\n' | tac | tr '\n' ' ')
            for size in $sizes; do
                ROWS=$LEAF_ROWS EPS=1e-6 campaign "$out/leaf-$size-$pass" "$F_BRANCH" DEVICE_ARGS="--leaf-size $size"
            done
        done
        ;;
    lalpha)
        laplace_cases | while read -r name args; do
            # shellcheck disable=SC2086
            scaling_launch "lalpha-$name" $args --backend cuda --kinds --near off --evals 5
        done
        ;;
    lnear)
        [ -f "${LNEAR:-}" ] || { note "lnear: LNEAR names no file of crossovers"; continue; }
        laplace_cases | while read -r name args; do
            device=$(awk -v n="$name" '$1 == n { print $2 }' "$LNEAR")
            [ -n "$device" ] || continue
            i=0
            for rule in cost device device cost cost; do
                i=$((i + 1))
                near=$([ $rule = cost ] && echo cost || echo "$device")
                # shellcheck disable=SC2086
                scaling_launch "lnear-$name-$rule-$i" $args --backend cuda --near "$near" --evals 10 --errors 1
            done
        done
        ;;
    *) note "unknown stage $stage" ;;
    esac
done
note "=== $(date '+%Y-%m-%d %H:%M') done"
