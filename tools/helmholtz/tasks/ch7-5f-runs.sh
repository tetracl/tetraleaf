#!/usr/bin/env bash
# Helmholtz CH7.5f's D9 runs on locust's H100: Laplace's device benchmark and CH7.5c's merge and
# shift times, CubeCL 0.11.0 (`main`, tree A) against 0.11.4 (the branch, tree B), each launch one
# setting, the trees alternating A B B A … (docs/helmholtz/tasks/CH7.5f.md, "Machine runs").
#
#     tools/helmholtz/tasks/ch7-5f-runs.sh <tree A> <tree B> <out dir>
#
# Run on locust inside the environment (`. tools/gh200/env.sh`), each tree built in release first:
# `cargo build --release -p tetraleaf-bench --features cuda` and `cargo build --release -p
# tetraleaf-validate --features cuda --example layout_sweep`. Stages (ONLY, a regular expression
# over the launch names):
#   bench-<i>-<A|B>    `tetraleaf-bench --backend cuda --precision f32,f64 --degree 8 --n 1000000`
#                      (`Auto`, CH7.5c's D9 row), ten launches A B B A A B B A A B;
#   pw-<prec>-<i>-<A|B>  `layout_sweep --device cuda --part planewave --dist cube --n 1e6
#                      --repeats 10` at f64 `--degrees 8,12,18` and f32 `--degrees 8`, four
#                      launches each, A B B A.
# GATE=1 (the default) waits before each launch until the other processes take at most QUIET
# % of a core (150) and the GPU runs no compute process, and repeats a launch once when they
# took more than DURING (200) while it ran; the load and the GPU's processes go into each
# launch's .err. DRY_RUN prints the launches. The BLAS thread variables are set to 1.
set -uo pipefail

[ "$#" -eq 3 ] || { sed -n 2,22p "$0"; exit 2; }
A=$1 B=$2 out=$3
mkdir -p "$out"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 \
    VECLIB_MAXIMUM_THREADS=1
QUIET=${QUIET:-150}
DURING=${DURING:-200}
TIMEOUT=${TIMEOUT:-3600}
gate=true
[ "${GATE:-1}" = 1 ] || gate=false

# The CPU percentage of every process outside this script's process group and the launch's,
# but ps and this user's two executables (as tools/helmholtz/ch2-1d3c2-runs.sh's gate).
group=$(ps -o pgid= -p $$ | tr -d ' ')
others() {
    ps -A -o %cpu=,pgid=,user=,comm= | awk -v me="$group" -v launch="${1:-0}" -v user="$(id -un)" \
        '$2 != me && $2 != launch && $4 !~ /(^| |\/)ps$/ &&
         !($3 == user && $4 ~ /^(tetraleaf-bench|layout_sweep)/) { s += $1 } END { printf "%d", s }'
}
gpu_busy() {
    nvidia-smi --query-compute-apps=pid --format=csv,noheader 2> /dev/null | grep -c .
}

# `record <name> <tree> <command…>`: one launch in <tree>, its output in <name>.md and .err.
record() {
    local n=$1 tree=$2
    shift 2
    [[ "$n" =~ ${ONLY:-.} ]] || return 0
    if [ -n "${DRY_RUN:-}" ]; then
        echo "$n ($tree): $*"
        return 0
    fi
    local attempt=0
    while :; do
        if $gate; then
            while [ "$(others)" -gt "$QUIET" ] || [ "$(gpu_busy)" -gt 0 ]; do sleep 10; done
        fi
        local start=$SECONDS before
        before=$(others)
        {
            echo "# $(date -u '+%Y-%m-%d %H:%M:%S') UTC $(hostname), tree $tree ($(head -n 1 "$tree/.source-revision" 2> /dev/null))"
            echo "# load: $(uptime)"
            echo "# GPU compute processes: $(gpu_busy)"
            echo "# $*"
        } > "$out/$n.err"
        (cd "$tree" && timeout "$TIMEOUT" "$@" < /dev/null > "$out/$n.md" 2>> "$out/$n.err") &
        local pid=$! peak=0
        while kill -0 "$pid" 2> /dev/null; do
            sleep 5
            local now
            now=$(others "$pid")
            [ "$now" -gt "$peak" ] && peak=$now
        done
        wait "$pid"
        local status=$?
        echo "$n: exit $status, $((SECONDS - start)) s, others ${before}% before, ${peak}% peak" \
            "during, $(date -u +%T)" | tee -a "$out/runs.log"
        if $gate && [ "$peak" -gt "$DURING" ] && [ "$attempt" -lt 1 ]; then
            attempt=$((attempt + 1))
            echo "$n: contended, repeat" | tee -a "$out/runs.log"
            continue
        fi
        return
    done
}

tree() { [ "$1" = A ] && echo "$A" || echo "$B"; }

i=0
for side in A B B A A B B A A B; do
    i=$((i + 1))
    record "bench-$i-$side" "$(tree $side)" target/release/tetraleaf-bench --backend cuda \
        --precision f32,f64 --degree 8 --n 1000000 --output "$out/bench-$i-$side.report.md"
done
for prec in f64 f32; do
    degrees=8,12,18
    [ "$prec" = f32 ] && degrees=8
    i=0
    for side in A B B A; do
        i=$((i + 1))
        record "pw-$prec-$i-$side" "$(tree $side)" target/release/examples/layout_sweep \
            --device cuda --precision "$prec" --degrees "$degrees" --n 1e6 --part planewave \
            --dist cube --repeats 10
    done
done
