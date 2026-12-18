#!/usr/bin/env bash
# Helmholtz CH7.5e's runs on locust's H100: the device `Auto` against `PlaneWave` with `Auto`'s near
# pairs by precision, p, N and distribution, and D9 (docs/helmholtz/tasks/CH7.5e.md, "Machine runs").
#
#     tools/helmholtz/tasks/ch7-5e-runs.sh sweep <layout_sweep> <table cache dir> <out dir>
#     tools/helmholtz/tasks/ch7-5e-runs.sh d9 <tetraleaf-bench A (main)> <tetraleaf-bench B (branch)> <out dir>
#
# Run on locust inside the environment (`. tools/gh200/env.sh`), with binaries built in release
# (`cargo build --release -p tetraleaf-validate --features cuda --example layout_sweep`, `cargo build
# --release -p tetraleaf-bench --features cuda`) and copied out of the tree, so that a later sync
# cannot replace them. Stages (ONLY, a regular expression over the launch names):
#   sweep-<prec>-<dist>-<n>-<i>  `layout_sweep --device cuda --part auto --repeats 10`, three launches
#                      (i = 1, 2, 3, the outermost loop) of: f64 --degrees 4,6,7,8,10,12,14,16,18,20 at
#                      N = 1e4, 1e5, 1e6 and 8,12,16,20 at 1e7; f32 --degrees 4,6,7,8,10 at 1e4, 1e5,
#                      1e6 and 8 at 1e7; the cube and the Plummer sphere (the sweep the rule is read on;
#                      the binary's static rule must be `main`'s);
#   d9-<i>-<A|B>       `tetraleaf-bench --backend cuda --precision f32,f64 --degree <D> --n 1000000`
#                      for each D of DEGREES (default "4 8 12": p = 4 and f32 p = 12 keep their strategy), ten launches A B B A A B B A A B (D9: five runs per side).
# GATE=1 (the default) waits before each launch until the other processes take at most QUIET
# % of a core (150) and the GPU runs no compute process, and repeats a launch once when they
# took more than DURING (200) while it ran; the load and the GPU's processes go into each
# launch's .err. DRY_RUN prints the launches. The BLAS thread variables are set to 1.
set -uo pipefail

usage() { sed -n 2,26p "$0"; exit 2; }
[ "$#" -eq 4 ] || usage
stage=$1
case "$stage" in sweep | d9) ;; *) usage ;; esac
first=$2 second=$3 out=$4
mkdir -p "$out"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 \
    VECLIB_MAXIMUM_THREADS=1
QUIET=${QUIET:-150}
DURING=${DURING:-200}
TIMEOUT=${TIMEOUT:-7200}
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

# `record <name> <command…>`: one launch, its output in <name>.md and .err.
record() {
    local n=$1
    shift
    [[ "$n" =~ ${ONLY:-.} ]] || return 0
    if [ -n "${DRY_RUN:-}" ]; then
        echo "$n: $*"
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
            echo "# $(date -u '+%Y-%m-%d %H:%M:%S') UTC $(hostname)"
            echo "# load: $(uptime)"
            echo "# GPU compute processes: $(gpu_busy)"
            echo "# $*"
        } > "$out/$n.err"
        (timeout "$TIMEOUT" "$@" < /dev/null > "$out/$n.md" 2>> "$out/$n.err") &
        local pid=$! peak=0
        while kill -0 "$pid" 2> /dev/null; do
            sleep 5
            local now
            now=$(others "$pid")
            [ "$now" -gt "$peak" ] && peak=$now
        done
        wait "$pid"
        local status=$?
        echo "# end $(date -u '+%Y-%m-%d %H:%M:%S') UTC, load: $(uptime)" >> "$out/$n.err"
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

if [ "$stage" = sweep ]; then
    sweep=$first tables=$second
    mkdir -p "$tables"
    for i in 1 2 3; do
        for prec in f64 f32; do
            for dist in cube plummer; do
                for n in 1e4 1e5 1e6 1e7; do
                    case "$prec-$n" in
                    f64-1e7) degrees=8,12,16,20 ;;
                    f64-*) degrees=4,6,7,8,10,12,14,16,18,20 ;;
                    f32-1e7) degrees=8 ;;
                    f32-*) degrees=4,6,7,8,10 ;;
                    esac
                    record "sweep-$prec-$dist-$n-$i" "$sweep" --device cuda --part auto \
                        --precision "$prec" --degrees "$degrees" --n "$n" --dist "$dist" \
                        --repeats 10 --table-cache "$tables"
                done
            done
        done
    done
else
    A=$first B=$second
    i=0
    for side in A B B A A B B A A B; do
        i=$((i + 1))
        bench=$A
        [ "$side" = B ] && bench=$B
        for degree in ${DEGREES:-4 8 12}; do
            record "d9-p$degree-$i-$side" "$bench" --backend cuda --precision f32,f64 \
                --degree "$degree" --n 1000000 --output "$out/d9-p$degree-$i-$side.report.md"
        done
    done
fi
