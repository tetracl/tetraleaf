#!/bin/bash
# tools/helmholtz/tasks/group-a-anchor.sh: the anchor of Helmholtz group A's CHA.6d (docs/helmholtz/tasks/group-a.md, "Machine
# runs"; review 2026-12-16, B42; review 2026-12-14, B33): Laplace's benchmark at a fixed anchor commit (A, CHR.2's
# baseline f4a2c71) against the branch (B), five runs a side in the order A B B A A B B A A B, each side in its own
# checkout and target directory, both built by the toolchain of the branch's rust-toolchain.toml (the anchor predates
# the pin; CHR.2 ran the same 1.99.0):
#
#     tools/helmholtz/tasks/group-a-anchor.sh <checkout A> <checkout B> <out-dir>
#
# Parts (PARTS, default "chr2 dense" where BACKENDS names cuda, else "chr2"):
#   chr2   CHR.2's D9 command as it was: tools/bench/run.sh --backend $BACKENDS --precision f32,f64 --degree 3,6,8,
#          each side's defaults (BACKENDS: host,cuda on locust, host on Kathleen)
#   dense  --backend cuda --strategy dense, f32 and f64, p = 3, 6, 8: the one CUDA strategy both sides share (CUDA's
#          default is PlaneWave at f64 p = 6-20 and f32 p = 6-10 since Helmholtz CH7.5e, Dense before)
#   point  --backend cuda --strategy dense, f64, p = 8 alone: §18's row, for the two-commit check of "other" (A the
#          parent of Phase 5 T6's merge, 04850724; B its merge, 8a225ef0)
# Every run is the side's own tools/bench/run.sh (N = 10^6, the cube with gradients, 2 warm-ups, 10 timed evaluations)
# with every BLAS thread variable at 1. Writes <out-dir>/<run>-<side>-<part>.md and <run>-<side>.log, and runs.log.
# RUSTFLAGS reaches both builds (the aligned set: RUSTFLAGS='-C llvm-args=-align-loops=64' with TARGET_A, TARGET_B).
#
# GATE=1 (a shared machine such as locust; CHA.6a §4: another project's tests evaded a `ps` gate): before each run wait
# until (a) the runnable threads of /proc/loadavg (field 4, instantaneous, unlike the decaying averages, which this
# script's own runs raise) are at most RUNNABLE (default 4) on three samples 2 s apart, and (b) every process outside
# this script's process group but this user's bench and cargo takes at most QUIET % of a core together (default 150,
# the measure of tools/helmholtz/ch2-1d3c2-runs.sh); during the run sample (b) every 5 s; at its end record the peak,
# the runnable threads and the load averages; a run whose peak exceeded DURING (default 300) is repeated once, both
# kept (the repeat's files suffixed -r). DRY_RUN=1 prints the launches. Linux's `ps %cpu` is a process's average over
# its life, so (b) reads a long-lived process that turns busy low; (a) catches it before a run. The exclusions are this
# user's bench and cargo (a one-rank bench starts no `prterun` or `prted`).
# RUSTFLAGS replaces locust's target RUSTFLAGS (rust-lld): the aligned set is Kathleen's alone.
set -u
A=$(cd "$1" && pwd) B=$(cd "$2" && pwd) OUT=$3
mkdir -p "$OUT"
OUT=$(cd "$OUT" && pwd)
here=$(cd "$(dirname "$0")/../../.." && pwd)
BACKENDS=${BACKENDS:-host,cuda}
case $BACKENDS in
    *cuda*) PARTS=${PARTS:-chr2 dense} ;;
    *) PARTS=${PARTS:-chr2} ;;
esac
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 \
    GOTO_NUM_THREADS=1
# On locust: the branch's environment once, and FMM_GH200_ENV set (the guard of the pre-rename run.sh, which tests it
# rather than TETRALEAF_GH200_ENV), so that neither side's run.sh sources its own; the toolchain of the branch's pin on
# both sides. (Until 2026-12-18 02:00 the guard tested FMM_GH200_ENV alone, so the anchor's first locust chain ran side
# A's run.sh under its own env.sh: the same toolchain 1.99.0 and spack environment, the osc directory apart.)
if [ -z "${TETRALEAF_GH200_ENV:-}" ] && [ -d /data/ucahtbe/envs/fmm-gh200 ]; then
    set +u
    # shellcheck disable=SC1091
    TETRALEAF_REPO_ROOT=$here . "$here/tools/gh200/env.sh" || exit 1
    set -u
fi
if [ -n "${TETRALEAF_GH200_ENV:-}" ]; then
    export FMM_GH200_ENV=$TETRALEAF_GH200_ENV
fi
RUSTUP_TOOLCHAIN=$(sed -n 's/^channel *= *"\(.*\)"/\1/p' "$here/rust-toolchain.toml")
export RUSTUP_TOOLCHAIN
target() {
    case $1 in
        A) echo "${TARGET_A:-$A/target}" ;;
        B) echo "${TARGET_B:-$B/target}" ;;
    esac
}
# A checkout's revision: the .source-revision a sync wrote, else git's.
revision() { head -n 1 "$1/.source-revision" 2> /dev/null || git -C "$1" describe --always --dirty; }
features=''
case $BACKENDS in *cuda*) features='--features cuda' ;; esac
{
    echo "# $(date '+%Y-%m-%d %H:%M:%S') $(hostname) job ${SLURM_JOB_ID:-none}, toolchain $RUSTUP_TOOLCHAIN"
    echo "# A $A ($(revision "$A")), B $B ($(revision "$B"))"
    echo "# BACKENDS $BACKENDS, PARTS $PARTS, RUSTFLAGS ${RUSTFLAGS:-}"
} >> "$OUT/runs.log"
for side in A B; do
    dir=${!side}
    package=$(sed -n 's/.*cargo run --release.* -p \([a-z-]*bench\).*/\1/p' "$dir/tools/bench/run.sh" | head -1)
    if [ -n "${DRY_RUN:-}" ]; then
        echo "build $side: $dir, $package, target $(target $side), $features"
        continue
    fi
    # shellcheck disable=SC2086
    (cd "$dir" && CARGO_TARGET_DIR=$(target $side) cargo build -q --release -p "$package" $features) || exit 1
done
group=$(ps -o pgid= -p $$ | tr -d ' ')
QUIET=${QUIET:-150} DURING=${DURING:-300} RUNNABLE=${RUNNABLE:-4}
# The %CPU of every process outside this script's process group but ps and this user's bench and cargo.
others() {
    ps -A -o %cpu=,pgid=,user=,comm= | awk -v me="$group" -v user="$(id -un)" \
        '$2 != me && $4 !~ /(^| |\/)ps$/ &&
         !($3 == user && $4 ~ /^(tetraleaf-bench|nd-fmm-bench|cargo)/) { s += $1 } END { printf "%d", s }'
}
runnable() { cut -d' ' -f4 /proc/loadavg | cut -d/ -f1; }
loads() { cut -d' ' -f1-3 /proc/loadavg; }
quiet() {
    for _ in 1 2 3; do
        [ "$(runnable)" -le "$RUNNABLE" ] && [ "$(others)" -le "$QUIET" ] || return 1
        sleep 2
    done
}
# `one <run> <side> <suffix>`: every part of one run of one side.
one() {
    local i=$1 side=$2 suffix=$3 dir
    dir=${!side}
    (
        cd "$dir" || exit 1
        export CARGO_TARGET_DIR
        CARGO_TARGET_DIR=$(target "$side")
        for part in $PARTS; do
            case $part in
                chr2)
                    tools/bench/run.sh --backend "$BACKENDS" --precision f32,f64 --degree 3,6,8 \
                        --output "$OUT/$i-$side-chr2$suffix.md"
                    ;;
                dense)
                    tools/bench/run.sh --backend cuda --precision f32,f64 --degree 3,6,8 --strategy dense \
                        --output "$OUT/$i-$side-dense$suffix.md"
                    ;;
                point)
                    tools/bench/run.sh --backend cuda --precision f64 --degree 8 --strategy dense \
                        --output "$OUT/$i-$side-point$suffix.md"
                    ;;
            esac || exit 1
        done
    ) > "$OUT/$i-$side$suffix.log" 2>&1
}
i=0
for side in A B B A A B B A A B; do
    i=$((i + 1))
    if [ -n "${DRY_RUN:-}" ]; then
        echo "run $i side $side: ${!side}, parts $PARTS"
        continue
    fi
    suffix=''
    for attempt in 0 1; do
        if [ "${GATE:-0}" = 1 ]; then
            until quiet; do sleep 10; done
        fi
        start="$(date +%T), others $(others) %, runnable $(runnable), load $(loads)"
        echo "[$(date +%T)] run $i$suffix side $side (${!side})"
        one "$i" "$side" "$suffix" &
        pid=$! peak=0
        if [ "${GATE:-0}" = 1 ]; then
            while kill -0 "$pid" 2> /dev/null; do
                sleep 5
                now=$(others)
                [ "$now" -gt "$peak" ] && peak=$now
            done
        fi
        wait "$pid"
        status=$?
        echo "run $i$suffix side $side: exit $status; start $start; end $(date +%T), runnable $(runnable)," \
            "load $(loads), others peak $peak %" >> "$OUT/runs.log"
        if [ "${GATE:-0}" = 1 ] && [ "$peak" -gt "$DURING" ] && [ "$attempt" = 0 ]; then
            echo "run $i side $side: contended (peak $peak %), repeated" >> "$OUT/runs.log"
            suffix=-r
            continue
        fi
        break
    done
done
echo "done $(date '+%Y-%m-%d %H:%M:%S')" >> "$OUT/runs.log"
