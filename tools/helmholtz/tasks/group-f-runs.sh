#!/bin/bash
# tools/helmholtz/tasks/group-f-runs.sh: the machine runs of Helmholtz group F (docs/helmholtz/tasks/group-f.md,
# "Machine runs"), one campaign per machine (Kathleen at 1 x 40 in a `singlenode` job, locust at 1 x 72), from the
# branch's tree, A main's tree at the branch point and B the branch's:
#
#     tools/helmholtz/tasks/group-f-runs.sh <tree A> <tree B> <out-dir> <stage...>
#
# Stages (each launch one setting, release builds, every BLAS thread variable at 1, THREADS threads on one rank,
# default every core):
#   build     both trees' helmholtz_accuracy and scaling (each in its own target directory)
#   rows      CH4.0f, B alone: CH6.2h's matrix (W1 kD 10, 30, 100; W3 kD 10, 30; W4 cube, sphere, plummer, clusters
#             at N = 1e5 and kD 1, 100; eps 1e-3 and 1e-6), `--levels --evaluations 2`, the settings `--m2l rotation`,
#             `--m2l batched --batched-rows off|auto` and `--m2l auto --batched-rows off|auto`, the harness's other
#             settings as CH6.2h ran them (the diagonal form off, so that it takes no level from Batched), REPEATS
#             launches a setting (default 3) in the order
#             A B C D E E D C B A A B C ...
#   diagonal  CH4.2d, A against B: W1 at kD = 500 (eps 1e-6, 1e-8) and kD = 1000 (1e-6) with `--m2l rotation
#             --diagonal rule`, CH4.2b2's cases, `--levels --evaluations 2` (the table "Diagonal M2L": the level
#             call's thread-seconds by part), REPEATS launches a side, A B B A A B
#   kinds     CH4.9c, A against B: Laplace's `scaling --kinds` on the cube at N = 1e7, f64, p = 3, 8, 12, 18,
#             gradients, the library's defaults, `--evals 3`, REPEATS launches a side, A B B A A B
#   slices    CH4.0f's misses on AVX-512 (the rows stage on Kathleen): W1 kD 30 and W3 kD 10 at eps 1e-3,
#             `--m2l auto --levels --evaluations 2` with `--batched-rows off|auto|10|20|40` (forced counts of row
#             slices, finer than auto's groups of 32 rows), REPEATS launches a setting, the order as `rows`
#   d9        D9: tools/helmholtz/tasks/group-a-anchor.sh <A> <B> <out-dir>/d9 (BACKENDS: host on Kathleen,
#             host,cuda on locust)
# GATE=1 (locust, a shared machine) waits before each launch until the runnable threads of /proc/loadavg are at
# most RUNNABLE (default 4) on three samples 2 s apart (group-a-anchor.sh's rule (a)). ONLY (a regular expression
# on the launch names), DRY_RUN=1 (print the launches), TIMEOUT per launch (default 3600 s). Each launch writes
# <out-dir>/<stage>/<name>.md and .err, a line in <out-dir>/runs.log. <out-dir> outside every tree (sync.sh
# deletes what exists only remotely). Tables: tools/helmholtz/tasks/group-f-tables.py.
set -u
A=$(cd "$1" && pwd) B=$(cd "$2" && pwd) OUT=$3
shift 3
mkdir -p "$OUT"
OUT=$(cd "$OUT" && pwd)
here=$(cd "$(dirname "$0")/../../.." && pwd)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 \
    GOTO_NUM_THREADS=1
if [ "$(uname)" = Darwin ]; then
    export HWLOC_COMPONENTS=${HWLOC_COMPONENTS--darwin}
    cores=$(sysctl -n hw.perflevel0.physicalcpu 2> /dev/null || echo 6)
else
    cores=$(env -u OMP_NUM_THREADS nproc)
fi
T=${THREADS:-$cores}
REPEATS=${REPEATS:-3}
TIMEOUT=${TIMEOUT:-3600}
RUNNABLE=${RUNNABLE:-4}
# On locust the branch's environment once (as group-a-anchor.sh).
if [ -z "${TETRALEAF_GH200_ENV:-}" ] && [ -d /data/ucahtbe/envs/fmm-gh200 ]; then
    set +u
    # shellcheck disable=SC1091
    TETRALEAF_REPO_ROOT=$here . "$here/tools/gh200/env.sh" || exit 1
    set -u
fi
RUSTUP_TOOLCHAIN=$(sed -n 's/^channel *= *"\(.*\)"/\1/p' "$here/rust-toolchain.toml")
export RUSTUP_TOOLCHAIN
revision() { head -n 1 "$1/.source-revision" 2> /dev/null || git -C "$1" describe --always --dirty; }
{
    echo "# $(date '+%Y-%m-%d %H:%M:%S') $(hostname) job ${SLURM_JOB_ID:-none}, toolchain $RUSTUP_TOOLCHAIN, $T threads"
    echo "# A $A ($(revision "$A")), B $B ($(revision "$B")), stages $*"
} >> "$OUT/runs.log"

quiet() {
    [ "${GATE:-0}" = 1 ] || return 0
    local calm=0
    while [ "$calm" -lt 3 ]; do
        local runnable
        runnable=$(awk '{ split($4, a, "/"); print a[1] }' /proc/loadavg)
        if [ "$runnable" -le "$RUNNABLE" ]; then calm=$((calm + 1)); else calm=0; sleep 10; fi
        sleep 2
    done
}

# `launch <stage> <name> <command...>`: one launch under the timeout.
launch() {
    local stage=$1 name=$2
    shift 2
    [[ "$stage/$name" =~ ${ONLY:-.} ]] || return 0
    mkdir -p "$OUT/$stage"
    if [ -n "${DRY_RUN:-}" ]; then
        echo "$stage/$name: $*"
        return 0
    fi
    quiet
    local start=$SECONDS
    timeout "$TIMEOUT" "$@" < /dev/null > "$OUT/$stage/$name.md" 2> "$OUT/$stage/$name.err"
    local status=$?
    echo "$stage/$name: exit $status, $((SECONDS - start)) s, load $(cut -d' ' -f1-4 /proc/loadavg 2> /dev/null), $(date +%T)" \
        | tee -a "$OUT/runs.log"
}

example() { echo "$1/target/release/examples/$2"; }

# The A B B A order over REPEATS launches a side: "A B B A A B" for 3.
order() {
    local sides=() i
    for ((i = 0; i < REPEATS; i++)); do
        if ((i % 2 == 0)); then sides+=(A B); else sides+=(B A); fi
    done
    echo "${sides[@]}"
}

for stage in "$@"; do
    case $stage in
        build)
            for dir in "$A" "$B"; do
                if [ -n "${DRY_RUN:-}" ]; then echo "build $dir"; continue; fi
                (cd "$dir" && CARGO_TARGET_DIR=target cargo build -q --release -p tetraleaf-validate \
                    --example helmholtz_accuracy --example scaling) || exit 1
            done
            ;;
        rows)
            X=$(example "$B" helmholtz_accuracy)
            settings=("rotation|--m2l rotation" "batched-off|--m2l batched --batched-rows off"
                "batched-auto|--m2l batched --batched-rows auto" "auto-off|--m2l auto --batched-rows off"
                "auto-auto|--m2l auto --batched-rows auto")
            cases=("w1|--workload w1 --kd 10,30,100" "w3|--workload w3 --kd 10,30")
            for d in cube sphere plummer clusters; do cases+=("w4-$d|--workload w4-$d:100000 --kd 1,100"); done
            for entry in "${cases[@]}"; do
                for ((r = 0; r < REPEATS; r++)); do
                    if ((r % 2 == 0)); then list=("${settings[@]}"); else
                        list=(); for ((k = ${#settings[@]} - 1; k >= 0; k--)); do list+=("${settings[$k]}"); done
                    fi
                    for setting in "${list[@]}"; do
                        # shellcheck disable=SC2086
                        launch rows "${entry%%|*}-${setting%%|*}-$r" "$X" ${entry#*|} --eps 1e-3,1e-6 \
                            --levels --evaluations 2 --threads "$T" ${setting#*|}
                    done
                done
            done
            ;;
        slices)
            X=$(example "$B" helmholtz_accuracy)
            settings=(off auto 10 20 40)
            for entry in "w1|--workload w1 --kd 30" "w3|--workload w3 --kd 10"; do
                for ((r = 0; r < REPEATS; r++)); do
                    if ((r % 2 == 0)); then list=("${settings[@]}"); else
                        list=(); for ((k = ${#settings[@]} - 1; k >= 0; k--)); do list+=("${settings[$k]}"); done
                    fi
                    for setting in "${list[@]}"; do
                        # shellcheck disable=SC2086
                        launch slices "${entry%%|*}-$setting-$r" "$X" ${entry#*|} --eps 1e-3 --m2l auto --levels \
                            --evaluations 2 --threads "$T" --batched-rows "$setting"
                    done
                done
            done
            ;;
        diagonal)
            for c in "500|1e-6" "500|1e-8" "1000|1e-6"; do
                kd=${c%|*} eps=${c#*|} r=0
                for side in $(order); do
                    dir=$A
                    [ "$side" = B ] && dir=$B
                    launch diagonal "w1-$kd-$eps-$side-$r" "$(example "$dir" helmholtz_accuracy)" --workload w1 \
                        --kd "$kd" --eps "$eps" --m2l rotation --diagonal rule --near-v cost --near-wx cost --levels \
                        --evaluations 2 --threads "$T"
                    r=$((r + 1))
                done
            done
            ;;
        kinds)
            for p in 3 8 12 18; do
                r=0
                for side in $(order); do
                    dir=$A
                    [ "$side" = B ] && dir=$B
                    launch kinds "p$p-$side-$r" "$(example "$dir" scaling)" --dist cube --n 10000000 --precision f64 \
                        --p "$p" --threads "$T" --kinds --evals 3
                    r=$((r + 1))
                done
            done
            ;;
        d9)
            if [ -n "${DRY_RUN:-}" ]; then
                echo "d9: tools/helmholtz/tasks/group-a-anchor.sh $A $B $OUT/d9 (BACKENDS ${BACKENDS:-host})"
            else
                BACKENDS=${BACKENDS:-host} "$here/tools/helmholtz/tasks/group-a-anchor.sh" "$A" "$B" "$OUT/d9" \
                    || echo "d9: exit $?" | tee -a "$OUT/runs.log"
            fi
            ;;
        *) echo "unknown stage $stage" >&2; exit 2 ;;
    esac
done
