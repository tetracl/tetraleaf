#!/bin/bash
# tools/helmholtz/tasks/ch4-9d-runs.sh: the machine runs of Helmholtz CH4.9d (docs/helmholtz/tasks/CH4.9d.md, "Machine
# runs"), Kathleen in one `singlenode` job, A main's tree at the branch point and B the branch's:
#
#     tools/helmholtz/tasks/ch4-9d-runs.sh <tree A> <tree B> <out-dir> <stage...>
#
# Stages (release builds, every BLAS thread variable at 1, one setting per launch, REPEATS launches a side, default 3):
#   build   both trees' `scaling` and `laplace_leaf` (each tree in its own target directory); A gets B's
#           examples/laplace_leaf.rs when it has none (it uses the public API of `main` only)
#   leaf    the cause, one thread: `laplace_leaf --ps 3,8,12,18 --points 64` (every ISA: scalar, avx2, avx512), A and
#           B in the order A B B A A B, pinned to core 0 by `taskset` where present
#   kinds   the acceptance in the FMM: group F's `scaling --kinds` (cube, N = 1e7, f64, p = 3, 8, 12, 18, gradients,
#           `--evals 3`, THREADS threads, default every core), A, B and R (B with `--p2p reference`: L2P by
#           `tetraleaf_ref::leaf::l2p_many`), in the order A B R R B A A B R per degree
#   tests   on B: `cargo test -p tetraleaf-simd --release -- --include-ignored --show-output` (AVX2 and AVX-512 run here)
# ONLY (a regular expression on the launch names), DRY_RUN=1 (print the launches), TIMEOUT per launch (default 3600 s).
# Each launch writes <out-dir>/<stage>/<name>.md and .err, a line in <out-dir>/runs.log. <out-dir> outside every tree
# (sync.sh deletes what exists only remotely). Tables: tools/helmholtz/tasks/ch4-9d-tables.py.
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
RUSTUP_TOOLCHAIN=$(sed -n 's/^channel *= *"\(.*\)"/\1/p' "$here/rust-toolchain.toml")
export RUSTUP_TOOLCHAIN
revision() { head -n 1 "$1/.source-revision" 2> /dev/null || git -C "$1" describe --always --dirty; }
{
    echo "# $(date '+%Y-%m-%d %H:%M:%S') $(hostname) job ${SLURM_JOB_ID:-none}, toolchain $RUSTUP_TOOLCHAIN, $T threads"
    echo "# A $A ($(revision "$A")), B $B ($(revision "$B")), stages $*"
} >> "$OUT/runs.log"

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

# The order A B R R B A A B R over REPEATS launches a setting.
order3() {
    local sides=() i
    for ((i = 0; i < REPEATS; i++)); do
        if ((i % 2 == 0)); then sides+=(A B R); else sides+=(R B A); fi
    done
    echo "${sides[@]}"
}

pin=()
command -v taskset > /dev/null && pin=(taskset -c 0)

for stage in "$@"; do
    case $stage in
        build)
            for dir in "$A" "$B"; do
                if [ -n "${DRY_RUN:-}" ]; then echo "build $dir"; continue; fi
                [ -f "$dir/tetraleaf-validate/examples/laplace_leaf.rs" ] \
                    || cp "$B/tetraleaf-validate/examples/laplace_leaf.rs" "$dir/tetraleaf-validate/examples/"
                (cd "$dir" && CARGO_TARGET_DIR=target cargo build -q --release -p tetraleaf-validate \
                    --example scaling --example laplace_leaf) || exit 1
            done
            ;;
        leaf)
            r=0
            for side in $(order); do
                dir=$A
                [ "$side" = B ] && dir=$B
                launch leaf "$side-$r" ${pin[@]+"${pin[@]}"} "$(example "$dir" laplace_leaf)" --ps 3,8,12,18 --points 64
                r=$((r + 1))
            done
            ;;
        kinds)
            for p in 3 8 12 18; do
                r=0
                for side in $(order3); do
                    dir=$A extra=()
                    [ "$side" = A ] || dir=$B
                    [ "$side" = R ] && extra=(--p2p reference)
                    launch kinds "p$p-$side-$r" "$(example "$dir" scaling)" --dist cube --n 10000000 --precision f64 \
                        --p "$p" --threads "$T" --kinds --evals 3 ${extra[@]+"${extra[@]}"}
                    r=$((r + 1))
                done
            done
            ;;
        tests)
            if [ -n "${DRY_RUN:-}" ]; then echo "tests $B"; continue; fi
            (cd "$B" && CARGO_TARGET_DIR=target cargo test -p tetraleaf-simd --release -- --include-ignored \
                --show-output) > "$OUT/tests.md" 2>&1
            echo "tests: exit $?" | tee -a "$OUT/runs.log"
            ;;
        *) echo "unknown stage $stage" >&2; exit 2 ;;
    esac
done
