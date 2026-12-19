#!/bin/bash
# tools/helmholtz/tasks/cha-24-runs.sh: the machine runs of Helmholtz CHA.24 (docs/helmholtz/tasks/CHA.24.md, "Machine
# runs"): Kathleen in one `singlenode` job, locust detached; A main's tree at the branch point, B the branch's:
#
#     tools/helmholtz/tasks/cha-24-runs.sh <tree A> <tree B> <out-dir> <stage...>
#
# Stages (release builds, every BLAS thread variable at 1, one setting per launch):
#   build   both trees' `scaling`, `laplace_leaf` and `p2p_blocks` (each tree in its own target directory); A gets B's
#           examples/p2p_blocks.rs and its Cargo.toml entry when it has none (public API of `main` only)
#   blocks  the cost per call, one thread: `p2p_blocks` (every ISA, or ISA=<isa>), A and B, REPEATS launches a side
#           (default 3) in the order A B B A A B, pinned to core 0 by `taskset` where present
#   leaf    CH4.9d's `laplace_leaf --ps 3,8,12,18` (AVX-512's `load3` in L2P), as `blocks`
#   d9      constraint 1, Laplace's FMM: `scaling --dist cube --n 1000000 --p 6 --threads THREADS --kinds --evals 3` at
#           the settings of D9_CASES (default "f64:1 f64:4 f32:4", precision:rhs), D9_REPEATS launches a side (default 5)
#           in the order A B B A A B B A A B per case
#   tests   on B: `cargo test -p tetraleaf-simd --release -- --include-ignored --show-output`
# ONLY (a regular expression on the launch names), DRY_RUN=1 (print the launches), TIMEOUT per launch (default 1800 s),
# THREADS (default every core). Each launch writes <out-dir>/<stage>/<name>.md and .err and a line in <out-dir>/runs.log.
# <out-dir> outside every tree (sync.sh deletes what exists only remotely). Tables: tools/helmholtz/tasks/cha-24-tables.py.
set -u
A=$(cd "$1" && pwd) B=$(cd "$2" && pwd) OUT=$3
shift 3
mkdir -p "$OUT"
OUT=$(cd "$OUT" && pwd)
here=$(cd "$(dirname "$0")/../../.." && pwd)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 \
    GOTO_NUM_THREADS=1
if [ "$(uname)" = Darwin ]; then
    echo "cha-24-runs.sh: no timed run on the M6 (root CLAUDE.md)" >&2
    exit 2
fi
cores=$(env -u OMP_NUM_THREADS nproc)
T=${THREADS:-$cores}
REPEATS=${REPEATS:-3}
D9_REPEATS=${D9_REPEATS:-5}
TIMEOUT=${TIMEOUT:-1800}
D9_CASES=${D9_CASES:-"f64:1 f64:4 f32:4"}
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

# The A B B A order over `$1` launches a side.
order() {
    local sides=() i
    for ((i = 0; i < $1; i++)); do
        if ((i % 2 == 0)); then sides+=(A B); else sides+=(B A); fi
    done
    echo "${sides[@]}"
}

pin=()
command -v taskset > /dev/null && pin=(taskset -c 0)
isa=()
[ -n "${ISA:-}" ] && isa=(--isa "$ISA")

for stage in "$@"; do
    case $stage in
        build)
            for dir in "$A" "$B"; do
                if [ -n "${DRY_RUN:-}" ]; then echo "build $dir"; continue; fi
                if [ ! -f "$dir/tetraleaf-validate/examples/p2p_blocks.rs" ]; then
                    cp "$B/tetraleaf-validate/examples/p2p_blocks.rs" "$dir/tetraleaf-validate/examples/"
                    printf '\n[[example]]\nname = "p2p_blocks"\n' >> "$dir/tetraleaf-validate/Cargo.toml"
                fi
                (cd "$dir" && CARGO_TARGET_DIR=target cargo build -q --release -p tetraleaf-validate \
                    --example scaling --example laplace_leaf --example p2p_blocks) || exit 1
            done
            ;;
        blocks | leaf)
            r=0
            for side in $(order "$REPEATS"); do
                dir=$A
                [ "$side" = B ] && dir=$B
                if [ "$stage" = blocks ]; then
                    launch blocks "$side-$r" ${pin[@]+"${pin[@]}"} "$(example "$dir" p2p_blocks)" ${isa[@]+"${isa[@]}"}
                else
                    launch leaf "$side-$r" ${pin[@]+"${pin[@]}"} "$(example "$dir" laplace_leaf)" --ps 3,8,12,18 \
                        ${isa[@]+"${isa[@]}"}
                fi
                r=$((r + 1))
            done
            ;;
        d9)
            for case in $D9_CASES; do
                precision=${case%%:*} rhs=${case##*:}
                r=0
                for side in $(order "$D9_REPEATS"); do
                    dir=$A
                    [ "$side" = B ] && dir=$B
                    launch d9 "$precision-rhs$rhs-$side-$r" "$(example "$dir" scaling)" --dist cube --n 1000000 \
                        --precision "$precision" --p 6 --threads "$T" --rhs "$rhs" --kinds --evals 3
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
