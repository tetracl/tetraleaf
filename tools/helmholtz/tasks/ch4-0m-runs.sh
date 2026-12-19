#!/bin/bash
# tools/helmholtz/tasks/ch4-0m-runs.sh: the machine runs of Helmholtz CH4.0m (docs/helmholtz/tasks/CH4.0m.md, "Machine
# runs"), Kathleen at 1 x 40 in one `singlenode` job, A main's tree at the branch point and B the branch's:
#
#     tools/helmholtz/tasks/ch4-0m-runs.sh <tree A> <tree B> <out-dir> <stage...>
#
# Stages (each launch one setting, release builds, every BLAS thread variable at 1, one rank, THREADS threads, default
# every core; REPEATS launches a setting, default 3, in the order A B R C C R B A A B R C ..., R and C B's `--m2l
# rotation` and `--m2l batched`):
#   build     both trees' helmholtz_accuracy (each in its own target directory)
#   matrix    the acceptance: CH6.2h's matrix as group F's `rows` (W1 kD 10, 30, 100; W3 kD 10, 30; W4 cube, sphere,
#             plummer, clusters at N = 1e5 and kD 1, 100; eps 1e-3 and 1e-6), `--levels --evaluations 2`, the harness's
#             settings (`Case::new`: the diagonal form off), `--m2l auto` on A and B, `rotation` and `batched` on B
#   defaults  the same matrix under `--settings defaults --levels --evaluations 2`, A and B, one launch a side
#   kinds     the wider scope: W1 kD 30 + 3i (two planes) and W3 Yukawa kappa D 10 (`--kd 0 --kim 10`) at eps 1e-3 and 1e-6,
#             as `matrix` (W3's N comes from kD, so N = 0 at kD 0: the Yukawa case is the stage `yukawa`)
#   yukawa    W3 at N = 4032 (W3 kD 10's) as Yukawa kappa D 10 (`--workload w3:4032 --kd 0 --kim 10`), as `kinds`
#   one       the one-thread cost: W1 kD 30 and W3 kD 10 at eps 1e-3, `--threads 1`, as `matrix`
#   ranks     the same at 40 ranks x 1 thread (Kathleen's split of record, CH8.7), `mpirun --map-by ppr:20:socket:PE=1
#             --bind-to core -n RANKS` (default 40)
# ONLY (a regular expression on the launch names), DRY_RUN=1 (print the launches), TIMEOUT per launch (default 1800 s).
# Each launch writes <out-dir>/<stage>/<name>.md and .err, a line in <out-dir>/runs.log. <out-dir> outside every tree
# (sync.sh deletes what exists only remotely). Tables: tools/helmholtz/tasks/ch4-0m-tables.py.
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
TIMEOUT=${TIMEOUT:-1800}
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

example() { echo "$1/target/release/examples/helmholtz_accuracy"; }
LAUNCHER=()

# `sweep <stage> <threads> <extra> <case...>`: each case ("name|arguments") under the four settings, REPEATS rounds,
# the order reversed every other round.
sweep() {
    local stage=$1 threads=$2 extra=$3
    shift 3
    local settings=("A|$(example "$A")|--m2l auto" "B|$(example "$B")|--m2l auto"
        "R|$(example "$B")|--m2l rotation" "C|$(example "$B")|--m2l batched")
    local entry r k list setting side x args
    for entry in "$@"; do
        for ((r = 0; r < REPEATS; r++)); do
            if ((r % 2 == 0)); then list=("${settings[@]}"); else
                list=(); for ((k = ${#settings[@]} - 1; k >= 0; k--)); do list+=("${settings[$k]}"); done
            fi
            for setting in "${list[@]}"; do
                side=${setting%%|*} x=${setting#*|} args=${x#*|} x=${x%%|*}
                # shellcheck disable=SC2086
                launch "$stage" "${entry%%|*}-$side-$r" ${LAUNCHER[@]+"${LAUNCHER[@]}"} "$x" ${entry#*|} $extra --levels --evaluations 2 \
                    --threads "$threads" $args
            done
        done
    done
}

matrix=("w1|--workload w1 --kd 10,30,100" "w3|--workload w3 --kd 10,30")
for d in cube sphere plummer clusters; do matrix+=("w4-$d|--workload w4-$d:100000 --kd 1,100"); done

for stage in "$@"; do
    case $stage in
        build)
            for dir in "$A" "$B"; do
                if [ -n "${DRY_RUN:-}" ]; then echo "build $dir"; continue; fi
                (cd "$dir" && CARGO_TARGET_DIR=target cargo build -q --release -p tetraleaf-validate \
                    --example helmholtz_accuracy) || exit 1
            done
            ;;
        matrix) sweep matrix "$T" "--eps 1e-3,1e-6" "${matrix[@]}" ;;
        defaults)
            for entry in "${matrix[@]}"; do
                for side in A B; do
                    dir=$A
                    [ "$side" = B ] && dir=$B
                    # shellcheck disable=SC2086
                    launch defaults "${entry%%|*}-$side" "$(example "$dir")" ${entry#*|} --eps 1e-3,1e-6 \
                        --settings defaults --levels --evaluations 2 --threads "$T"
                done
            done
            ;;
        kinds) sweep kinds "$T" "--eps 1e-3,1e-6" "w1c|--workload w1 --kd 30 --kim 3" "w3y|--workload w3 --kd 0 --kim 10" ;;
        yukawa) sweep yukawa "$T" "--eps 1e-3,1e-6" "w3y|--workload w3:4032 --kd 0 --kim 10" ;;
        one) sweep one 1 "--eps 1e-3" "w1|--workload w1 --kd 30" "w3|--workload w3 --kd 10" ;;
        ranks)
            R=${RANKS:-40}
            LAUNCHER=(mpirun --map-by "ppr:$((R / 2)):socket:PE=1" --bind-to core -n "$R")
            sweep ranks 1 "--eps 1e-3" "w1|--workload w1 --kd 30" "w3|--workload w3 --kd 10"
            LAUNCHER=()
            ;;
        *) echo "unknown stage $stage" >&2; exit 2 ;;
    esac
done
