#!/bin/bash
# tools/helmholtz/tasks/cha-7c-d9.sh: D9 of Helmholtz CHA.7c (docs/helmholtz/tasks/CHA.7c.md, "Machine runs"):
# five runs per side in the order A B B A A B B A A B, A `main` and B the branch, each in its own
# checkout and target directory; every run is tetraleaf-bench (tools/bench/run.sh, host only, every
# core) at N = 10^6 on the cube, 10 timed evaluations after 2 warm-ups:
#   auto      `--strategy auto`, f32 and f64, p = 3, 6, 8 (`--kinds sync`, the bench's default)
#   dense     `--strategy dense`, f32 and f64, p = 6
#   classes   `--strategy classes`, f32 and f64, p = 6
#   rotation  `--strategy rotation`, f32 and f64, p = 6
#   off       `--strategy auto`, f64, p = 6, `--kinds off` (the library's untimed default path)
#
#     tools/helmholtz/tasks/cha-7c-d9.sh <checkout A> <checkout B> <out-dir>
#
# PARTS (default "auto dense classes rotation off") selects parts, and PRECISION (default f32,f64)
# the precisions of the parts but `off`: D9's repeat of a failing row runs that row alone (CHA.7c,
# `PARTS=rotation PRECISION=f32`).
# Each side builds tetraleaf-bench in release first (CARGO_TARGET_DIR per side: <checkout>/target,
# unless TARGET_A / TARGET_B name one). Writes <out-dir>/<run>-<side>-<part>.md and <run>-<side>.log;
# `tools/helmholtz/tasks/cha-7c-d9.py <out-dir>` gives D9's table. A timing run: on locust check `uptime`
# and `nvidia-smi` first; on Kathleen inside an exclusive `singlenode` job (`run.sbatch`).
# GATE=1 (Helmholtz CH8.6a, for a shared machine such as locust): before each run, wait until every
# process outside this script's process group takes at most QUIET % of a core together (default 150;
# the measure of tools/helmholtz/ch2-1d3c2-runs.sh), and append the run's load before and after to
# <out-dir>/gate.txt.
set -u
A=$1 B=$2 OUT=$3
mkdir -p "$OUT"
OUT=$(cd "$OUT" && pwd)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 \
    BLIS_NUM_THREADS=1
target() {
    case $1 in
        A) echo "${TARGET_A:-$A/target}" ;;
        B) echo "${TARGET_B:-$B/target}" ;;
    esac
}
for side in A B; do
    dir=${!side}
    (cd "$dir" && CARGO_TARGET_DIR=$(target $side) cargo build -q --release -p tetraleaf-bench) ||
        exit 1
done
group=$(ps -o pgid= $$ | tr -d ' ')
QUIET=${QUIET:-150}
# The %CPU of every process outside this script's process group (as ch2-1d3c2-runs.sh).
others() {
    ps -A -o %cpu=,pgid=,comm= | awk -v me="$group" '$2 != me && $3 !~ /(^| |\/)ps$/ { s += $1 }
        END { printf "%d", s }'
}
i=0
for side in A B B A A B B A A B; do
    i=$((i + 1))
    dir=${!side}
    if [ "${GATE:-0}" = 1 ]; then
        while [ "$(others)" -gt "$QUIET" ]; do sleep 10; done
        echo "run $i side $side: start $(date +%T), others $(others) %, $(cut -d' ' -f1-3 /proc/loadavg)" \
            >> "$OUT/gate.txt"
    fi
    echo "[$(date +%T)] run $i side $side ($dir)"
    (
        cd "$dir" || exit 1
        export CARGO_TARGET_DIR
        CARGO_TARGET_DIR=$(target $side)
        bench() {
            tools/bench/run.sh --precision "${PRECISION:-f32,f64}" --output "$OUT/$i-$side-$1.md" \
                "${@:2}"
        }
        for part in ${PARTS:-auto dense classes rotation off}; do
            case $part in
                auto) bench auto --degree 3,6,8 --strategy auto ;;
                dense | classes | rotation) bench "$part" --degree 6 --strategy "$part" ;;
                off)
                    tools/bench/run.sh --precision f64 --degree 6 --strategy auto --kinds off \
                        --output "$OUT/$i-$side-off.md"
                    ;;
            esac || exit 1
        done
    ) > "$OUT/$i-$side.log" 2>&1 || echo "run $i failed"
    if [ "${GATE:-0}" = 1 ]; then
        echo "run $i side $side: end $(date +%T), others $(others) %, $(cut -d' ' -f1-3 /proc/loadavg)" \
            >> "$OUT/gate.txt"
    fi
done
echo "[$(date +%T)] done"
