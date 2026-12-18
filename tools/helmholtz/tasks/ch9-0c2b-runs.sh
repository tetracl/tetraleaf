#!/bin/bash
# tools/helmholtz/tasks/ch9-0c2b-runs.sh: the machine runs of Helmholtz CH9.0c2b (docs/helmholtz/tasks/CH9.0c2b.md), the
# dipoles' prices, from the repository root after `cargo build --release -p tetraleaf-validate --example
# helmholtz_accuracy`:
#
#     tools/helmholtz/tasks/ch9-0c2b-runs.sh <out-dir> <stage…>
#
# Every launch is `helmholtz_accuracy` at ε 10⁻⁶ under the library's defaults (DEFAULTS: every setting the harness
# would otherwise name its own, as tools/helmholtz/tasks/ch8-6-runs.sh), `--work --levels --evaluations 3`, one rank per core
# (RANKS, default 40 under Slurm, 72 elsewhere), EXTRA appended (for example `--p2p avx2`, AVX2's class), into
# <out-dir>/<stage>/<case>-<A|B>.<n>.md and .err. Each case runs A B B A A B, one setting per launch. Timed: never on the
# development Mac.
# Stages:
#   ratios  A = `--sources charges`, B = `--sources dipoles`: the same tree and near pairs (the prices before this task
#           ignore the source type), so the work table's seconds give the dipole-to-charge ratio per level and kind
#   ab      the dipole cases, A = `--dipole-prices measured` (the new default), B = `--dipole-prices charges`
#   kernel  (Helmholtz CH9.0c3) the dipole cases under the defaults, A = this branch's binary (BIN, the batched dipole
#           P2M and P2L), B = REFERENCE (`main`'s `helmholtz_accuracy` at the merge base, the reference per point)
# Cases (CASES, default all):
#   w1k100 w1k500  W1 at kD 100, 500, complex charges and moments
#   w3k100 w3k500  W3 (w3:1000000) at kD 100, 500, complex charges and moments
#   y10 y100       Yukawa on w1:1000000 at κD 10, 100, real charges and moments
# GATE=1 (the quiet gate of ch8-6-runs.sh, for a shared machine such as locust), TIMEOUT (per launch, default 3600 s) and
# DRY_RUN (print the launches) pass through. `tools/helmholtz/tasks/ch9-0c2b-tables.py` reads the outputs.
set -u
out=$1
shift
mkdir -p "$out"
out=$(cd "$out" && pwd)
bin=${BIN:-${CARGO_TARGET_DIR:-target}/release/examples/helmholtz_accuracy}
if [ "$(uname)" = Darwin ] && [ -z "${DRY_RUN:-}" ]; then
    echo "the stages are timed: never on the development Mac (root CLAUDE.md)" >&2
    exit 2
fi
if [ -n "${SLURM_JOB_ID:-}" ]; then
    ranks=${RANKS:-40}
    sockets=$(lscpu 2> /dev/null | awk -F: '/^Socket\(s\)/ { gsub(/ /, "", $2); print $2 }')
    sockets=${sockets:-2}
    launch=(mpirun -n "$ranks" --map-by "ppr:$((ranks / sockets)):socket:PE=1" --bind-to core)
else
    ranks=${RANKS:-72}
    launch=(mpirun -n "$ranks" --map-by "slot:PE=1" --bind-to core)
fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 \
    BLIS_NUM_THREADS=1
TIMEOUT=${TIMEOUT:-3600}
QUIET=${QUIET:-150}
gate=false
[ "${GATE:-0}" = 1 ] && gate=true
DEFAULTS=(--m2l auto-pw --diagonal auto --near-v cost --near-wx cost --diagonal-build interpolated --pruning default
    --node-tables auto)
# shellcheck disable=SC2206 # EXTRA is words
extra=(${EXTRA:-})

# The CPU percentage of every process outside this script's process group, but ps itself, this user's FMM examples
# and Open MPI 5's launcher daemons (ch8-6-runs.sh's `others`).
group=$(ps -o pgid= -p $$ | tr -d ' ')
others() {
    ps -A -o %cpu=,pgid=,user=,comm= | awk -v me="$group" -v user="$(id -un)" \
        '$2 != me && $4 !~ /(^| |\/)ps$/ &&
         !($3 == user && $4 ~ /^(helmholtz_|prterun|prted)/) { s += $1 } END { printf "%d", s }'
}

case " $* " in
*" kernel "*)
    reference=${REFERENCE:?the stage kernel needs REFERENCE, main\'s helmholtz_accuracy}
    [ -x "$reference" ] || [ -n "${DRY_RUN:-}" ] || { echo "REFERENCE $reference is not executable" >&2; exit 2; }
    ;;
esac
if [ -z "${DRY_RUN:-}" ]; then
    {
        echo "# $(date '+%Y-%m-%d %H:%M:%S') $(hostname) job ${SLURM_JOB_ID:-none} nodes ${SLURM_JOB_NODELIST:-$(hostname)} ranks $ranks extra '${EXTRA:-}'"
        echo "# binary: $bin ($(git describe --always --dirty 2> /dev/null || head -n 1 .source-revision 2> /dev/null)); reference ${REFERENCE:-none} ($(head -n 1 "$(dirname "${REFERENCE:-.}")/../../../.source-revision" 2> /dev/null || echo unknown))"
        uname -r
        uptime
    } >> "$out/env.txt"
fi

# `record <stage> <name> <arguments…>`: one launch, numbered by the earlier launches of <name> in <out-dir>/<stage>.
record() {
    local stage=$1 name=$2 n=1
    shift 2
    mkdir -p "$out/$stage"
    while [ -e "$out/$stage/$name.$n.md" ]; do n=$((n + 1)); done
    local command=("${launch[@]}" "${binary:-$bin}" --threads 1 "$@" ${extra[@]+"${extra[@]}"})
    if [ -n "${DRY_RUN:-}" ]; then
        echo "$stage/$name.$n: ${command[*]}"
        return 0
    fi
    if $gate; then
        while [ "$(others)" -gt "$QUIET" ]; do sleep 10; done
    fi
    {
        echo "# $(date '+%Y-%m-%d %H:%M:%S') $(hostname) job ${SLURM_JOB_ID:-none}"
        echo "# load: $(uptime)"
        echo "# ${command[*]}"
    } > "$out/$stage/$name.$n.err"
    timeout "$TIMEOUT" "${command[@]}" < /dev/null > "$out/$stage/$name.$n.md" 2>> "$out/$stage/$name.$n.err"
    echo "$stage/$name.$n: exit $?" | tee -a "$out/runs.log"
}

problem() {
    case $1 in
    w1k100) echo --workload w1 --kd 100 --charges complex --moments random ;;
    w1k500) echo --workload w1 --kd 500 --charges complex --moments random ;;
    w3k100) echo --workload w3:1000000 --kd 100 --charges complex --moments random ;;
    w3k500) echo --workload w3:1000000 --kd 500 --charges complex --moments random ;;
    y10) echo --workload w1:1000000 --kd 0 --kim 10 --charges real --moments random ;;
    y100) echo --workload w1:1000000 --kd 0 --kim 100 --charges real --moments random ;;
    *)
        echo "unknown case $1" >&2
        exit 2
        ;;
    esac
}

common=(--eps 1e-6 --work --levels --evaluations 3 "${DEFAULTS[@]}" --global-assignment assigned --work-cut off
    --top-bytes default)
for stage in "$@"; do
    echo "=== $(date '+%Y-%m-%d %H:%M:%S') stage $stage (ranks $ranks, extra '${EXTRA:-}')" | tee -a "$out/runs.log"
    for c in ${CASES:-w1k100 w1k500 w3k100 w3k500 y10 y100}; do
        # shellcheck disable=SC2207 # the problem's words
        args=($(problem "$c"))
        for setting in A B B A A B; do
            binary=$bin
            case $stage in
            ratios)
                if [ "$setting" = A ]; then s=(--sources charges); else s=(--sources dipoles); fi
                ;;
            ab)
                if [ "$setting" = A ]; then
                    s=(--sources dipoles --dipole-prices measured)
                else
                    s=(--sources dipoles --dipole-prices charges)
                fi
                ;;
            kernel)
                s=(--sources dipoles)
                [ "$setting" = B ] && binary=${REFERENCE:?REFERENCE names main\'s binary}
                ;;
            *)
                echo "unknown stage $stage (ratios, ab, kernel)" >&2
                exit 2
                ;;
            esac
            record "$stage" "$c-$setting" "${args[@]}" "${common[@]}" "${s[@]}"
        done
    done
done
