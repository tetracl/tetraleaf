#!/bin/bash
# Stage `after` is a record since Helmholtz CHA.5b removed `--v-after-plan taken|all`: it runs on commit
# 6e0b1144 or earlier; the other stages run on any later commit.
#
# tools/helmholtz/tasks/cha-7a2-runs.sh: the checksum runs of Helmholtz CHA.7a2 (docs/helmholtz/tasks/CHA.7a2.md,
# "Tests that prove it"), from the repository root after building `helmholtz_accuracy` in release on
# `main` and on the branch (each into its own target directory):
#
#     tools/helmholtz/tasks/cha-7a2-runs.sh <binary> <out-dir> <ranks> <threads> <stage…>
#
# Every stage runs `helmholtz_accuracy` (the binary named) in one launch at <ranks> ranks with
# `--threads <threads>` (a list: `1,2`), writing <out-dir>/<stage>.r<ranks>.md and .err. The same
# launches on `main`'s binary and the branch's give the same tables but for the times and memory,
# which `tools/helmholtz/tasks/cha-7a2-compare.py` checks. Not a timing run. Stages:
#   real      W1 at kD 30, 100 (and 300 in `real300`), ε 10⁻³, 10⁻⁶, 10⁻⁸, under the library's
#             defaults named (DEFAULTS, as tools/helmholtz/tasks/ch2-2b3b-runs.sh names them, with the
#             pruning; `PerBox` raises levels at 10⁻⁸)
#   real300   the same at kD 300
#   rules     W1 at kD 30, 100, ε 10⁻³, 10⁻⁶, 10⁻⁸, `--m2l rotation,auto` with the V, W/X and
#             empty-box rules each off and on
#   after     W1 at kD 100, 300 under the defaults, ε 10⁻⁶, 10⁻⁸, with `--v-after-plan off,taken,all`
#             and `--v-raised pair,box` (the second plan after the plan)
#   yukawa    Yukawa (Re kD 0) at κD 30, 100, 300 on `w1:100000`, real charges, ε 10⁻³, 10⁻⁶, 10⁻⁸,
#             the defaults with `--yukawa-v before,chosen` (Chosen's second plan) and the pruning
#             off and on
#   complex   complex k on `w1:100000`: kD 100 with Im kD 10, 100, and kD 300 with Im kD 30, the
#             defaults with the pruning off and on, ε 10⁻³, 10⁻⁶, 10⁻⁸
#   trees     W2 (`w2:20000`, constant density) and W3 (`w3:20000`) at kD 100, 300 under the defaults,
#             ε 10⁻³, 10⁻⁶
# TIMEOUT per launch (default 3600 s), DRY_RUN (print the launches only).
set -u
bin=$1
out=$2
ranks=$3
threads=$4
shift 4
mkdir -p "$out"
out=$(cd "$out" && pwd)
if [ "$(uname)" = Darwin ]; then
    export HWLOC_COMPONENTS=${HWLOC_COMPONENTS--darwin}
    cores=$(sysctl -n hw.perflevel0.physicalcpu 2> /dev/null || echo 6)
    launch=(mpirun --mca btl_tcp_if_include lo0 --mca oob_tcp_if_include lo0 --bind-to none
        --host "localhost:$cores" --map-by slot -n "$ranks")
    # Open MPI 5's launcher can splice a stderr line into a stdout table (the oracle's lines; CH5.3):
    # one rank runs as a singleton, and several write their stderr to the .err file themselves, so
    # that the launcher forwards stdout alone.
    if [ "$ranks" = 1 ]; then
        launch=()
    else
        # shellcheck disable=SC2016 # expanded by the rank's shell
        launch+=(-x ERR_FILE sh -c 'exec "$@" 2>> "$ERR_FILE"' sh)
    fi
else
    # GNU nproc honours OMP_NUM_THREADS: count the cores without it.
    cores=$(env -u OMP_NUM_THREADS nproc)
    launch=(mpirun --map-by "slot:PE=$((cores / ranks))" --bind-to core -n "$ranks")
fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 \
    BLIS_NUM_THREADS=1
TIMEOUT=${TIMEOUT:-3600}
DEFAULTS=(--near-v cost --near-wx cost --m2l auto-pw --diagonal auto --diagonal-build interpolated)
EPS=(--eps "1e-3,1e-6,1e-8")

# `record <stage> <arguments…>`: one launch of the binary under the timeout.
record() {
    local n=$1
    shift
    local command=(${launch[@]+"${launch[@]}"} "$bin" --threads "$threads" "$@")
    if [ -n "${DRY_RUN:-}" ]; then
        echo "$n.r$ranks: ${command[*]}"
        return 0
    fi
    export ERR_FILE=$out/$n.r$ranks.err
    {
        echo "# $(date '+%Y-%m-%d %H:%M:%S') $(hostname) job ${SLURM_JOB_ID:-none}"
        echo "# ${command[*]}"
    } > "$out/$n.r$ranks.err"
    timeout "$TIMEOUT" "${command[@]}" < /dev/null > "$out/$n.r$ranks.md" 2>> "$out/$n.r$ranks.err"
    echo "$n.r$ranks: exit $?" | tee -a "$out/runs.log"
}

for stage in "$@"; do
    case $stage in
        real) record real --kd 30,100 "${EPS[@]}" "${DEFAULTS[@]}" --pruning default ;;
        real300) record real300 --kd 300 "${EPS[@]}" "${DEFAULTS[@]}" --pruning default ;;
        rules)
            record rules --kd 30,100 "${EPS[@]}" --m2l rotation,auto --near-v off,cost \
                --near-wx off,cost --empty-boxes off,on
            ;;
        after)
            record after --kd 100,300 --eps 1e-6,1e-8 "${DEFAULTS[@]}" --pruning default \
                --v-after-plan off,taken,all --v-raised pair,box
            ;;
        yukawa)
            record yukawa --workload w1:100000 --kd 0 --kim 30,100,300 --charges real "${EPS[@]}" \
                "${DEFAULTS[@]}" --yukawa-v before,chosen --pruning off,default
            ;;
        complex)
            record complex --workload w1:100000 --kd 100 --kim 10,100 "${EPS[@]}" "${DEFAULTS[@]}" \
                --pruning off,default
            record complex300 --workload w1:100000 --kd 300 --kim 30 "${EPS[@]}" "${DEFAULTS[@]}" \
                --pruning off,default
            ;;
        trees)
            record w2 --workload w2:20000 --density constant --kd 100,300 --eps 1e-3,1e-6 \
                "${DEFAULTS[@]}" --pruning default
            record w3 --workload w3:20000 --kd 100,300 --eps 1e-3,1e-6 "${DEFAULTS[@]}" \
                --pruning default
            ;;
        *)
            echo "unknown stage $stage" >&2
            exit 2
            ;;
    esac
done
