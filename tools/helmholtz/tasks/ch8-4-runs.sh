#!/bin/bash
# tools/helmholtz/tasks/ch8-4-runs.sh: the runs of Helmholtz CH8.4 (docs/helmholtz/tasks/CH8.4.md, "Machine runs"), from the
# repository root after building `helmholtz_accuracy` in release at two commits of the branch:
#
#     BIN_A=<before the assignment> BIN_B=<with it> tools/helmholtz/tasks/ch8-4-runs.sh <out-dir> <stage…>
#
# Every launch runs one sweep of kD in octaves on W1's sphere at a fixed N (`w1:<N>`: the same points and domain at
# every kD, so level l + 1 at 2k is level l at k) at RANKS ranks of one thread, ε = 10⁻⁶, `--levels` (the tables "RCR
# tables by level" and "M2L tables by level", with the parts summed over the ranks), the library's every setting
# (`--settings defaults`) with the tables named. One store per launch, shared by its kDs in order (warm from the second
# kD on). One setting per launch:
#   rank-store   `--node-tables rank --diagonal-budget max --table-store STORE_MB` (binary A): per rank at the
#                levels of per node (the per-rank signature budget sends kD = 1000's levels 2–3 to RCR, CH8.0c3 §4)
#   rank-cold    the same without a store
#   node-store-a `--node-tables node --table-store STORE_MB`, binary A: the owners of the units alone
#   node-store-b the same, binary B: a unit some rank's store holds to that rank (CH8.4)
#   node-cold    `--node-tables node`, no store (binary B; without a store B assigns as A)
# Stages:
#   smoke        every setting once at W1 at 20,000 points, kD = 15, 30, 60 (correctness, any machine)
#   timed        PASSES (default 3) passes over the five settings, each pass in the order of the one before reversed
#                (A B B A over the settings), the launches <setting>.<pass>
# RANKS (default 40; 4 on macOS), N (default 7957747, W1's at kD = 1000), KDS (default 250,500,1000), STORE_MB
# (default 65536: no eviction), TIMEOUT per launch (default 3600 s), DRY_RUN (print the launches only). Each launch
# writes <out-dir>/<launch>.md and .err and a line in <out-dir>/runs.log. Times are read on Kathleen's exclusive nodes
# only, never on the M6. `tools/helmholtz/tasks/ch8-4-tables.py <out-dir>` makes the report's tables.
set -u
out=$1
shift
mkdir -p "$out"
out=$(cd "$out" && pwd)
if [ "$(uname)" = Darwin ]; then
    export HWLOC_COMPONENTS=${HWLOC_COMPONENTS--darwin}
    RANKS=${RANKS:-4}
    launch=(mpirun --mca btl_tcp_if_include lo0 --mca oob_tcp_if_include lo0 --bind-to none
        --host "localhost:$RANKS" --map-by slot -n "$RANKS")
    # Open MPI 5's launcher can splice a stderr line into a stdout table (CH5.3): the ranks write their
    # stderr to the .err file themselves.
    # shellcheck disable=SC2016 # expanded by the rank's shell
    launch+=(-x ERR_FILE sh -c 'exec "$@" 2>> "$ERR_FILE"' sh)
else
    RANKS=${RANKS:-40}
    # GNU nproc honours OMP_NUM_THREADS: count the cores without it.
    cores=$(env -u OMP_NUM_THREADS nproc)
    launch=(mpirun --report-bindings --map-by "slot:PE=$((cores / RANKS))" --bind-to core -n "$RANKS")
fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 \
    BLIS_NUM_THREADS=1
TIMEOUT=${TIMEOUT:-3600}
N=${N:-7957747}
KDS=${KDS:-250,500,1000}
STORE_MB=${STORE_MB:-65536}
PASSES=${PASSES:-3}
SETTINGS=(rank-store rank-cold node-store-a node-store-b node-cold)

# `record <launch> <binary> <arguments…>`: one launch under the timeout.
record() {
    local n=$1 bin=$2
    shift 2
    local command=("${launch[@]}" "$bin" --threads 1 "$@")
    if [ -n "${DRY_RUN:-}" ]; then
        echo "$n: ${command[*]}"
        return 0
    fi
    export ERR_FILE=$out/$n.err
    {
        echo "# $(date '+%Y-%m-%d %H:%M:%S') $(hostname) job ${SLURM_JOB_ID:-none}"
        echo "# load: $(uptime)"
        echo "# ${command[*]}"
    } > "$ERR_FILE"
    local start=$SECONDS
    timeout "$TIMEOUT" "${command[@]}" < /dev/null > "$out/$n.md" 2>> "$ERR_FILE"
    local status=$?
    echo "$n: exit $status, $((SECONDS - start)) s, $(date +%T)" | tee -a "$out/runs.log"
}

# `setting <launch> <setting> <workload> <kds>`: one launch of the setting.
setting() {
    local n=$1 s=$2 w=$3 kds=$4
    local common=(--workload "$w" --kd "$kds" --eps 1e-6 --levels --settings defaults)
    case $s in
        rank-store) record "$n" "$BIN_A" "${common[@]}" --node-tables rank --diagonal-budget max \
            --table-store "$STORE_MB" ;;
        rank-cold) record "$n" "$BIN_A" "${common[@]}" --node-tables rank --diagonal-budget max ;;
        node-store-a) record "$n" "$BIN_A" "${common[@]}" --node-tables node --table-store "$STORE_MB" ;;
        node-store-b) record "$n" "$BIN_B" "${common[@]}" --node-tables node --table-store "$STORE_MB" ;;
        node-cold) record "$n" "$BIN_B" "${common[@]}" --node-tables node ;;
    esac
}

: "${BIN_A:?BIN_A names the binary before the assignment}" "${BIN_B:?BIN_B names the binary with it}"
for stage in "$@"; do
    case $stage in
        smoke)
            for s in "${SETTINGS[@]}"; do
                setting "smoke-$s" "$s" w1:20000 15,30,60
            done
            ;;
        timed)
            order=("${SETTINGS[@]}")
            for pass in $(seq 1 "$PASSES"); do
                for s in "${order[@]}"; do
                    setting "$s.$pass" "$s" "w1:$N" "$KDS"
                done
                # The next pass in the reverse order.
                reversed=()
                for ((i = ${#order[@]} - 1; i >= 0; i--)); do
                    reversed+=("${order[$i]}")
                done
                order=("${reversed[@]}")
            done
            ;;
        *)
            echo "unknown stage $stage" >&2
            exit 2
            ;;
    esac
done
