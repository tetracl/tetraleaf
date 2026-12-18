#!/bin/bash
# tools/helmholtz/tasks/ch2-1d3c1-runs.sh: the machine runs of Helmholtz CH2.1d3c1, Yukawa's near-rule
# constants (docs/helmholtz/tasks/CH2.1d3c1.md, "Machine runs"), from the repository root after
#
#     cargo build --release -p tetraleaf-validate --example helmholtz_accuracy --example helmholtz_boxes
#     tools/helmholtz/tasks/ch2-1d3c1-runs.sh <out-dir> <stage…>
#
# On Kathleen <out-dir> lies outside the tree, at the root's runs/ch2-1d3c1/<stage>
# (/scratch/scratch/ucahtbe/fmm/runs/…): tools/kathleen/sync.sh deletes whatever exists only on Kathleen
# in the tree. On locust likewise outside the synced tree.
#
# Every FMM launch runs one rank, Yukawa as `--kd 0 --kim κ` (D = 1, so κD is κ), real charges, §9.1's
# samples, the library's degrees and pruning (`--pruning default`); every time a decision reads comes
# from a launch of one setting (Kathleen runs a setting 1.09–1.20× slower the second time in a launch:
# CH4.3b2c §6), in the order A B B A over the settings (`-a` forward, `-b` reversed).
# `tools/helmholtz/tasks/ch2-1d3c1-tables.py` fits the constants and makes the report's tables. Stages:
#   calibrate   CAL_TREES (default W1, W3 and W4's four distributions at 10⁵, each at the library's leaf
#               size and at 64 points) at κD = CAL_KAPPAS (default 1 10 100) and ε = CAL_EPS (default
#               1e-3 1e-6 1e-8), the W and X rule off, each setting of CAL_SETTINGS (`<m2l>:<near-v>`,
#               default Rotation and fused Batched with the V rule off and every V pair between leaves
#               converted) in a launch of its own, and at ε = 1e-6 and 1e-8 the waves (`planewave:off`,
#               `planewave:inf`) too; `--levels --evaluations 2`, one rank × THREADS (default every core)
#   potential   the P2P's share without gradients: W4's cube and Plummer sphere at 10⁵, κD = 1 and 10,
#               ε = 1e-6, `rotation:off` and `rotation:inf` with `--no-gradients`, ABBA
#   accuracy    CH2.1b's 114 cases under `--m2l auto-pw` with the near rules off and on
#               (`--near-v off,cost --near-wx off,cost`; errors only, one launch per (workload, κD) with
#               ε = 10⁻³, 10⁻⁶, 10⁻⁸; W3 at 10⁶ at 10⁻⁶ one launch per κD), `--levels`
#   time        the 114 cases under `auto-pw` with the near rules of the cost model, `--near-costs machine`
#               (Yukawa's constants, the library's) against `complex` (the complex path's), one setting and
#               ε per launch, A B B A, `--evaluations 2`
#   large       the same on LARGE_TREES (default W1, W3, W4's cube and clusters at 10⁶) at κD = LARGE_KAPPAS
#               (default 1 10 100) and ε = LARGE_EPS (default 1e-3 1e-6 1e-8)
#   worst       `helmholtz_boxes --m2l defaults` on WORST_TREES (default W1 at 10⁵ with 16 points per leaf,
#               W2 at n = 10⁵ with the cap at 10× and 100×), κD = WORST_KAPPAS (default 3 30 100 300 1000),
#               the constant density, ε = WORST_EPS (default D1's six): errors and the box measure under
#               the defaults (Yukawa's near-rule constants)
# TIMEOUT per launch (default 3600 s), ONLY (a regular expression on the launch names), DRY_RUN (print the
# launches only), GATE=1 (wait for a quiet machine before each launch and repeat a contended one, as
# CH4.0's gate; QUIET, DURING and RETRIES in % of a core, default 150, 200, 2). Each launch writes
# <out-dir>/<name>.md and .err and a line in <out-dir>/runs.log. No run on the M6 without the user's
# go-ahead.
set -u
out=$1
shift
mkdir -p "$out"
out=$(cd "$out" && pwd)
target=${CARGO_TARGET_DIR:-target}/release/examples
B=$target/helmholtz_accuracy
X=$target/helmholtz_boxes
if [ "$(uname)" = Darwin ]; then
    export HWLOC_COMPONENTS=${HWLOC_COMPONENTS--darwin}
    cores=$(sysctl -n hw.perflevel0.physicalcpu 2> /dev/null || echo 6)
else
    # GNU nproc honours OMP_NUM_THREADS: count the cores without it.
    cores=$(env -u OMP_NUM_THREADS nproc)
fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 \
    BLIS_NUM_THREADS=1
TIMEOUT=${TIMEOUT:-3600}
THREADS=${THREADS:-$cores}
N=100000
W4S="cube sphere plummer clusters"
TREES="w1:$N w3:$N $(for d in $W4S; do echo "w4-$d:$N"; done)"
CAL_TREES=${CAL_TREES:-$(for t in $TREES; do echo "$t $t@64"; done)}
CAL_KAPPAS=${CAL_KAPPAS:-1 10 100}
CAL_EPS=${CAL_EPS:-1e-3 1e-6 1e-8}
CAL_SETTINGS=${CAL_SETTINGS:-rotation:off rotation:inf batched-fused:off batched-fused:inf}
WAVE_SETTINGS=${WAVE_SETTINGS:-planewave:off planewave:inf}
LARGE_TREES=${LARGE_TREES:-w1:1000000 w3:1000000 w4-cube:1000000 w4-clusters:1000000}
LARGE_KAPPAS=${LARGE_KAPPAS:-1 10 100}
LARGE_EPS=${LARGE_EPS:-1e-3 1e-6 1e-8}
KAPPAS=${KAPPAS:-0.01 0.1 1 10 100 1000}
WORST_TREES=${WORST_TREES:-w1:$N@16 w2:${N}x10 w2:${N}x100}
WORST_KAPPAS=${WORST_KAPPAS:-3 30 100 300 1000}
WORST_EPS=${WORST_EPS:-1e-3,1e-4,1e-5,1e-6,1e-7,1e-8}
COMMON=(--pruning default --charges real --kd 0)
QUIET=${QUIET:-150}
DURING=${DURING:-200}
RETRIES=${RETRIES:-2}
gate=false
[ "${GATE:-0}" = 1 ] && gate=true

# `mpi <ranks>`: the launcher of r ranks of cores/r threads each.
mpi() {
    local r=$1
    if [ "$(uname)" = Darwin ]; then
        echo "mpirun --mca btl_tcp_if_include lo0 --mca oob_tcp_if_include lo0 --bind-to none --host localhost:$cores --map-by slot -n $r"
    else
        echo "mpirun --report-bindings --map-by slot:PE=$((cores / r)) --bind-to core -n $r"
    fi
}

# The CPU percentage of every process but ps itself outside this script's process group and the
# launch's (`others <pid>`).
group=$(ps -o pgid= -p $$ | tr -d ' ')
others() {
    ps -A -o %cpu=,pgid=,comm= | awk -v me="$group" -v launch="${1:-0}" \
        '$2 != me && $2 != launch && $3 !~ /(^| |\/)ps$/ { s += $1 } END { printf "%d", s }'
}

# `record <name> <command…>`: one launch under the timeout (and the gate), its output in <name>.md
# and .err.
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
            while [ "$(others)" -gt "$QUIET" ]; do sleep 10; done
        fi
        local start=$SECONDS before
        before=$($gate && others || echo -)
        {
            echo "# $(date '+%Y-%m-%d %H:%M:%S') $(hostname) job ${SLURM_JOB_ID:-none}"
            echo "# load: $(uptime)"
            echo "# $*"
        } > "$out/$n.err"
        timeout "$TIMEOUT" "$@" < /dev/null > "$out/$n.md" 2>> "$out/$n.err" &
        local pid=$! peak=0
        if $gate; then
            while kill -0 "$pid" 2> /dev/null; do
                sleep 5
                local now
                now=$(others "$pid")
                [ "$now" -gt "$peak" ] && peak=$now
            done
        fi
        wait "$pid"
        local status=$?
        echo "$n: exit $status, $((SECONDS - start)) s, others ${before}% before, ${peak}% peak" \
            "during, $(date +%T)" | tee -a "$out/runs.log"
        if $gate && [ "$peak" -gt "$DURING" ] && [ "$attempt" -lt "$RETRIES" ]; then
            attempt=$((attempt + 1))
            echo "$n: contended, repeat $attempt" | tee -a "$out/runs.log"
            continue
        fi
        return
    done
}

# `tree_args <tree>`: the workload and, if named, the leaf size of `<workload>[@<leaf>]`.
tree_args() {
    local w=${1%@*}
    if [ "$w" = "$1" ]; then
        echo "--workload $w"
    else
        echo "--workload $w --leaf-size ${1#*@}"
    fi
}

# `tag <tree>`: a launch name's part for a tree (`w2:100000x100@16` → `w2-100000x100-n16`).
tag() {
    echo "$1" | sed -e 's/:/-/' -e 's/@/-n/'
}

# `reversed <words…>`: the words in reverse order.
reversed() {
    local r=""
    for w in "$@"; do r="$w $r"; done
    echo "$r"
}

# `setting_args <m2l>:<near-v>`: the M2L and the V rule of a calibration setting.
setting_args() {
    echo "--m2l ${1%:*} --near-v ${1#*:}"
}

# `per_setting <prefix> <trees> <kappas> <eps> <settings> <arguments…>`: one launch per (tree, κ, ε,
# setting), the settings forward (`-a`) then reversed (`-b`) per case; a setting is `<m2l>:<near-v>`
# (`calibrate`) or a `--near-costs` value (`time`, `large`), told apart by its colon.
per_setting() {
    local prefix=$1 trees=$2 kappas=$3 eps=$4 settings=$5
    shift 5
    local backward
    # shellcheck disable=SC2086
    backward=$(reversed $settings)
    for t in $trees; do
        for kappa in $kappas; do
            for e in $eps; do
                for o in a b; do
                    local list=$settings
                    [ "$o" = b ] && list=$backward
                    for s in $list; do
                        local args
                        if [[ "$s" == *:* ]]; then
                            args=$(setting_args "$s")
                        else
                            args="--near-costs $s"
                        fi
                        # shellcheck disable=SC2046,SC2086
                        record "$prefix-$(tag "$t")-$kappa-$e-$(echo "$s" | tr ':' '-')-$o" $(mpi 1) \
                            "$B" "${COMMON[@]}" $(tree_args "$t") --kim "$kappa" --eps "$e" $args \
                            "$@" --levels --evaluations 2 --threads "$THREADS"
                    done
                done
            done
        done
    done
}

for stage in "$@"; do
    case $stage in
    calibrate)
        for e in $CAL_EPS; do
            settings=$CAL_SETTINGS
            [ "$e" != 1e-3 ] && settings="$settings $WAVE_SETTINGS"
            per_setting cal "$CAL_TREES" "$CAL_KAPPAS" "$e" "$settings" --near-wx off
        done
        ;;
    potential)
        per_setting pot "w4-cube:$N w4-plummer:$N" "1 10" 1e-6 "rotation:off rotation:inf" \
            --near-wx off --no-gradients
        ;;
    accuracy)
        for kappa in $KAPPAS; do
            for w in $TREES; do
                # shellcheck disable=SC2046
                record "acc-$(tag "$w")-$kappa" $(mpi 1) "$B" "${COMMON[@]}" --workload "$w" \
                    --kim "$kappa" --eps 1e-3,1e-6,1e-8 --m2l auto-pw --near-v off,cost \
                    --near-wx off,cost --levels --threads "$THREADS"
            done
        done
        for kappa in $KAPPAS; do
            # shellcheck disable=SC2046
            record "acc-w3-1000000-$kappa" $(mpi 1) "$B" "${COMMON[@]}" --workload w3:1000000 \
                --kim "$kappa" --eps 1e-6 --m2l auto-pw --near-v off,cost --near-wx off,cost \
                --levels --threads "$THREADS"
        done
        ;;
    time)
        per_setting time "$TREES" "$KAPPAS" "1e-3 1e-6 1e-8" "machine complex" --m2l auto-pw \
            --near-v cost --near-wx cost
        per_setting time w3:1000000 "$KAPPAS" 1e-6 "machine complex" --m2l auto-pw --near-v cost \
            --near-wx cost
        ;;
    large)
        per_setting large "$LARGE_TREES" "$LARGE_KAPPAS" "$LARGE_EPS" "machine complex" \
            --m2l auto-pw --near-v cost --near-wx cost
        ;;
    worst)
        for t in $WORST_TREES; do
            for kappa in $WORST_KAPPAS; do
                # shellcheck disable=SC2046
                record "worst-$(tag "$t")-$kappa" $(mpi 1) "$X" $(tree_args "$t") --kd 0 \
                    --kim "$kappa" --eps "$WORST_EPS" --density constant --charges real \
                    --m2l defaults --pruning default --threads "$THREADS"
            done
        done
        ;;
    *)
        echo "ch2-1d3c1-runs.sh: unknown stage $stage" >&2
        exit 2
        ;;
    esac
done
