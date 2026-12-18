#!/bin/bash
# tools/helmholtz/tasks/ch2-2b3b-runs.sh: the machine runs of Helmholtz CH2.2b3b, every table family's
# build per level in a store, cold and warm (docs/helmholtz/tasks/CH2.2b3b.md, "Machine runs"), from
# the repository root after
#
#     cargo build --release -p tetraleaf-validate --example helmholtz_accuracy
#     tools/helmholtz/tasks/ch2-2b3b-runs.sh <out-dir> <stage…>
#
# CH2.2a's runs script (tools/helmholtz/tasks/ch2-2a-runs.sh) with the families of CH2.2b2 and CH2.2b3a in
# the store: every launch runs `helmholtz_accuracy` at one rank with every core (1 x 40 on a Kathleen
# node) on W1's sphere at a fixed N (`w1:<n>`: the same points and domain at every kD, so k̂₀ doubles
# exactly with kD), a sweep of kD in octaves in one launch, ε = 10⁻⁶, gradients, §9.1's samples,
# `--levels` (the tables "RCR tables by level" and "M2L tables by level"). Each sweep runs twice, in
# two launches: with `--table-store` (one store per launch, shared by the sweep's cases in order:
# warm from the second kD on) and without (every case cold); the tables script compares the two
# launches per kD (parts, thread-seconds, MB, checksums). Times are reported, not decided on, and
# never compared within a launch (review 2026-11-24, B12). Stages:
#   smoke     W1 at 20,000 points, kD = 15, 30 under the library's defaults named
#   real      W1 at 10⁶ points, kD = KDS (default 62.5 125 250 500 1000) under the library's
#             defaults named (`--m2l auto-pw --diagonal auto --diagonal-build interpolated`, the V and
#             W/X rules of the cost model)
#   repeat    W1 at 10⁶ points, kD = 1000 twice under the defaults named: the second run's tables
#             all from the store (the same k again)
#   families  W1 at 10⁶ points, kD = FAMILY_KDS (default 62.5 125 250 500) under each named M2L of
#             FAMILIES (default dense classes batched planewave): each family's octave reuse,
#             beyond the levels the defaults give it (the launches `families-<m2l>-store|cold`)
#   capped    the `real` sweep with a store of CAP_MB (default 256) megabytes: eviction in the
#             least-recently-used order of the builds (waves, matrices, diagonal form, RCR tables);
#             with the store only (its cold launch is `real-cold`). CH2.2b3b ran it at 1024, 512
#             and 256 (one out-dir each); only 256 binds before the last kD's lookups
# TIMEOUT per launch (default 3600 s), STORE_MB (default 65536: no eviction on a Kathleen node),
# ONLY (a regular expression on the launch names), DRY_RUN (print the launches only). Each launch
# writes <out-dir>/<name>.md and .err and a line in <out-dir>/runs.log. Times are read on Kathleen's
# exclusive nodes only, never asserted; no run on the M6 without the user's go-ahead.
# `tools/helmholtz/tasks/ch2-2b3b-tables.py` makes the report's tables.
set -u
out=$1
shift
mkdir -p "$out"
out=$(cd "$out" && pwd)
target=${CARGO_TARGET_DIR:-target}/release/examples
A=$target/helmholtz_accuracy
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
STORE_MB=${STORE_MB:-65536}
KDS=${KDS:-62.5 125 250 500 1000}
FAMILY_KDS=${FAMILY_KDS:-62.5 125 250 500}
FAMILIES=${FAMILIES:-dense classes batched planewave}
CAP_MB=${CAP_MB:-256}
DEFAULTS=(--near-v cost --near-wx cost --m2l auto-pw --diagonal auto --diagonal-build interpolated)
N=1000000

# `mpi`: the launcher of one rank of every core.
mpi() {
    if [ "$(uname)" = Darwin ]; then
        echo "mpirun --mca btl_tcp_if_include lo0 --mca oob_tcp_if_include lo0 --bind-to none --host localhost:$cores --map-by slot -n 1"
    else
        echo "mpirun --report-bindings --map-by slot:PE=$cores --bind-to core -n 1"
    fi
}

# `record <name> <command…>`: one launch under the timeout, its output in <name>.md and .err.
record() {
    local n=$1
    shift
    [[ "$n" =~ ${ONLY:-.} ]] || return 0
    if [ -n "${DRY_RUN:-}" ]; then
        echo "$n: $*"
        return 0
    fi
    local start=$SECONDS
    {
        echo "# $(date '+%Y-%m-%d %H:%M:%S') $(hostname) job ${SLURM_JOB_ID:-none}"
        echo "# load: $(uptime)"
        echo "# $*"
    } > "$out/$n.err"
    timeout "$TIMEOUT" "$@" < /dev/null > "$out/$n.md" 2>> "$out/$n.err"
    local status=$?
    echo "$n: exit $status, $((SECONDS - start)) s, $(date +%T)" | tee -a "$out/runs.log"
}

# `stored <name> <megabytes> <workload> <arguments…>`: the sweep with a store of that many
# megabytes, a launch at every core.
stored() {
    local n=$1 mb=$2 w=$3
    shift 3
    # shellcheck disable=SC2046
    record "$n" $(mpi) "$A" --threads "$cores" --workload "$w" --eps 1e-6 --levels \
        --table-store "$mb" "$@"
}

# `sweep <name> <workload> <arguments…>`: the sweep with a store (<name>-store), then without
# (<name>-cold), each a launch at every core.
sweep() {
    local n=$1 w=$2
    shift 2
    stored "$n-store" "$STORE_MB" "$w" "$@"
    # shellcheck disable=SC2046
    record "$n-cold" $(mpi) "$A" --threads "$cores" --workload "$w" --eps 1e-6 --levels "$@"
}

list() {
    echo "$*" | tr ' ' ','
}

for stage in "$@"; do
    case $stage in
    smoke)
        sweep smoke w1:20000 --kd 15,30 "${DEFAULTS[@]}"
        ;;
    real)
        sweep real "w1:$N" --kd "$(list "$KDS")" "${DEFAULTS[@]}"
        ;;
    repeat)
        sweep repeat "w1:$N" --kd 1000,1000 "${DEFAULTS[@]}"
        ;;
    families)
        for m in $FAMILIES; do
            sweep "families-$m" "w1:$N" --kd "$(list "$FAMILY_KDS")" --m2l "$m"
        done
        ;;
    capped)
        stored capped "$CAP_MB" "w1:$N" --kd "$(list "$KDS")" "${DEFAULTS[@]}"
        ;;
    *)
        echo "unknown stage $stage" >&2
        exit 2
        ;;
    esac
done
