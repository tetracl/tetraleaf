#!/bin/bash
# tools/helmholtz/tasks/group-e-runs.sh: Helmholtz group E's Kathleen runs for CH2.3e, the pruned levels' zeros left out
# of the exchanges (docs/helmholtz/tasks/group-e.md, "Machine runs"), from the repository root inside a 4-node `small`
# allocation after
#
#     cargo build --release -p tetraleaf-validate --example helmholtz_accuracy
#     tools/helmholtz/tasks/group-e-runs.sh <out-dir> <stage…>
#
# <out-dir> lies outside the tree, at the root's runs/group-e/<stage> (tools/kathleen/sync.sh deletes whatever exists only
# on Kathleen in the tree). Every launch is Yukawa (`--kd 0 --kim κ`, D = 1, so κD is κ) on W3 at N (default 10⁶), real
# charges, ε = 10⁻⁶, under the library's every setting (`--settings defaults --pruning default`, so that the table
# "Pruning" prints: the levels pruned, the evaluation, the checksum and the values the exchanges send per evaluation,
# summed over the ranks), three evaluations (the row's are the last). `old` is `--exchange-zeros on` (the exchanges before
# CH2.3e, the oracle of the bits), `new` the library's default. Stages:
#   time    one setting per launch, in the order old new new old old new (three launches a side) per κD and rank count:
#           40 ranks x 1 thread on the allocation's first node and 160 x 1 on its four (RANKS, default "40 160"), κD =
#           KAPPAS (default 100 300 1000)
#   bits    the checksums at 1 rank x 40 threads and 80 ranks x 1 (two nodes), old and new, per κD (with time's 40 and 160:
#           1-160 ranks)
# TIMEOUT per launch (default 1800 s), ONLY (a regular expression on the launch names), DRY_RUN (print the launches only).
# Each launch writes <out-dir>/<name>.md and .err and a line in <out-dir>/runs.log. Times are read on Kathleen's exclusive
# nodes only, never asserted; no run on the M6. tools/helmholtz/tasks/group-e-tables.py makes the report's tables.
set -u
out=$1
shift
mkdir -p "$out"
out=$(cd "$out" && pwd)
target=${CARGO_TARGET_DIR:-target}/release/examples
B=$target/helmholtz_accuracy
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 \
    BLIS_NUM_THREADS=1
TIMEOUT=${TIMEOUT:-1800}
KAPPAS=${KAPPAS:-100 300 1000}
RANKS=${RANKS:-40 160}
N=${N:-1000000}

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
        echo "# $(date '+%Y-%m-%d %H:%M:%S') $(hostname) job ${SLURM_JOB_ID:-none} nodes ${SLURM_JOB_NODELIST:-none}"
        echo "# load: $(uptime)"
        echo "# $*"
    } > "$out/$n.err"
    timeout "$TIMEOUT" "$@" < /dev/null > "$out/$n.md" 2>> "$out/$n.err"
    local status=$?
    echo "$n: exit $status, $((SECONDS - start)) s, $(date +%T)" | tee -a "$out/runs.log"
}

# `yukawa <name> <ranks> <threads> <κ> <old|new>`: one launch; ranks fill the allocation's nodes in order, 40 a node.
yukawa() {
    local n=$1 r=$2 t=$3 kappa=$4 side=$5
    local zeros=off
    [ "$side" = old ] && zeros=on
    record "$n" mpirun --report-bindings --map-by "slot:PE=$t" --bind-to core -n "$r" "$B" --settings defaults \
        --pruning default --workload "w3:$N" --kd 0 --kim "$kappa" --eps 1e-6 --charges real --threads "$t" \
        --evaluations 3 --exchange-zeros "$zeros"
}

for stage in "$@"; do
    case $stage in
    time)
        for r in $RANKS; do
            for kappa in $KAPPAS; do
                i=0
                for side in old new new old old new; do
                    i=$((i + 1))
                    yukawa "time-$r-$kappa-$i-$side" "$r" 1 "$kappa" "$side"
                done
            done
        done
        ;;
    bits)
        for kappa in $KAPPAS; do
            for side in old new; do
                yukawa "bits-1-$kappa-$side" 1 40 "$kappa" "$side"
                yukawa "bits-80-$kappa-$side" 80 1 "$kappa" "$side"
            done
        done
        ;;
    *)
        echo "group-e-runs.sh: unknown stage $stage" >&2
        exit 2
        ;;
    esac
done
