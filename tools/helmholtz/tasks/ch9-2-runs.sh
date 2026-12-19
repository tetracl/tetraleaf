#!/bin/bash
# tools/helmholtz/tasks/ch9-2-runs.sh: the machine runs of Helmholtz CH9.2, several charge vectors per call
# (docs/helmholtz/tasks/CH9.2.md, "Machine runs"), from the repository root after
#
#     cargo build --release -p tetraleaf-validate --example helmholtz_fmm3d
#     tools/helmholtz/tasks/ch9-2-runs.sh <out-dir> <stage…>
#
# On Kathleen inside a one-node job (`run.sbatch`, the slow nodes excluded), <out-dir> outside the tree at the root's
# runs/ch9-2/<stage>: tools/kathleen/sync.sh deletes whatever exists only on Kathleen in the tree.
#
# Stages:
#   levels  CH9.2a's times: `helmholtz_fmm3d compare` of `v8-w3-100`'s case (W3 at kD = 100, complex charges, T3,
#           the library's defaults, `--settings defaults`) at EPS (default 1e-3) with 8 vectors and with one, each
#           binary of BINS (`name=path …`, default `branch=<the tree's build>`), LAUNCHES (default 3) rounds, the
#           binaries' order reversed every other round, one setting per launch, SPLIT (default 4x10) ranks × threads,
#           two evaluations each (the second read): <name>-<vectors>-<round>.md with compare's "Levels" table.
# The problem files (`<name>.bin`, `<name>-v8.bin`) and the sampled direct sums are those of CH9.1's store
# (FMM3D_STORE, default $TETRALEAF_KATHLEEN_ROOT/fmm3d/store); a missing problem is written by the first binary.
# DRY_RUN prints the launches only. Each launch writes <out-dir>/<name>.md and .err and a line in <out-dir>/runs.log.
set -u
out=$1
shift
mkdir -p "$out"
out=$(cd "$out" && pwd)
target=${CARGO_TARGET_DIR:-target}/release/examples
BINS=${BINS:-branch=$target/helmholtz_fmm3d}
EPS=${EPS:-1e-3}
LAUNCHES=${LAUNCHES:-3}
SPLIT=${SPLIT:-4x10}
FMM3D_STORE=${FMM3D_STORE:-${TETRALEAF_KATHLEEN_ROOT:-/scratch/scratch/ucahtbe/fmm}/fmm3d/store}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 \
    BLIS_NUM_THREADS=1
ranks=${SPLIT%x*} threads=${SPLIT#*x}
if [ "$(uname)" = Darwin ]; then
    export HWLOC_COMPONENTS=${HWLOC_COMPONENTS--darwin}
    mpi="mpirun --mca btl_tcp_if_include lo0 --mca oob_tcp_if_include lo0 --bind-to none --host localhost:6 --map-by slot -n $ranks"
else
    # The same number of ranks on each socket (Kathleen's two), as CH9.1's `mpi`.
    mpi="mpirun --report-bindings --map-by ppr:$((ranks / 2)):socket:PE=$threads --bind-to core -n $ranks"
fi
case_args=(--workload w3 --kd 100 --kim 0 --density random --charges complex --sources charges)

note() { echo "$(date '+%F %T') $*" | tee -a "$out/runs.log"; }

# `launch <name> <binary> <vectors>`: one compare run.
launch() {
    local n=$1 bin=$2 m=$3 prob extra=()
    prob=$FMM3D_STORE/problems/w3-kd100.bin
    if [ "$m" -gt 1 ]; then
        prob=$FMM3D_STORE/problems/w3-kd100-v$m.bin
        extra=(--vectors "$m")
    fi
    if [ -n "${DRY_RUN:-}" ]; then
        echo "$mpi $bin compare ${case_args[*]} ${extra[*]} --problem $prob --eps $EPS --evaluations 2 --threads $threads"
        return
    fi
    if [ ! -f "$prob" ]; then
        "$bin" problem "${case_args[@]}" "${extra[@]}" --out "$prob.tmp$$" > "$out/problem-$m.log" 2>&1 &&
            mv "$prob.tmp$$" "$prob"
    fi
    local start=$SECONDS
    # Word splitting of the launcher is intended.
    # shellcheck disable=SC2086
    $mpi "$bin" compare "${case_args[@]}" "${extra[@]}" --settings defaults --problem "$prob" --eps "$EPS" \
        --evaluations 2 --threads "$threads" --oracle-cache "$FMM3D_STORE/oracle" > "$out/$n.md" 2> "$out/$n.err"
    note "$n exit $? $((SECONDS - start)) s"
}

do_levels() {
    local round names=() paths=() i order
    for b in $BINS; do
        names+=("${b%%=*}") paths+=("${b#*=}")
    done
    for round in $(seq 1 "$LAUNCHES"); do
        order=$(seq 0 $((${#names[@]} - 1)))
        [ $((round % 2)) -eq 0 ] && order=$(seq $((${#names[@]} - 1)) -1 0)
        for i in $order; do
            for m in 8 1; do
                launch "${names[$i]}-$m-$round" "${paths[$i]}" "$m"
            done
        done
    done
}

for stage in "$@"; do
    case $stage in
    levels) do_levels ;;
    *) echo "ch9-2-runs.sh: unknown stage $stage (levels)" >&2 && exit 1 ;;
    esac
done
