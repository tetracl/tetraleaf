#!/bin/bash
# tools/helmholtz/tasks/group-g-runs.sh: the machine runs of Helmholtz group G (docs/helmholtz/tasks/group-g.md,
# "Machine runs"), from the branch's tree at the repository root:
#
#     tools/helmholtz/tasks/group-g-runs.sh <out-dir> <stage…>
#
# Stages:
#   map         CHA.14: tetraleaf-octree's example neighbour_map_cost (Octree::new and the neighbour map's first build,
#               time and heap) on the cube and the Plummer sphere, leaf size 64, three builds a launch: N = 10^6 at 1
#               and C ranks (C the cores of one node), and N = 10^8 at MAP_LARGE_RANKS ranks (default 2 C, two nodes
#               under Slurm) unless MAP_LARGE=0
#   build       CH4.0k: helmholtz_accuracy, W1 at kD = 500, the library's defaults (`--settings defaults`), one ε per
#               launch (10^-3, 10^-6, 10^-8), at 1 x 1 and 1 x C, three launches each in the order a b c with the
#               trees of TREES (default "."; e.g. TREES="<main tree> ." for main against the branch) alternating
#               within each round; the table "Build" is the measurement (each part the slowest rank's), one
#               evaluation of 100 samples (untimed here)
#   empty-time  CH4.0g: tetraleaf-validate's example scaling (Laplace, f64, one rank of C threads, N = 10^6, ten
#               evaluations) on the sphere, the clusters and the cube at p = 3, 6, 8, `--empty-boxes off` and `on`
#               alternating, three rounds (a b c); the summary's eval median and build, and empty_left_out;
#               EMPTY_SPLIT (default 1 x C, e.g. 2x20) the ranks x threads, EMPTY_DISTS and EMPTY_DEGREES the cases
#   empty       CH4.0g: tetraleaf-plan's example empty_box_counts at N = EMPTY_N (default 10^6), leaf sizes 64,128
#               (counts; no timing)
# Each tree builds its release examples first (CARGO_TARGET_DIR per tree: <tree>/target). Every launch writes
# <out-dir>/<name>.md and .err and a line in <out-dir>/runs.log. Under Slurm the ranks are bound per core
# (`--map-by ppr:<r/2>:socket:PE=<t>` for an even count, else `slot:PE=<t>`); on locust GATE=1 waits for a quiet
# machine (the gate of tools/helmholtz/ch2-1d3c2-runs.sh) before each launch. Times are read on Kathleen's exclusive
# nodes and a quiet locust only, never asserted; no timing on the M6 (only `empty` runs there).
set -u
out=$1
shift
mkdir -p "$out"
out=$(cd "$out" && pwd)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
if [ "$(uname)" = Darwin ]; then
    export HWLOC_COMPONENTS=${HWLOC_COMPONENTS--darwin}
    cores=$(sysctl -n hw.perflevel0.physicalcpu 2> /dev/null || echo 6)
else
    cores=$(env -u OMP_NUM_THREADS nproc)
fi
slurm=0
if [ -n "${SLURM_JOB_ID:-}" ]; then
    slurm=1
    cores=${SLURM_NTASKS_PER_NODE:-40}
fi
read -r -a trees <<< "${TREES:-.}"
here=$(pwd)

# `quiet`: on a shared machine (GATE=1), wait until every process outside this script's process group and this user's
# own launches takes at most QUIET % of a core together (default 150).
group=$(ps -o pgid= $$ | tr -d ' ')
quiet() {
    [ "${GATE:-0}" = 1 ] || return 0
    local others
    while true; do
        others=$(ps -A -o %cpu=,pgid=,comm= | awk -v me="$group" \
            '$2 != me && $3 !~ /(^| |\/)(ps|prterun|prted|mpirun|helmholtz_accuracy|neighbour_map_cost)$/ { s += $1 }
             END { printf "%d", s }')
        [ "$others" -le "${QUIET:-150}" ] && break
        sleep 10
    done
    echo "$(date +%T) others ${others} %, $(cut -d' ' -f1-3 /proc/loadavg 2> /dev/null)" >> "$out/gate.txt"
}

# `launch <name> <command…>`: one launch under the timeout, its output in <name>.md and <name>.err.
launch() {
    local n=$1
    shift
    [[ "$n" =~ ${ONLY:-.} ]] || return 0
    if [ -n "${DRY_RUN:-}" ]; then
        echo "$n: $*"
        return 0
    fi
    quiet
    local start=$SECONDS
    {
        echo "# $(date '+%Y-%m-%d %H:%M:%S') $(hostname) job ${SLURM_JOB_ID:-none} nodes ${SLURM_JOB_NODELIST:-none}"
        echo "# $*"
        [ "$slurm" = 1 ] || echo "# load before: $(uptime)"
    } > "$out/$n.err"
    timeout "${TIMEOUT:-3600}" "$@" < /dev/null > "$out/$n.md" 2>> "$out/$n.err"
    local status=$?
    echo "$n: exit $status, $((SECONDS - start)) s, $(date +%T)" | tee -a "$out/runs.log"
}

# `mpi <ranks> <threads> [nodes]`: the launcher.
mpi() {
    local r=$1 t=$2
    if [ "$(uname)" = Darwin ]; then
        echo "mpirun --mca btl_tcp_if_include lo0 --mca oob_tcp_if_include lo0 --bind-to none --host localhost:$cores --map-by slot -n $r"
    elif [ "$slurm" = 1 ] && [ $((r % 2)) -eq 0 ]; then
        echo "mpirun --report-bindings --map-by ppr:$((r / 2 < cores / 2 ? r / 2 : cores / 2)):socket:PE=$t --bind-to core -n $r"
    else
        echo "mpirun --report-bindings --map-by slot:PE=$t --bind-to core -n $r"
    fi
}

# `build_examples <tree> <package> <example…>`: the release examples of a tree.
build_examples() {
    local tree=$1 package=$2
    shift 2
    local flags=()
    for e in "$@"; do flags+=(--example "$e"); done
    [ -n "${DRY_RUN:-}" ] && return 0
    (cd "$tree" && CARGO_TARGET_DIR=$tree/target cargo build -q --release -p "$package" "${flags[@]}") || exit 1
}

for stage in "$@"; do
    case $stage in
    map)
        build_examples "$here" tetraleaf-octree neighbour_map_cost
        M=$here/target/release/examples/neighbour_map_cost
        for d in cube plummer; do
            # shellcheck disable=SC2046
            launch "map-$d-1e6-1" $(mpi 1 1) "$M" 1000000 "$d" 64 3
            # shellcheck disable=SC2046
            launch "map-$d-1e6-$cores" $(mpi "$cores" 1) "$M" 1000000 "$d" 64 3
            if [ "${MAP_LARGE:-1}" = 1 ]; then
                large=${MAP_LARGE_RANKS:-$((2 * cores))}
                # shellcheck disable=SC2046
                launch "map-$d-1e8-$large" $(mpi "$large" 1) "$M" 100000000 "$d" 64 3
            fi
        done
        ;;
    build)
        for tree in "${trees[@]}"; do
            build_examples "$(cd "$tree" && pwd)" tetraleaf-validate helmholtz_accuracy
        done
        for round in a b c; do
            for eps in 1e-3 1e-6 1e-8; do
                for s in "1x1" "1x$cores"; do
                    i=0
                    for tree in "${trees[@]}"; do
                        i=$((i + 1))
                        A=$(cd "$tree" && pwd)/target/release/examples/helmholtz_accuracy
                        r=${s%x*} t=${s#*x}
                        # shellcheck disable=SC2046
                        launch "build-t$i-$eps-$s-$round" $(mpi "$r" "$t") "$A" --workload w1 --kd 500 \
                            --eps "$eps" --settings defaults --samples 100 --threads "$t"
                    done
                done
            done
        done
        ;;
    empty-time)
        build_examples "$here" tetraleaf-validate scaling
        S=$here/target/release/examples/scaling
        for round in a b c; do
            for d in ${EMPTY_DISTS:-sphere clusters cube}; do
                for p in ${EMPTY_DEGREES:-3 6 8}; do
                    for setting in off on; do
                        split=${EMPTY_SPLIT:-1x$cores}
                        r=${split%x*} t=${split#*x}
                        # shellcheck disable=SC2046
                        launch "empty-$d-p$p-$setting-$round" $(mpi "$r" "$t") "$S" --dist "$d" --n 1000000 \
                            --p "$p" --threads "$t" --empty-boxes "$setting" --evals 10
                    done
                done
            done
        done
        ;;
    empty)
        build_examples "$here" tetraleaf-plan empty_box_counts
        launch "empty-${EMPTY_N:-1000000}" "$here/target/release/examples/empty_box_counts" "${EMPTY_N:-1000000}" 64,128
        ;;
    *)
        echo "group-g-runs.sh: unknown stage $stage (map, build, empty-time or empty)" >&2
        exit 2
        ;;
    esac
done
