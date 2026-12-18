#!/bin/bash
# tools/helmholtz/ch9-1-runs.sh: the runs of Helmholtz CH9.1, the final comparison with FMM3D
# (docs/helmholtz/tasks/CH9.1a1.md; the matrix tools/helmholtz/ch9-1-matrix.txt), from the repository
# root after
#
#     cargo build --release -p tetraleaf-validate --example helmholtz_fmm3d --example helmholtz_boxes
#     cargo build --release -p tetraleaf-validate --example scaling && cargo build --release -p tetraleaf-bench \
#                                                          # Laplace's rows (tools/scaling and tools/fmm3d build them too)
#     CARGO_TARGET_DIR=target/rustfft cargo build --release -p tetraleaf-validate --features rustfft \
#         --example helmholtz_fmm3d                        # the `rustfft` rows only
#     CARGO_TARGET_DIR=target/cuda cargo build --release -p tetraleaf-validate --features cuda \
#         --example helmholtz_fmm3d                        # DEVICE_SPLITS only (locust)
#     TIER=1 tools/helmholtz/ch9-1-runs.sh <out-dir> <stage…>
#
# On Kathleen inside a job (tools/kathleen/README.md), one node, the slow nodes excluded:
#
#     tools/kathleen/submit.sh --time=06:00:00 --exclude=node-c11b-004,node-c11b-013 -- \
#         run.sbatch 'TIER=1 tools/helmholtz/ch9-1-runs.sh /scratch/scratch/ucahtbe/fmm/runs/ch9-1 tier'
#
# On locust detached through tools/gh200/remote.sh (`nohup … &`), its out-dir outside the synced tree.
#
# Rows: the matrix's rows of the tiers in TIER (a list, spaces or commas, default 1), narrowed by ROWS (a regular
# expression on the ids), on this machine (MACHINE: K under Slurm, L on locust, M elsewhere, which takes
# the rows' L builds; the M6 runs smoke checks only, never a timed run). A row marked a2 needs a feature
# of CH9.1a2 (since CH9.1a2b1 only Laplace's rows, CH9.1a2b2's) and is skipped with a line in runs.log.
# The runs `vec8` and `pot` (Helmholtz CH9.1a2a) modify a row's other runs: 8 charge vectors in one call
# (FMM3D's `hfmm3d_s_c_g_vec`, ours `--vectors 8`; the problem file `<name>-v8.bin`) or potentials only (the
# driver's PG = 1, `hfmm3d_s_c_p`; ours `--no-gradients`; FMM3D's
# outputs in a store directory of their own, `-pot`, never imported). Stages, each over the chosen rows that
# name its run:
#   problems  the problem file of every row (`helmholtz_fmm3d problem`) into the store (below)
#   grid      FMM3D's errors over GRID (default 3e-3, 1e-3, …, 1e-9), each build the row allows on this
#             machine, every core, one eps per launch under tools/fmm3d/maxrss.py, into the store; a
#             launch the store already holds is not run again; then `helmholtz_fmm3d errors` over the
#             grid into grid-<id>.md (rows with `node`)
#   ours      ours under the library's defaults (`compare --settings defaults`, no FMM3D) at each ε of the
#             row, one build and two evaluations, on every split of SPLITS in order (launch a) and
#             reversed (b): ours-<id>-<ε>-<split>-<a|b>.md (`node`); at 1 × 1, a and b (`t1`); with the
#             rustfft build (F_RUSTFFT) at every split, the product and rustfft φ steps, a and b
#             (`rustfft`); once per split with `--node-memory MEMORY_MS` (default 100 ms), untimed:
#             mem-<id>-<ε>-<split>.md, its table "Node memory" (`memory`, Helmholtz CH9.1a2a)
#   eps       the matched eps per row and build (`ch9-1-tables.py eps`: the closest error and the fastest
#             within 5 % of it, B13) into time-eps.txt, from the grid tables of GRID_DIR (default <out-dir>:
#             locust takes Kathleen's, as CH4.5 did, FMM3D's errors the same on both to the digits shown;
#             with GRID_DIR set `tier` runs no grid)
#   time      FMM3D at the matched eps of time-eps.txt, every core, REPEAT 2 below 10⁶ points and 1 from
#             there, launch a (the builds in order) and b (reversed), into time/; `errors` into
#             time-<id>.md (`node`)
#   t1        the same on one thread (OMP_NUM_THREADS=1) into t1/ and t1-<id>.md (`t1`)
#   cross     FMM3D's reference at REFERENCE (default 1e-12) with its full output, the row's first build,
#             kept in the store; FMM3D at each ε of the row, each build, with the full output (removed
#             after); `compare --reference` at CROSS_SPLIT into cross-<id>.md: both codes against the
#             same sampled direct sum and against the reference at every point, the worst box (`cross`)
#   levels    FMM3D's timed builds (`timed`, `fastker-timed`: the per-level lines of CH6.2d's patch) at
#             the matched eps, every core, into levels/ and levels-<id>.md (`levels`)
#   boxes     `helmholtz_boxes --m2l defaults --pruning default --study levels,m2l --refine 8
#             --refine-faces --worst 8` at one rank with every core, one ε per launch (CH4.4b's mapping
#             under the default; `boxes`); BOXES_STUDY in place of `levels,m2l` (`single`: the defaults' run alone,
#             Helmholtz CH9.1d's M6 rows)
#   dry       the dry run: per row its problem, then each kind of launch once or twice: ours at
#             DRY_SPLIT (default the second split of SPLITS) at the row's first and last ε (and 1 × 1
#             where `t1`, the rustfft φ step where `rustfft`), FMM3D's grid at its first and last eps
#             (each build, into the store: these are grid launches), one thread at the row's first and
#             last ε where `t1`, the reference where `cross` (kept), the timed builds at the first and
#             last ε where `levels`, `helmholtz_boxes` at the first and last ε where `boxes`, ours with the
#             memory sampler at DRY_SPLIT at the first and last ε where `memory`. Its runs.log
#             gives the seconds per launch that `ch9-1-tables.py matrix` turns into each row's time
#   laplace   Laplace's rows (`laplace:<dist>:<n>[/<density>]`, Helmholtz CH9.1a2b2, the H4 gate's B14 and B15): ours
#             by tools/scaling/run.sh t9-fmm3d under the library's defaults (T9_STRATEGY=auto) at the row's degrees,
#             then FMM3D's problems, sweep, match and time by tools/fmm3d/run.sh against them, one launch each
#             (laplace-<id>-ours, laplace-<id>-fmm3d; their outputs under <out-dir>/laplace-<id>[-fmm3d]); `dry` runs
#             them whole (dry-<id>-laplace-…), the other stages skip these rows
#   tier      problems, grid, ours, eps, time, t1, cross, levels, boxes, laplace, in order: a tier per launch
#   trace     the trace of the flagged cases (Helmholtz CH9.1c1, not in `tier`): each line `<id> <node|t1> <build>
#             <eps> <ε> <split>` of <out-dir>/trace.txt (`ch9-1c-tables.py flagged`; shorter lines skipped), the row
#             from the matrix whatever TIER and ROWS: FMM3D's timed build of <build> at eps, REPEAT 1, every core (one
#             thread for t1), into levels/trace-<id>-<kind>-<timed build>.log, and ours at ε with compare's "Levels"
#             table at the flagged launch's <split> into trace-<id>-<kind>-<ε>.md, once per case and ε;
#             `ch9-1c-tables.py trace` reads them
#
# The store (FMM3D_STORE, default $FMM3D_ROOT/store) keeps what does not depend on our code: the problem
# files (store/problems/<name>.bin), FMM3D's grid outputs and its references
# (store/<problem MD5>-k<kD>+<Im kD>i/<build>-<build-info MD5's first 8>/: <prefix>-<eps>.out, .full.out
# for the reference, <prefix>.log), and the sampled direct sums (store/oracle, `--oracle-cache`). A rebuilt FMM3D
# has a new build directory, a changed problem file a new MD5. IMPORT (a list of earlier run directories
# with problems/ and grid/, CH4.5's) is searched for each row's problem file by its name and MD5, and its
# grid outputs for each build are copied in (once, logged; the plan's question 1: the same FMM3D build,
# guarded by the build's date before the earlier run's).
#
# The campaign's protocol (#344's question 3, the two-hour budget): EPS (T3, D1 or a list) in place of every row's
# ε, SPLITS one split (2x20 on Kathleen, 2x36 on locust: the dry run's), REPEAT=1 for FMM3D's timed launches (A and
# B kept), ROWS the machine's rows (tetraleaf-validate/results/helmholtz-ch9-1a.md §6).
#
# DEVICE_SPLITS (default empty, none; Helmholtz CH7.6, the device path beside the host's on locust): in stage `ours`,
# after a row's host launches at an ε where `node`, ours with `--backend $DEVICE_BACKEND` (default cuda) from F_DEVICE
# (default target/cuda/release/examples/helmholtz_fmm3d, the build with the feature `cuda`; the host launches keep F,
# the build without it) at each split of DEVICE_SPLITS in order (a) and reversed (b): dev-<id>-<ε>-<split>-<a|b>.md;
# `dry` adds them at the row's first and last ε. `ch9-1c-tables.py device` and `kinds` read them; `compare` does not.
# DEVICE_ARGS (default empty; Helmholtz group B) adds flags to every device launch (`--device-kind-sync on`), and
# DEVICE_MEMORY_MS samples the GPU's used memory during each (`nvidia-smi -lms`, into <out-dir>/<name>.gpumem).
#
# NODES (default 1; Helmholtz CH9.1b's multi-node rows, ours only, stage `ours`): the nodes a launch of ours spans
# under Slurm, the split's ranks their total (`NODES=4 SPLITS="160x1 16x10"`: 40 × 1 and 4 × 10 per node).
#
# SPLITS defaults to "1x40 2x20 4x10 8x5" under Slurm and "1x72 2x36 4x18 8x9" on locust, "1x6 2x3"
# elsewhere; CROSS_SPLIT and DRY_SPLIT to the second split. Under Slurm an even rank count is bound per
# socket (`ppr:<r/2>:socket:PE=<t>`), elsewhere `slot:PE=<t>` (on macOS unbound). VARIANTS (default
# "default fastker") are the builds a row may take before its machines column narrows them; TIMEOUT per
# launch (default 7200 s); DRY_RUN prints the launches only; GATE=1 waits for a quiet machine before each
# launch, ours and FMM3D's, and repeats a contended one (QUIET, DURING, RETRIES in % of a core, default
# 50, 100, 2: one other busy core holds a launch on the shared locust), as tools/helmholtz/ch2-1d3c2-runs.sh. Every launch writes a line to <out-dir>/runs.log; off Slurm also the
# load and the free memory before it. Times are read on Kathleen's exclusive nodes and a quiet locust
# only, never asserted.
set -u
out=$1
shift
mkdir -p "$out"
out=$(cd "$out" && pwd)
root=$(CDPATH='' cd -- "$(dirname -- "$0")/../.." && pwd)
MATRIX=${MATRIX:-$root/tools/helmholtz/ch9-1-matrix.txt}
target=${CARGO_TARGET_DIR:-target}/release/examples
F=${F:-$target/helmholtz_fmm3d}
X=${X:-$target/helmholtz_boxes}
F_RUSTFFT=${F_RUSTFFT:-target/rustfft/release/examples/helmholtz_fmm3d}
F_DEVICE=${F_DEVICE:-target/cuda/release/examples/helmholtz_fmm3d}
DEVICE_SPLITS=${DEVICE_SPLITS:-}
DEVICE_BACKEND=${DEVICE_BACKEND:-cuda}
DEVICE_ARGS=${DEVICE_ARGS:-}
DEVICE_MEMORY_MS=${DEVICE_MEMORY_MS:-}
if [ -z "${FMM3D_ROOT:-}" ]; then
    if [ -n "${TETRALEAF_KATHLEEN_ROOT:-}" ]; then
        FMM3D_ROOT=$TETRALEAF_KATHLEEN_ROOT/fmm3d
    elif [ -d /data/ucahtbe ]; then
        FMM3D_ROOT=/data/ucahtbe/fmm3d
    else
        FMM3D_ROOT=
    fi
fi
FMM3D_STORE=${FMM3D_STORE:-$FMM3D_ROOT/store}
if [ "$(uname)" = Darwin ]; then
    export HWLOC_COMPONENTS=${HWLOC_COMPONENTS--darwin}
    # Every core level but Efficiency (`tetraleaf_validate::bench::performance_cores`): the M6's 2 Super and 4
    # Performance cores, 6 (tools/m6/machine.md; level 0 alone is its Super cores).
    cores=0
    levels=$(sysctl -n hw.nperflevels 2> /dev/null || echo 0)
    for ((level = 0; level < levels; level++)); do
        [ "$(sysctl -n "hw.perflevel$level.name" 2> /dev/null)" = Efficiency ] && continue
        cores=$((cores + $(sysctl -n "hw.perflevel$level.physicalcpu" 2> /dev/null || echo 0)))
    done
    [ "$cores" -gt 0 ] || cores=6
else
    # GNU nproc honours OMP_NUM_THREADS: count the cores without it.
    cores=$(env -u OMP_NUM_THREADS nproc)
fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 \
    BLIS_NUM_THREADS=1
if [ -n "${SLURM_JOB_ID:-}" ]; then
    slurm=1 MACHINE=${MACHINE:-K}
    SPLITS=${SPLITS:-"1x40 2x20 4x10 8x5"}
elif [ -d /data/ucahtbe ]; then
    slurm=0 MACHINE=${MACHINE:-L}
    SPLITS=${SPLITS:-"1x72 2x36 4x18 8x9"}
else
    slurm=0 MACHINE=${MACHINE:-M}
    SPLITS=${SPLITS:-"1x$cores 2x$((cores / 2))"}
fi
# shellcheck disable=SC2086 # the splits are words
second=$(echo $SPLITS | awk '{ print ($2 != "" ? $2 : $1) }')
CROSS_SPLIT=${CROSS_SPLIT:-$second}
DRY_SPLIT=${DRY_SPLIT:-$second}
MEMORY_MS=${MEMORY_MS:-100}
TIER=${TIER:-1}
TIER=${TIER//,/ }
TIMEOUT=${TIMEOUT:-7200}
NODES=${NODES:-1}
GRID=${GRID:-3e-3,1e-3,3e-4,1e-4,3e-5,1e-5,3e-6,1e-6,3e-7,1e-7,3e-8,1e-8,3e-9,1e-9}
REFERENCE=${REFERENCE:-1e-12}
VARIANTS=${VARIANTS:-"default fastker"}
IMPORT=${IMPORT:-}
GRID_DIR=${GRID_DIR:-}
# locust is shared (the other lanes' timings, other projects): one busy core holds a launch.
QUIET=${QUIET:-50}
DURING=${DURING:-100}
RETRIES=${RETRIES:-2}
gate=false
[ "${GATE:-0}" = 1 ] && gate=true
mkdir -p "$out/time" "$out/t1" "$out/cross" "$out/levels" "$out/dry"

# `note <line>`: a line in runs.log and on stdout.
note() { echo "$*" | tee -a "$out/runs.log"; }

# `state`: off Slurm, the load and the free memory (locust is shared).
state() {
    [ "$slurm" = 1 ] && return
    local available=-
    command -v free > /dev/null && available=$(free -g | awk '/Mem:/ { print $7 }')
    echo "load $(uptime | sed 's/.*load average[s]*: //'), available $available GB"
}

# The CPU percentage of every process but ps itself outside this script's process group and the
# launch's, and but this user's FMM examples (`helmholtz_*`, and Laplace's `scaling` for the `laplace`
# stage: Open MPI 5 starts a launch's ranks in process groups of their own), FMM3D's driver and Open MPI
# 5's launcher daemons (tools/helmholtz/ch2-1d3c2-runs.sh's gate, with fmm3d_driver). Its limit: every lane runs on locust as
# the same user, so another lane's `helmholtz_*` launches are invisible to it (its `tetraleaf-bench` and
# cargo are counted): a timed campaign on locust (CH7.6) is announced to the other lanes and checks
# `ps -u` for their launches before it starts.
group=$(ps -o pgid= -p $$ | tr -d ' ')
others() {
    ps -A -o %cpu=,pgid=,user=,comm= | awk -v me="$group" -v launch="${1:-0}" -v user="$(id -un)" \
        '$2 != me && $2 != launch && $4 !~ /(^| |\/)ps$/ &&
         !($3 == user && $4 ~ /^(helmholtz_|scaling$|prterun|prted|fmm3d_driver|python3)/) { s += $1 }
         END { printf "%d", s }'
}

# `launch <name> <log> <command…>`: one launch under the timeout (and the gate), stdout and stderr
# appended to <log> after a header; a line `<name>: exit <status>, <s> s, …` in runs.log. With
# STDOUT set (`ours_launch`), stdout goes to that file instead and <log> starts afresh.
launch() {
    local n=$1 log=$2 stdout=${STDOUT:-$2}
    shift 2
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
        [ "$stdout" = "$log" ] || : > "$stdout"
        [ "$stdout" = "$log" ] || : > "$log"
        {
            echo "# $(date '+%Y-%m-%d %H:%M:%S') $(hostname) job ${SLURM_JOB_ID:-none} $(state)"
            echo "# $*"
        } >> "$log"
        timeout "$TIMEOUT" "$@" < /dev/null >> "$stdout" 2>> "$log" &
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
        [ "$status" = 0 ] || echo "FAILED: exit $status" >> "$log"
        note "$n: exit $status, $((SECONDS - start)) s, others ${before}% before, ${peak}% peak," \
            "$(date +%T) $(state)"
        if $gate && [ "$peak" -gt "$DURING" ] && [ "$attempt" -lt "$RETRIES" ]; then
            attempt=$((attempt + 1))
            note "$n: contended, repeat $attempt"
            continue
        fi
        return "$status"
    done
}

# `ours_launch <name> <split> <binary> <compare options…>`: one launch of `compare` (under the gate, as
# `launch`) with its stdout in <name>.md and its stderr in <name>.err (the table and the log apart).
ours_launch() {
    local n=$1 split=$2 binary=$3 r t
    shift 3
    r=${split%x*} t=${split#*x}
    # Word splitting of the launcher is intended.
    # shellcheck disable=SC2046
    STDOUT=$out/$n.md launch "$n" "$out/$n.err" $(mpi "$r" "$t") "$binary" compare "${case_args[@]}" \
        --settings defaults --problem "$prob" --threads "$t" --oracle-cache "$FMM3D_STORE/oracle" "$@"
}

# `device_launch <name> <split> <ε>`: ours on the device (Helmholtz CH7.6), DEVICE_ARGS added (Helmholtz group B: e.g.
# `--device-kind-sync on`); with DEVICE_MEMORY_MS, `nvidia-smi`'s used memory sampled every so many ms during the
# launch into <out-dir>/<name>.gpumem (MiB per line; the peak less the first sample is the launch's).
device_launch() {
    local n=$1 s=$2 e=$3 sampler=
    if [ -n "$DEVICE_MEMORY_MS" ]; then
        nvidia-smi --query-gpu=memory.used --format=csv,noheader,nounits -lms "$DEVICE_MEMORY_MS" > "$out/$n.gpumem" &
        sampler=$!
    fi
    # shellcheck disable=SC2086
    ours_launch "$n" "$s" "$F_DEVICE" --eps "$e" --evaluations 2 --backend "$DEVICE_BACKEND" $DEVICE_ARGS
    [ -z "$sampler" ] || kill "$sampler" 2> /dev/null
}

# `mpi <ranks> <threads>`: the launcher of a split. Under Slurm the ranks are the total over NODES nodes (Helmholtz
# CH9.1b's multi-node rows), the same number on each socket of each node.
mpi() {
    local r=$1 t=$2 sockets=$((2 * NODES))
    if [ "$(uname)" = Darwin ]; then
        echo "mpirun --mca btl_tcp_if_include lo0 --mca oob_tcp_if_include lo0 --bind-to none --host localhost:$cores --map-by slot -n $r"
    elif [ "$slurm" = 1 ] && [ $((r % sockets)) -eq 0 ]; then
        echo "mpirun --report-bindings --map-by ppr:$((r / sockets)):socket:PE=$t --bind-to core -n $r"
    else
        echo "mpirun --report-bindings --map-by slot:PE=$t --bind-to core -n $r"
    fi
}

# `rows <run>`: the chosen rows that name <run>, one per line: id case charges sources eps runs builds
# (builds: this machine's, comma-separated). Rows marked a2 are noted once, in `rows_a2`.
rows() {
    awk -v tiers=" $TIER " -v want="$1" -v only="${ROWS:-.}" -v machine="$MACHINE" \
        -v variants="$VARIANTS" '
        { sub(/#.*/, "") }
        NF < 10 { next }
        index(tiers, " " $1 " ") == 0 || $2 !~ only || $9 != "-" { next }
        {
            n = split($7, runs, ",")
            found = 0
            for (i = 1; i <= n; i++) if (runs[i] == want || want == "any") found = 1
            if (!found) next
            mach = (machine == "M") ? "L" : machine
            m = split($8, ms, ",")
            builds = ""
            for (i = 1; i <= m; i++) {
                split(ms[i], kv, ":")
                if (kv[1] != mach) continue
                builds = (kv[2] != "") ? kv[2] : variants
            }
            if (builds == "") next
            gsub(/ /, ",", builds)
            print $2, $3, $4, $5, $6, $7, builds
        }' "$MATRIX"
}

# `rows_a2`: the chosen rows CH9.1a2b2 must enable, as notes.
rows_a2() {
    awk -v tiers=" $TIER " -v only="${ROWS:-.}" '
        { sub(/#.*/, "") }
        NF >= 10 && index(tiers, " " $1 " ") && $2 ~ only && $9 == "a2" { print $2 }' "$MATRIX" |
        while read -r id; do note "$id: skipped, needs CH9.1a2b2"; done
}

# `eps_list <eps column>`: the row's eps, comma-separated (EPS, where set, for every row).
eps_list() {
    case "${EPS:-$1}" in
    D1) echo 1e-3,1e-4,1e-5,1e-6,1e-7,1e-8 ;;
    T3) echo 1e-3,1e-6,1e-8 ;;
    *) echo "${EPS:-$1}" ;;
    esac
}

# `parse <id> <case> <charges> <sources> [runs]`: sets id, workload, kd, kim, density, name and case_args
# (the options of `helmholtz_fmm3d` for this case), prob (its problem file in the store), and from the
# row's runs the interface (Helmholtz CH9.1a2a): `vec8` 8 charge vectors (its own problem file, `-v8`),
# `pot` potentials only (pg 1: the driver's PG, the store's outputs apart, `ptag`).
parse() {
    id=$1
    local c=$2 kdt
    charges=$3 sources=$4
    workload=${c%@*} kdt=${c#*@} density=random
    case "$kdt" in
    */*) density=${kdt#*/} kdt=${kdt%/*} ;;
    esac
    case "$kdt" in
    i*) kd=0 kim=${kdt#i} ;;
    *+*i) kd=${kdt%+*} kim=${kdt#*+} kim=${kim%i} ;;
    *) kd=$kdt kim=0 ;;
    esac
    name=${workload/:/-n}-kd$kdt
    [ "$density" = random ] || name=$name-$density
    [ "$charges" = complex ] || name=$name-$charges
    [ "$sources" = charges ] || name=$name-$sources
    case_args=(--workload "$workload" --kd "$kd" --kim "$kim" --density "$density" --charges "$charges"
        --sources "$sources")
    vectors=1 pg=2 ptag=
    if [[ ",${5:-}," == *,vec8,* ]]; then
        vectors=8 name=$name-v8
        case_args+=(--vectors 8)
    fi
    if [[ ",${5:-}," == *,pot,* ]]; then
        pg=1 ptag=-pot
        case_args+=(--no-gradients)
    fi
    prob=$FMM3D_STORE/problems/$name.bin
}

# `problem`: writes the row's problem file once (after `parse`); sets md5, points and samples.
problem() {
    if [ ! -f "$prob" ] && [ -z "${DRY_RUN:-}" ]; then
        mkdir -p "$FMM3D_STORE/problems"
        # Two jobs may share the store: each writes its own temporary file, then renames it.
        if ! "$F" problem "${case_args[@]}" --out "$prob.tmp$$" >> "$out/problems.log" 2>&1 ||
            ! mv "$prob.tmp$$" "$prob"; then
            note "$id: no problem file"
            return 1
        fi
    fi
    if [ -f "$prob" ]; then
        md5=$( (md5sum "$prob" 2> /dev/null || md5 -r "$prob") | awk '{ print $1 }')
        read -r points samples <<< "$(python3 -c '
import struct, sys
with open(sys.argv[1], "rb") as f:
    f.read(8)
    n, s = struct.unpack("<qq", f.read(16))
print(n, s)' "$prob")"
    else
        md5=dry-run points=0 samples=1000
    fi
}

# `build_dir <build>`: the store's directory of the row's problem at its k and this build of FMM3D. The
# problem file holds no k (the driver takes it on its command line), so rows of one problem at several
# k (W4 at kD = 1, 10, 100; W1 at kD = 100 and 100 + 10i; Yukawa at a fixed N) need k in the path.
build_dir() {
    local info=$FMM3D_ROOT/$1/build-info.txt sum=missing
    [ -f "$info" ] && sum=$( (md5sum "$info" 2> /dev/null || md5 -r "$info") | awk '{ print substr($1, 1, 8) }')
    echo "$FMM3D_STORE/$md5-k$kd+${kim}i$ptag/$1-$sum"
}

# `held <prefix> <eps>`: whether the store holds a complete sampled output at eps (`NDFMMHO1`, or `NDFMMHO2` for
# several vectors or potentials only).
held() {
    local file="$1-$2.out" size=$((24 + 64 * samples))
    if [ "$vectors" != 1 ] || [ "$pg" != 2 ]; then
        size=$((40 + 16 * vectors * (pg == 2 ? 4 : 1) * samples))
    fi
    [ -f "$file" ] && [ "$(wc -c < "$file" | tr -d ' ')" = "$size" ]
}

# `import <dir> <build>`: copies an earlier run's grid outputs of the row's problem into the store (IMPORT):
# the earlier problem file of the row's name (which names k, the density, the charges and the sources)
# with the same MD5, and the build guard below.
import() {
    local dir=$1 b=$2 d f base src
    [ -n "$IMPORT" ] || return 0
    # The earlier runs hold one vector with gradients only.
    [ "$vectors" = 1 ] && [ "$pg" = 2 ] || return 0
    [ -f "$dir/.imported" ] && return 0
    for d in $IMPORT; do
        f=$d/problems/$name.bin
        {
            [ -f "$f" ] || continue
            if [ "$( (md5sum "$f" 2> /dev/null || md5 -r "$f") | awk '{ print $1 }')" = "$md5" ]; then
                base=$(basename "$f" .bin)
                src=$d/grid/$base-$b
                # The build guard: the imported outputs must be this build's, so the build must predate
                # the earlier run (build-info's `built <date>` before the log's first launch).
                local built first
                built=$(sed -n 's/^built \([0-9-]* [0-9:]*\).*/\1/p' "$FMM3D_ROOT/$b/build-info.txt" 2> /dev/null)
                first=$(sed -n 's/^# \([0-9-]* [0-9:]*\) .*/\1/p' "$src.log" 2> /dev/null | head -n 1)
                if [ -f "$src.log" ] && { [ -z "$built" ] || [ -z "$first" ] || [[ "$built" > "$first" ]]; }; then
                    note "$id $b: not imported from $src (FMM3D built ${built:-?}, the run from ${first:-?})"
                    return 0
                fi
                if [ -f "$src.log" ]; then
                    mkdir -p "$dir"
                    cp -p "$src"-*.out "$dir/" 2> /dev/null
                    for o in "$dir/$base-$b"-*.out; do
                        [ -f "$o" ] && mv "$o" "$dir/grid-${o#"$dir/$base-$b"-}"
                    done
                    {
                        echo "# imported from $src.log on $(date '+%Y-%m-%d %H:%M:%S')"
                        cat "$src.log"
                    } >> "$dir/grid.log"
                    echo "$src" > "$dir/.imported"
                    note "$id $b: imported the grid from $src"
                    return 0
                fi
            fi
        }
    done
    return 0
}

# `driver <name> <prefix> <build> <threads> <eps> <repeat> [full]`: one launch of FMM3D's driver at one
# eps under maxrss.py, its log <prefix>.log; a held output in the store is not run again.
driver() {
    local n=$1 pre=$2 b=$3 threads=$4 e=$5 repeat=$6 full=${7:-0}
    local exe=$FMM3D_ROOT/$b/bin/fmm3d_driver args
    if [[ "$pre" == "$FMM3D_STORE"/* ]] && held "$pre" "$e" &&
        { [ "$full" = 0 ] || [ -f "$pre-$e.full.out" ]; }; then
        return 0
    fi
    if [ -z "${DRY_RUN:-}" ]; then
        mkdir -p "$(dirname "$pre")"
        # A launch that fails must not leave an earlier run's output to be read as its own.
        rm -f "$pre-$e.out" "$pre-$e.full.out"
    fi
    args=(helmholtz "$prob" "$pre" "$kd" "$kim" "$e" "$repeat")
    if [ "$pg" = 1 ]; then
        args+=("$full" 1)
    elif [ "$full" != 0 ]; then
        args+=(1)
    fi
    launch "$n" "$pre.log" env OMP_NUM_THREADS="$threads" python3 "$root/tools/fmm3d/maxrss.py" \
        "$pre.log" "token=$e" -- "$exe" "${args[@]}"
}

# `errors <out.md> <label=prefix,…> <eps,…>`: FMM3D's outputs against the row's oracle.
errors() {
    [ -z "${DRY_RUN:-}" ] || return 0
    "$F" errors "${case_args[@]}" --eps "$3" --fmm3d "$2" --problem "$prob" --threads "$cores" \
        --oracle-cache "$FMM3D_STORE/oracle" > "$1" 2>> "${1%.md}.err" || note "errors $(basename "$1"): exit $?"
}

# `repeat`: FMM3D's calls per timed launch: REPEAT where set, else 2 below 10⁶ points and 1 from there.
repeat() {
    if [ -n "${REPEAT:-}" ]; then
        echo "$REPEAT"
    elif [ "$points" -lt 1000000 ]; then
        echo 2
    else
        echo 1
    fi
}

# `reversed <words…>`: the words in reverse order.
reversed() { printf '%s\n' "$@" | awk '{ a[NR] = $0 } END { for (i = NR; i > 0; i--) printf "%s%s", a[i], (i > 1 ? " " : "\n") }'; }

# `each <run> <function>`: calls <function> with the fields of every chosen row naming <run>, after
# `parse` and `problem`.
each() {
    local run=$1 fn=$2 rid rcase rcharges rsources reps rruns rbuilds
    while read -r rid rcase rcharges rsources reps rruns rbuilds; do
        # Laplace's rows have no Helmholtz problem file: the stage `laplace` runs them.
        [[ "$rcase" == laplace:* ]] && continue
        parse "$rid" "$rcase" "$rcharges" "$rsources" "$rruns"
        problem || continue
        eps=$(eps_list "$reps") builds=${rbuilds//,/ } runs=$rruns
        "$fn"
    done < <(rows "$run")
}

do_problems() { :; }

do_grid() {
    local b dir labels="" e
    for b in $builds; do
        dir=$(build_dir "$b")
        import "$dir" "$b"
        for e in ${GRID//,/ }; do driver "$id-grid-$b-$e" "$dir/grid" "$b" "$cores" "$e" 1; done
        labels="$labels,$b=$dir/grid"
    done
    errors "$out/grid-$id.md" "${labels#,}" "$GRID"
}

do_ours() {
    local e s
    for e in ${eps//,/ }; do
        if [[ ",$runs," == *,node,* ]]; then
            # shellcheck disable=SC2086
            for s in $SPLITS; do ours_launch "ours-$id-$e-$s-a" "$s" "$F" --eps "$e" --evaluations 2; done
            # shellcheck disable=SC2046,SC2086
            for s in $(reversed $SPLITS); do ours_launch "ours-$id-$e-$s-b" "$s" "$F" --eps "$e" --evaluations 2; done
            # The device path beside the host's (Helmholtz CH7.6).
            # shellcheck disable=SC2086
            for s in $DEVICE_SPLITS; do device_launch "dev-$id-$e-$s-a" "$s" "$e"; done
            # shellcheck disable=SC2046,SC2086
            for s in $(reversed $DEVICE_SPLITS); do device_launch "dev-$id-$e-$s-b" "$s" "$e"; done
        fi
        if [[ ",$runs," == *,t1,* ]]; then
            local l
            for l in a b; do ours_launch "ours-$id-$e-1x1-$l" 1x1 "$F" --eps "$e" --evaluations 2; done
        fi
        # Ours' memory per node (Helmholtz CH9.1a2a): one untimed launch per split with the sampler.
        if [[ ",$runs," == *,memory,* ]]; then
            # shellcheck disable=SC2086
            for s in $SPLITS; do
                ours_launch "mem-$id-$e-$s" "$s" "$F" --eps "$e" --evaluations 2 --node-memory "$MEMORY_MS"
            done
        fi
        if [[ ",$runs," == *,rustfft,* ]]; then
            # shellcheck disable=SC2086
            local phi
            for s in $SPLITS; do
                for phi in product rustfft; do
                    ours_launch "fft-$id-$e-$s-$phi-a" "$s" "$F_RUSTFFT" --eps "$e" --evaluations 2 --phi-step "$phi"
                done
            done
            # shellcheck disable=SC2046,SC2086
            for s in $(reversed $SPLITS); do
                for phi in rustfft product; do
                    ours_launch "fft-$id-$e-$s-$phi-b" "$s" "$F_RUSTFFT" --eps "$e" --evaluations 2 --phi-step "$phi"
                done
            done
        fi
    done
}

# `matched <stage> <threads>`: FMM3D at the row's matched eps (time-eps.txt), launches a and b in
# opposite build orders, then `errors` over every run into <stage>-<id>.md.
matched() {
    local stage=$1 threads=$2 list=$out/time-eps.txt runs_ labels="" tokens="" run b e t launch_ reps
    [ -f "$list" ] || [ -n "${DRY_RUN:-}" ] || { note "$id $stage: no $list (stage eps)"; return; }
    reps=$(repeat)
    runs_=$([ -f "$list" ] && awk -v id="$id" '$1 == id { print $2 ":" $3 }' "$list")
    [ -n "$runs_" ] || return 0
    for launch_ in a b; do
        # shellcheck disable=SC2086
        [ "$launch_" = b ] && runs_=$(reversed $runs_)
        for run in $runs_; do
            b=${run%%:*} e=${run#*:}
            for t in ${e//,/ }; do
                driver "$stage-$id-$b-$launch_-$t" "$out/$stage/$id-$b-$launch_" "$b" "$threads" "$t" "$reps"
            done
            labels="$labels,$b-$launch_=$out/$stage/$id-$b-$launch_"
            tokens="$tokens,$e"
        done
    done
    tokens=$(echo "${tokens#,}" | tr , '\n' | awk '!seen[$0]++' | paste -sd, -)
    errors "$out/$stage-$id.md" "${labels#,}" "$tokens"
}

do_time() { matched time "$cores"; }
do_t1() { matched t1 1; }
# `timed_build <build>`: the CH6.2d timed build of an untimed one.
timed_build() { if [ "$1" = fastker ]; then echo fastker-timed; else echo timed; fi; }

do_levels() {
    local list=$out/time-eps.txt reps b tb e t labels="" tokens=""
    [ -f "$list" ] || [ -n "${DRY_RUN:-}" ] || { note "$id levels: no $list (stage eps)"; return; }
    reps=$(repeat)
    for b in $builds; do
        tb=$(timed_build "$b")
        e=$([ -f "$list" ] && awk -v id="$id" -v b="$b" '$1 == id && $2 == b { print $3 }' "$list")
        [ -n "$e" ] || continue
        for t in ${e//,/ }; do driver "levels-$id-$tb-$t" "$out/levels/$id-$tb" "$tb" "$cores" "$t" "$reps"; done
        labels="$labels,$tb=$out/levels/$id-$tb" tokens="$tokens,$e"
    done
    [ -n "$labels" ] || return 0
    tokens=$(echo "${tokens#,}" | tr , '\n' | awk '!seen[$0]++' | paste -sd, -)
    errors "$out/levels-$id.md" "${labels#,}" "$tokens"
}

do_cross() {
    local first=${builds%% *} b ref dir labels="" e
    dir=$(build_dir "$first")
    driver "cross-$id-reference-$first-$REFERENCE" "$dir/ref" "$first" "$cores" "$REFERENCE" 1 1
    # The reference in the first label's prefix, as `compare --reference` reads it.
    ref=$out/cross/$id-$first
    if [ -z "${DRY_RUN:-}" ]; then
        ln -sf "$dir/ref-$REFERENCE.out" "$ref-$REFERENCE.out"
        ln -sf "$dir/ref-$REFERENCE.full.out" "$ref-$REFERENCE.full.out"
        grep "helmholtz:" "$dir/ref.log" | grep -F "$REFERENCE" | tail -1 >> "$ref.log"
    fi
    for b in $builds; do
        for e in ${eps//,/ }; do driver "cross-$id-$b-$e" "$out/cross/$id-$b" "$b" "$cores" "$e" 1 1; done
        labels="$labels,$b=$out/cross/$id-$b"
    done
    ours_launch "cross-$id" "$CROSS_SPLIT" "$F" --eps "$eps" --fmm3d "${labels#,}" --reference "$REFERENCE"
    [ -n "${DRY_RUN:-}" ] || rm -f "$out/cross/$id"-*.full.out
}

# `do_boxes [prefix]`: the boxes launches, named <prefix>boxes-<id>-<ε> (the dry run's `dry-<id>-boxes-<ε>`).
do_boxes() {
    local e launcher n
    launcher=$(mpi 1 "$cores")
    for e in ${eps//,/ }; do
        n=boxes-$id-$e
        [ "${1:-}" = dry ] && n=dry-$id-boxes-$e
        # shellcheck disable=SC2086
        launch "$n" "$out/$n.md" $launcher "$X" --m2l defaults --pruning default \
            --study "${BOXES_STUDY:-levels,m2l}" --refine 8 --refine-faces --worst 8 --reference-cache "$FMM3D_STORE/boxes" \
            --threads "$cores" --workload "$workload" --kd "$kd" --kim "$kim" --density "$density" --eps "$e"
    done
}

# The dry run: each kind of launch at the row's first and last ε (module documentation).
do_dry() {
    local lo hi b dir e
    lo=${eps%%,*} hi=${eps##*,}
    if [[ ",$runs," == *,node,* ]] || [[ ",$runs," == *,cross,* ]]; then
        for e in $lo $hi; do ours_launch "dry-$id-ours-$e-$DRY_SPLIT" "$DRY_SPLIT" "$F" --eps "$e" --evaluations 2; done
        local s
        for s in $DEVICE_SPLITS; do
            for e in $lo $hi; do
                device_launch "dry-$id-dev-$e-$s" "$s" "$e"
            done
        done
        for b in $builds; do
            dir=$(build_dir "$b")
            import "$dir" "$b"
            local count=0 g pre
            for g in ${GRID//,/ }; do held "$dir/grid" "$g" && count=$((count + 1)); done
            note "held $id $b $count of $(echo "${GRID//,/ }" | wc -w | tr -d ' ')"
            # Measured either way: into the store where it lacks the point, else apart (dry/).
            for e in ${GRID%%,*} ${GRID##*,}; do
                pre=$dir/grid
                held "$pre" "$e" && pre=$out/dry/$id-$b
                driver "dry-$id-grid-$b-$e" "$pre" "$b" "$cores" "$e" 1
            done
        done
    fi
    if [[ ",$runs," == *,t1,* ]]; then
        for e in $lo $hi; do
            ours_launch "dry-$id-ours-$e-1x1" 1x1 "$F" --eps "$e" --evaluations 2
            for b in $builds; do driver "dry-$id-t1-$b-$e" "$out/t1/dry-$id-$b" "$b" 1 "$e" "$(repeat)"; done
        done
    fi
    if [[ ",$runs," == *,cross,* ]]; then
        dir=$(build_dir "${builds%% *}")
        held "$dir/ref" "$REFERENCE" && [ -f "$dir/ref-$REFERENCE.full.out" ] &&
            note "held $id reference ${builds%% *}"
        driver "dry-$id-reference-${builds%% *}-$REFERENCE" "$dir/ref" "${builds%% *}" "$cores" "$REFERENCE" 1 1
        # The crosscheck's FMM3D calls write full outputs: one at the first ε, apart, then removed.
        driver "dry-$id-full-${builds%% *}-$lo" "$out/dry/$id-full" "${builds%% *}" "$cores" "$lo" 1 1
        [ -n "${DRY_RUN:-}" ] || rm -f "$out/dry/$id-full"-*.full.out
    fi
    if [[ ",$runs," == *,levels,* ]]; then
        for b in $builds; do
            for e in $lo $hi; do
                driver "dry-$id-levels-$(timed_build "$b")-$e" "$out/levels/dry-$id-$(timed_build "$b")" \
                    "$(timed_build "$b")" "$cores" "$e" 1
            done
        done
    fi
    if [[ ",$runs," == *,memory,* ]]; then
        for e in $lo $hi; do
            ours_launch "dry-$id-mem-$e-$DRY_SPLIT" "$DRY_SPLIT" "$F" --eps "$e" --evaluations 2 --node-memory "$MEMORY_MS"
        done
    fi
    if [[ ",$runs," == *,rustfft,* ]]; then
        for e in $lo $hi; do
            ours_launch "dry-$id-fft-$e-$DRY_SPLIT" "$DRY_SPLIT" "$F_RUSTFFT" --eps "$e" --evaluations 2 --phi-step rustfft
        done
    fi
    if [[ ",$runs," == *,boxes,* ]]; then
        local saved=$eps
        eps="$lo,$hi"
        do_boxes dry
        eps=$saved
    fi
}

# `row_of <id>`: the matrix's row <id> as `rows` prints it, whatever TIER and ROWS.
row_of() {
    local TIER ROWS="^$1\$"
    TIER=$(awk '{ sub(/#.*/, "") } NF >= 10 { print $1 }' "$MATRIX" | sort -u | paste -sd ' ' -)
    rows any | head -n 1
}

# `do_trace`: the trace stage (module documentation).
do_trace() {
    local list=$out/trace.txt tid tkind tbuild teps tours tsplit rest found threads tb
    local rid rcase rcharges rsources reps rruns rbuilds launched=" "
    [ -f "$list" ] || { note "trace: no $list (ch9-1c-tables.py flagged)"; return; }
    while read -r tid tkind tbuild teps tours tsplit rest; do
        case "$tid" in '' | '#'*) continue ;; esac
        [ -n "$tsplit" ] || { note "trace: skipped a short line of $list ($tid $tkind $tbuild $teps $tours)"; continue; }
        found=$(row_of "$tid")
        read -r rid rcase rcharges rsources reps rruns rbuilds <<< "$found"
        [ -n "$rid" ] || { note "trace: $tid is no row of this machine's matrix"; continue; }
        parse "$rid" "$rcase" "$rcharges" "$rsources" "$rruns"
        problem || continue
        tb=$(timed_build "$tbuild")
        threads=$cores
        [ "$tkind" = t1 ] && threads=1
        driver "trace-$id-$tkind-$tb-$teps" "$out/levels/trace-$id-$tkind-$tb" "$tb" "$threads" "$teps" 1
        # Ours once per case and ε (both matches of a case may be listed).
        [[ "$launched" == *" trace-$id-$tkind-$tours "* ]] && continue
        launched="$launched trace-$id-$tkind-$tours "
        ours_launch "trace-$id-$tkind-$tours" "$tsplit" "$F" --eps "$tours" --evaluations 2
    done < "$list"
}

# `laplace_row <prefix> <id> <case> <eps> <builds>`: one Laplace row (Helmholtz CH9.1a2b2; the H4 gate's B14,
# B15), `laplace:<dist>:<n>[/<density>]` at the degrees of its eps column (`p8,p12`): ours by tools/scaling/run.sh
# t9-fmm3d under the library's defaults (T9_STRATEGY=auto) into <out>/laplace-<id>, then FMM3D's problems, sweep,
# match and timed launches by tools/fmm3d/run.sh into <out>/laplace-<id>-fmm3d (the problem files in the store's
# problems-laplace/), each one launch: <prefix><id>-laplace-ours and -fmm3d (prefix `dry-` in the dry run).
laplace_row() {
    local prefix=$1 lid=$2 lcase=$3 leps=$4 lbuilds=$5 spec rest dist n density=random ps dir
    spec=${lcase#laplace:} dist=${spec%%:*} rest=${spec#*:} n=${rest%%/*}
    [[ "$rest" == */* ]] && density=${rest#*/}
    ps=$(echo "$leps" | tr ',' ' ' | sed 's/p//g')
    dir=$out/laplace-$lid
    launch "${prefix}$lid-laplace-ours" "$dir-ours.log" env T9_DISTS="$dist" T9_NS="$n" T9_PS="$ps" \
        T9_DENSITY="$density" T9_STRATEGY=auto OUT="$dir" bash "$root/tools/scaling/run.sh" t9-fmm3d
    launch "${prefix}$lid-laplace-fmm3d" "$dir-fmm3d.log" env DISTS="$dist" NS="$n" PS="$ps" \
        DENSITY="$density" OURS="$dir" OUT="$dir-fmm3d" PROBLEMS="$FMM3D_STORE/problems-laplace" \
        FMM3D_ROOT="$FMM3D_ROOT" VARIANTS="${lbuilds//,/ }" bash "$root/tools/fmm3d/run.sh" problems sweep match time
    [ -n "${DRY_RUN:-}" ] || [ -s "$dir-fmm3d/matched.txt" ] || note "$lid: laplace: FMM3D matched no eps to ours"
}

# `do_laplace <prefix>`: every chosen row of Laplace's.
do_laplace() {
    local lid lcase leps lbuilds
    while read -r lid lcase _ _ leps _ lbuilds; do
        laplace_row "$1" "$lid" "$lcase" "$leps" "$lbuilds"
    done < <(rows laplace)
}

stage() {
    case "$1" in
    problems) each any do_problems ;;
    grid) each node do_grid ;;
    ours) each any do_ours ;;
    eps)
        [ -n "${DRY_RUN:-}" ] && { echo "eps: python3 $root/tools/helmholtz/ch9-1-tables.py eps $out"; return; }
        python3 "$root/tools/helmholtz/ch9-1-tables.py" eps "$out" --matrix "$MATRIX" --tier "$TIER" \
            --rows "${ROWS:-.}" --machine "$MACHINE" --grid-dir "${GRID_DIR:-$out}" ${EPS:+--eps "$EPS"} \
            > "$out/time-eps.txt" \
            2>> "$out/eps.err" ||
            note "eps: exit $?"
        ;;
    time) each node do_time ;;
    t1) each t1 do_t1 ;;
    cross) each cross do_cross ;;
    levels) each levels do_levels ;;
    boxes) each boxes do_boxes ;;
    dry)
        each any do_dry
        do_laplace dry-
        ;;
    laplace) do_laplace "" ;;
    trace) do_trace ;;
    tier)
        local part parts="problems grid ours eps time t1 cross levels boxes laplace"
        [ -z "${GRID_DIR:-}" ] || parts=${parts/grid /}
        for part in $parts; do stage "$part"; done
        ;;
    *)
        echo "ch9-1-runs.sh: unknown stage $1 (problems grid ours eps time t1 cross levels boxes laplace dry tier trace)" >&2
        exit 2
        ;;
    esac
}

if [ -z "$FMM3D_ROOT" ] && [ -z "${DRY_RUN:-}" ]; then
    echo "ch9-1-runs.sh: FMM3D_ROOT is not set" >&2
    exit 2
fi
[ -f "$MATRIX" ] || { echo "ch9-1-runs.sh: no matrix $MATRIX" >&2; exit 2; }
if [ "$NODES" != 1 ]; then
    case "$NODES" in
    *[!0-9]* | '' | 0) echo "ch9-1-runs.sh: NODES=$NODES is not a positive count" >&2; exit 2 ;;
    esac
    for s in "$@"; do
        case "$s" in
        problems | ours) ;;
        *) echo "ch9-1-runs.sh: NODES=$NODES runs the stages problems and ours only, not $s" >&2; exit 2 ;;
        esac
    done
    # shellcheck disable=SC2086 # the splits are words
    for s in $SPLITS; do
        if [ "$slurm" != 1 ] || [ $((${s%x*} % (2 * NODES))) -ne 0 ]; then
            echo "ch9-1-runs.sh: NODES=$NODES needs Slurm and every split's ranks a multiple of $((2 * NODES)) ($s)" >&2
            exit 2
        fi
    done
fi
for s in "$@"; do
    note "=== $(date '+%Y-%m-%d %H:%M:%S') stage $s, tiers $TIER, rows ${ROWS:-all}, machine $MACHINE on" \
        "$(hostname), job ${SLURM_JOB_ID:-none}, $cores cores, nodes $NODES, splits $SPLITS${DEVICE_SPLITS:+, device splits $DEVICE_SPLITS ($DEVICE_BACKEND)}, source $(git -C "$root" rev-parse --short HEAD 2> /dev/null || head -n 1 "$root/.source-revision" 2> /dev/null)"
    rows_a2
    stage "$s"
done
