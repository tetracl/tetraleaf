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
#   groups  CH9.2b's group sizes: for each `vg,vgg` of VG_SETS (default `4,2 8,4 8,8`), sets every vector ISA's
#           `HELMHOLTZ_VG`, `YUKAWA_VG` to vg and `HELMHOLTZ_VG_GRADIENT`, `YUKAWA_VG_GRADIENT` to vgg in the tree's
#           `tetraleaf-simd/src/arch/{neon,avx2,avx512}.rs` (IN PLACE: run it only in a synced copy, which the next
#           sync restores; the files are restored at the end), builds `p2p_blocks` and runs it on one core
#           (`taskset -c 2` on Linux) per ISA of ISAS (default the machine's: avx512 avx2 on x86_64, neon on
#           aarch64) at BLOCK_SOURCES (default 64,1728): groups-<vg>-<vgg>-<isa>.md. One launch per setting, in
#           order, each its own build: a screen for differences far above code placement's ±5–13 % (CH9.2b's
#           were 1.3–2.5×), not a reading of a few per cent. The files are restored on any exit (a trap)
#   v8      CH9.2b's reruns of the `v8-*` rows (`v8-w1-100`, `v8-w1-500`, `v8-w3-100`) as CH9.1d1's step `c` ran
#           them: `tools/helmholtz/ch9-1-runs.sh <out-dir> problems ours` at T3, REPEAT 1, launches a and b, at
#           V8_SPLITS (default on Kathleen `4x10 1x40`, CH9.1d1's; elsewhere `4x18`, locust's cut of 2026-12-18), after
#           copying the campaign's FMM3D times (CAMPAIGN: `time/`, `time-eps.txt`, `time-v8-*.md`; on Kathleen default
#           runs/ch9-1d/c) into <out-dir>, so that `ch9-1c-tables.py` sets ours beside them and `versus` beside the
#           campaign's ours; other settings pass through (GATE=1 on locust)
#   one     the m = 1 rows of the same cases (`w1-100`, `w1-500`, `w3-100`), ours only (`problems ours`), at T3 and
#           V8_SPLITS: our m = 8 evaluation ÷ m = 1's on one build (the review of CH9.2b)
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

do_groups() {
    local files=(tetraleaf-simd/src/arch/neon.rs tetraleaf-simd/src/arch/avx2.rs tetraleaf-simd/src/arch/avx512.rs)
    local isas=${ISAS:-} saved g vg vgg isa pin=
    if [ -z "$isas" ]; then
        case $(uname -m) in
        x86_64) isas="avx512 avx2" ;;
        *) isas=neon ;;
        esac
    fi
    [ "$(uname)" = Linux ] && pin="taskset -c 2"
    saved=$(mktemp -d)
    cp "${files[@]}" "$saved/"
    # Restore the constants whatever ends the stage, so that no later build takes them.
    # shellcheck disable=SC2064
    trap "cp '$saved'/neon.rs '$saved'/avx2.rs '$saved'/avx512.rs tetraleaf-simd/src/arch/ && rm -rf '$saved'" EXIT
    for g in ${VG_SETS:-4,2 8,4 8,8}; do
        vg=${g%,*} vgg=${g#*,}
        for f in "${files[@]}"; do
            sed -i.bak -E "s/^(pub\(crate\) const (HELMHOLTZ|YUKAWA)_VG: usize = )[0-9]+;/\1$vg;/;
                s/^(pub\(crate\) const (HELMHOLTZ|YUKAWA)_VG_GRADIENT: usize = )[0-9]+;/\1$vgg;/" "$f" && rm -f "$f.bak"
        done
        grep -h "_VG.*: usize" "${files[@]}" | sort | uniq -c >> "$out/runs.log"
        cargo build --release -p tetraleaf-validate --example p2p_blocks >> "$out/build.log" 2>&1 || {
            note "groups $g: build failed"
            continue
        }
        for isa in $isas; do
            # Word splitting of the pinning prefix is intended.
            # shellcheck disable=SC2086
            $pin "$target/p2p_blocks" --isa "$isa" --sources "${BLOCK_SOURCES:-64,1728}" > "$out/groups-$vg-$vgg-$isa.md"
            note "groups $g $isa exit $?"
        done
    done
    cp "$saved"/neon.rs "$saved"/avx2.rs "$saved"/avx512.rs tetraleaf-simd/src/arch/
    rm -rf "$saved"
    trap - EXIT
}

do_v8() {
    local here splits campaign
    here=$(CDPATH='' cd -- "$(dirname -- "$0")" && pwd)
    if [ -n "${SLURM_JOB_ID:-}" ]; then
        splits=${V8_SPLITS:-4x10 1x40}
        campaign=${CAMPAIGN:-${TETRALEAF_KATHLEEN_ROOT:-/scratch/scratch/ucahtbe/fmm}/runs/ch9-1d/c}
    else
        splits=${V8_SPLITS:-4x18}
        campaign=${CAMPAIGN:?CAMPAIGN, the out-dir of the campaign with its FMM3D times}
    fi
    if ! { cp -r "$campaign/time" "$out/" && cp "$campaign"/time-v8-*.md "$out/"; }; then
        note "v8: no FMM3D times in $campaign"
        return 1
    fi
    [ -f "$campaign/time-eps.txt" ] && cp "$campaign/time-eps.txt" "$out/"
    note "v8: splits $splits, FMM3D's times from $campaign"
    EPS=T3 TIER='1 2 3 4 5 6' ROWS='^(v8-w1-100|v8-w1-500|v8-w3-100)$' REPEAT=1 SPLITS=$splits \
        "$here/../ch9-1-runs.sh" "$out" problems ours
}

do_one() {
    local here splits
    here=$(CDPATH='' cd -- "$(dirname -- "$0")" && pwd)
    if [ -n "${SLURM_JOB_ID:-}" ]; then
        splits=${V8_SPLITS:-4x10 1x40}
    else
        splits=${V8_SPLITS:-4x18}
    fi
    EPS=T3 TIER='1 2 3 4 5 6' ROWS='^(w1-100|w1-500|w3-100)$' REPEAT=1 SPLITS=$splits \
        "$here/../ch9-1-runs.sh" "$out" problems ours
}

for stage in "$@"; do
    case $stage in
    levels) do_levels ;;
    groups) do_groups ;;
    v8) do_v8 ;;
    one) do_one ;;
    *) echo "ch9-2-runs.sh: unknown stage $stage (levels groups v8 one)" >&2 && exit 1 ;;
    esac
done
