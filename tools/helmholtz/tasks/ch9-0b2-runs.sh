#!/bin/bash
# tools/helmholtz/tasks/ch9-0b2-runs.sh: the machine runs of Helmholtz CH9.0b2 (docs/helmholtz/tasks/CH9.0b2.md),
# the host FMM's dipoles on W1 and W3 under the library's defaults, accuracy only (nothing here is
# timed), from the repository root:
#
#     tools/helmholtz/tasks/ch9-0b2-runs.sh <out-dir> <stage…>
#
# after `cargo build --release -p tetraleaf-validate --example helmholtz_fmm3d`. On the M6
# `MAX_W1_KD=300 tools/helmholtz/tasks/ch9-0b2-runs.sh <out-dir> w1 w1-normal w3 fmm3d`; on Kathleen inside a
# job, <out-dir> outside the synced tree, for example
#
#     tools/kathleen/submit.sh --time=06:00:00 --exclude=node-c11b-004,node-c11b-013 -- run.sbatch \
#         'tools/helmholtz/tasks/ch9-0b2-runs.sh /scratch/scratch/ucahtbe/fmm/runs/ch9-0b2/avx512 w1 w1-normal w3'
#
# Every launch is `helmholtz_fmm3d compare --settings defaults` (`Case::defaults`, every builder setting
# the library's) at ε 10⁻³, 10⁻⁶ and 10⁻⁸ (one oracle), gradients on, 1,000 samples, `--sources dipoles`
# (SOURCES), one file `helmholtz-<case>.md` named as `tools/fmm3d/run.sh` names its cases (so that
# `common.compare_case` reads both), the case's arguments in `<case>.args`.
# Stages:
#   w1         W1 (§9.1's N) at real kD 10, 30, 100, 300, 500 (up to MAX_W1_KD); complex kD 10, 100, 500
#              (up to MAX_W1_KD) × Im kD 1, 10, 30; imaginary on w1:100000 at κD 1, 10, 100; random moments,
#              real and complex
#   w1-normal  the same k with `--moments normal --density constant --charges real`: the double layer of
#              constant density on W1's sphere, real moments
#   w3         W3 resolved at kD 10 and 30; w3:100000 (under-resolved) at kD 100, 300, 500 and at the nine
#              complex k; imaginary on w3:100000 at κD 1, 10, 100; random moments, real and complex
#   fmm3d      `tools/fmm3d/run.sh helmholtz` (H_SOURCES=dipoles, H_SETTINGS=defaults, complex moments, FMM3D
#              default at the same eps and at 10⁻¹² for the crosscheck): W1 at kD 10, 100, 100 + 10i,
#              w1:100000 at κD 10, W3 at kD 30, w3:100000 at kD 100 (into <out-dir>/fmm3d)
#   again      the cases named in CASES (their file names without `helmholtz-` and `.md`) once more, with
#              SUFFIX in the name and AGAIN's arguments added: for example
#              `CASES='w1-kd500+30i' SUFFIX=-charges AGAIN='--sources charges'` (a case outside ε against
#              the charges' error), or `SUFFIX=-avx2 AGAIN='--p2p avx2'` (AVX2's class on Kathleen)
# DRY_RUN (print the cases only), TIMEOUT (per launch, default 7200 s), SPLIT (ranks x threads; default
# 4x10 under Slurm, else 1xCORES, CORES 6 on macOS), SOURCES (default dipoles) and BIN pass through.
set -eu
out=$1
shift
mkdir -p "$out"
out=$(cd "$out" && pwd)
eps=1e-3,1e-6,1e-8
x=${BIN:-${CARGO_TARGET_DIR:-target}/release/examples/helmholtz_fmm3d}
max_w1_kd=${MAX_W1_KD:-500}
sources=${SOURCES:-dipoles}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 \
    BLIS_NUM_THREADS=1
if [ "$(uname)" = Darwin ]; then
    export HWLOC_COMPONENTS=${HWLOC_COMPONENTS--darwin}
    cores=${CORES:-6}
    split=${SPLIT:-1x$cores}
    ranks=${split%x*} threads=${split#*x}
    launch="mpirun --mca btl_tcp_if_include lo0 --mca oob_tcp_if_include lo0 --bind-to none \
--host localhost:$((ranks * threads)) --map-by slot -n $ranks"
elif [ -n "${SLURM_JOB_ID:-}" ]; then
    split=${SPLIT:-4x10}
    ranks=${split%x*} threads=${split#*x}
    launch="mpirun --report-bindings --map-by ppr:$((ranks / 2)):socket:PE=$threads --bind-to core -n $ranks"
else
    split=${SPLIT:-1x$(nproc)}
    ranks=${split%x*} threads=${split#*x}
    launch="mpirun --map-by slot:PE=$threads --bind-to core -n $ranks"
fi

# `one <workload> <kd as run.sh writes it> <charges> <moments> <density>`: one case of our FMM alone.
one() {
    local workload=$1 kd=$2 charges=$3 moments=$4 density=$5 kre kim name tag=''
    kre=$kd kim=0
    case "$kd" in
    i*) kre=0 kim=${kd#i} ;;
    *+*i) kre=${kd%%+*} kim=${kd#*+} kim=${kim%i} ;;
    esac
    if [ "$density" != random ]; then tag=-$density; fi
    if [ "$charges" = real ]; then tag=$tag-real; fi
    name=${workload//:/-n}-kd$kd$tag-$sources-$moments
    launch_case "$name" --workload "$workload" --kd "$kre" --kim "$kim" --charges "$charges" \
        --moments "$moments" --density "$density" --sources "$sources"
}

# `launch_case <name> <arguments…>`: `compare` at the three ε under the defaults, its arguments kept.
launch_case() {
    local name=$1 start=$SECONDS status=0
    shift
    if [ -n "${DRY_RUN:-}" ]; then
        echo "$name: $launch $x compare $* --settings defaults --eps $eps --threads $threads"
        return 0
    fi
    echo "$*" > "$out/$name.args"
    {
        echo "# $(date '+%Y-%m-%d %H:%M:%S') $(hostname)"
        echo "# load: $(uptime)"
        echo "# $launch $x compare $* --settings defaults --eps $eps --threads $threads"
    } > "$out/helmholtz-$name.log"
    # shellcheck disable=SC2086 # $launch is words
    timeout "${TIMEOUT:-7200}" $launch "$x" compare "$@" --settings defaults --eps "$eps" \
        --threads "$threads" < /dev/null > "$out/helmholtz-$name.md" 2>> "$out/helmholtz-$name.log" ||
        status=$?
    echo "$name: exit $status, $((SECONDS - start)) s, $(date +%T)" | tee -a "$out/runs.log"
}

# `complex_ks`: the nine complex kD, as run.sh writes them.
complex_ks() {
    local re im
    for re in 10 100 500; do
        for im in 1 10 30; do echo "$re+${im}i"; done
    done
}

# `w1 <charges> <moments> <density>`: the W1 stage's cases.
w1() {
    local charges=$1 moments=$2 density=$3 kd
    for kd in 10 30 100 300 500; do
        if [ "$kd" -le "$max_w1_kd" ]; then one w1 "$kd" "$charges" "$moments" "$density"; fi
    done
    for kd in $(complex_ks); do
        if [ "${kd%%+*}" -le "$max_w1_kd" ]; then one w1 "$kd" "$charges" "$moments" "$density"; fi
    done
    for kd in i1 i10 i100; do one w1:100000 "$kd" "$charges" "$moments" "$density"; done
}

# `w3 <charges>`: the W3 stage's cases.
w3() {
    local charges=$1 kd
    for kd in 10 30; do one w3 "$kd" "$charges" random random; done
    for kd in 100 300 500 $(complex_ks) i1 i10 i100; do one w3:100000 "$kd" "$charges" random random; done
}

# `again`: CASES once more with SUFFIX and AGAIN.
again() {
    local c args
    for c in ${CASES:?CASES names the cases}; do
        args=$(cat "$out/$c.args")
        # shellcheck disable=SC2086 # the kept arguments and AGAIN are words
        launch_case "$c${SUFFIX:?SUFFIX names the new files}" $args ${AGAIN:-}
    done
}

for stage in "$@"; do
    echo "=== $(date '+%Y-%m-%d %H:%M:%S') stage $stage ($split, $sources)" | tee -a "$out/runs.log"
    case $stage in
    w1) for c in complex real; do w1 "$c" random random; done ;;
    w1-normal) w1 real normal constant ;;
    w3) for c in complex real; do w3 "$c"; done ;;
    fmm3d)
        OUT=$out/fmm3d H_SETTINGS=defaults H_CHARGES=complex H_SOURCES=dipoles H_MOMENTS=random \
            H_T1_CASES='' H_EPS=$eps VARIANTS=default H_SPLIT=$split \
            H_CASES="w1@10 w1@100 w1@100+10i w1:100000@i10 w3@30 w3:100000@100" tools/fmm3d/run.sh helmholtz
        ;;
    again) again ;;
    *)
        echo "unknown stage $stage" >&2
        exit 2
        ;;
    esac
done
