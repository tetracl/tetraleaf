#!/bin/bash
# tools/helmholtz/tasks/ch9-0c2a-runs.sh: the machine runs of Helmholtz CH9.0c2a (docs/helmholtz/tasks/CH9.0c2a.md), the
# FMM's dipole P2P on the SIMD kernels, from the repository root after
# `cargo build --release -p tetraleaf-validate --example helmholtz_fmm3d --example helmholtz_dipole_p2p`, and the same
# `helmholtz_fmm3d` built from `main` at this branch's merge base in a tree and target directory of its own (REFERENCE,
# its path): CH9.0b2's path, the defaults with the reference dipole P2P, on the same machine class, tree and leaves.
#
#     REFERENCE=<main's helmholtz_fmm3d> tools/helmholtz/tasks/ch9-0c2a-runs.sh <out-dir> <stage…>
#
# (`--p2p reference` is not the comparison: it takes the scalar kernel's class, x86's, so on NEON and AVX2 it builds
# another tree.)
#
# Stages:
#   accuracy  CH9.0b2's stages (STAGES, default "w1 w1-normal w3"; MAX_W1_KD passes through) twice through
#             tools/helmholtz/tasks/ch9-0b2-runs.sh under the defaults: this branch's binary (the kernels) into
#             <out-dir>/auto, REFERENCE (the reference dipole P2P) into <out-dir>/reference. Accuracy only:
#             ch9-0b2-runs.sh's launches, nothing read as a time.
#   avx2      CASES (default: CH9.0b2's eight AVX2 cases, its report §3) once more with `--p2p avx2` (AVX2's class on an
#             AVX-512 machine), suffix `-avx2`, in both directories, after `accuracy` (their `.args`).
#   pairs     `helmholtz_dipole_p2p` (one thread; the cost per pair against the reference and the charges' kernels)
#             into <out-dir>/pairs.md.
#   fmm       W1 at kD 100, ε 10⁻⁶, `--sources dipoles` with complex moments (`fmm-complex`) and real ones
#             (`fmm-real`): `helmholtz_fmm3d compare --settings defaults --evaluations 3`, A = this branch's binary
#             (the kernels), B = REFERENCE, in A B B A A B, one setting per launch, into
#             <out-dir>/fmm/<case>-<A|B>.<n>.md. Timed: never on the M6.
# SPLIT (ranks x threads; default 4x10 under Slurm, 1x6 on macOS, else 8x9), GATE=1 (the quiet gate of ch8-6-runs.sh, for a shared
# machine such as locust), TIMEOUT (per timed launch, default 3600 s) and DRY_RUN (print the launches) pass through.
# On Kathleen inside a job, <out-dir> outside the synced tree, for example
#
#     tools/kathleen/submit.sh --time=08:00:00 --exclude=node-c11b-004,node-c11b-013 -- run.sbatch \
#         'tools/helmholtz/tasks/ch9-0c2a-runs.sh /scratch/scratch/ucahtbe/fmm/runs/ch9-0c2a/kathleen accuracy avx2 pairs fmm'
#
# `tools/helmholtz/tasks/ch9-0c2a-tables.py` reads the outputs.
set -u
out=$1
shift
mkdir -p "$out"
out=$(cd "$out" && pwd)
here=$(cd "$(dirname "$0")" && pwd)
target=${CARGO_TARGET_DIR:-target}
fmm3d=$target/release/examples/helmholtz_fmm3d
pairs=$target/release/examples/helmholtz_dipole_p2p
reference=${REFERENCE:?REFERENCE names the helmholtz_fmm3d of main}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 \
    BLIS_NUM_THREADS=1 RAYON_NUM_THREADS=1
TIMEOUT=${TIMEOUT:-3600}
QUIET=${QUIET:-150}
gate=false
[ "${GATE:-0}" = 1 ] && gate=true
# CH9.0b2's eight AVX2 cases (its report §3: the worst of NEON and AVX-512 and the worst of each kind of k), as
# ch9-0b2-runs.sh names them.
worst='w1-kd30-dipoles-random w1-kd30-real-dipoles-random w1-kd100-dipoles-random w1-kd100-real-dipoles-random
w1-kd500-dipoles-random w1-kd500+10i-constant-real-dipoles-normal w3-n100000-kd100-real-dipoles-random
w3-n100000-kdi1-real-dipoles-random'

if [ -n "${SLURM_JOB_ID:-}" ]; then
    split=${SPLIT:-4x10}
    ranks=${split%x*} threads=${split#*x}
    launch=(mpirun --report-bindings --map-by "ppr:$((ranks / 2)):socket:PE=$threads" --bind-to core -n "$ranks")
elif [ "$(uname)" = Darwin ]; then
    export HWLOC_COMPONENTS=${HWLOC_COMPONENTS--darwin}
    split=${SPLIT:-1x6}
    ranks=${split%x*} threads=${split#*x}
    launch=(mpirun --mca btl_tcp_if_include lo0 --mca oob_tcp_if_include lo0 --bind-to none
        --host "localhost:$((ranks * threads))" --map-by slot -n "$ranks")
else
    split=${SPLIT:-8x9}
    ranks=${split%x*} threads=${split#*x}
    launch=(mpirun --map-by "slot:PE=$threads" --bind-to core -n "$ranks")
fi

# The CPU percentage of every process outside this script's process group, but ps itself, this user's FMM examples
# and Open MPI 5's launcher daemons (ch8-6-runs.sh's `others`).
group=$(ps -o pgid= -p $$ | tr -d ' ')
others() {
    ps -A -o %cpu=,pgid=,user=,comm= | awk -v me="$group" -v user="$(id -un)" \
        '$2 != me && $4 !~ /(^| |\/)ps$/ &&
         !($3 == user && $4 ~ /^(helmholtz_|prterun|prted)/) { s += $1 } END { printf "%d", s }'
}

if [ -z "${DRY_RUN:-}" ]; then
    {
        echo "# $(date '+%Y-%m-%d %H:%M:%S') $(hostname) job ${SLURM_JOB_ID:-none} nodes ${SLURM_JOB_NODELIST:-$(hostname)} split $split"
        echo "# this binary: $fmm3d ($(git describe --always --dirty 2> /dev/null || head -n 1 .source-revision 2> /dev/null))"
        echo "# REFERENCE: $reference ($(git -C "$(dirname "$reference")" describe --always 2> /dev/null ||
            head -n 1 "${reference%/target/*}/.source-revision" 2> /dev/null))"
        uname -r
        uptime
    } >> "$out/env.txt"
fi

# `timed <name> <binary> <arguments…>`: one launch of `compare`, numbered by the earlier launches of <name>.
timed() {
    local name=$1 binary=$2 n=1
    shift 2
    mkdir -p "$out/fmm"
    while [ -e "$out/fmm/$name.$n.md" ]; do n=$((n + 1)); done
    local command=("${launch[@]}" "$binary" compare "$@" --threads "$threads")
    if [ -n "${DRY_RUN:-}" ]; then
        echo "$name.$n: ${command[*]}"
        return 0
    fi
    if $gate; then
        while [ "$(others)" -gt "$QUIET" ]; do sleep 10; done
    fi
    {
        echo "# $(date '+%Y-%m-%d %H:%M:%S') $(hostname) job ${SLURM_JOB_ID:-none}"
        echo "# load: $(uptime)"
        echo "# ${command[*]}"
    } > "$out/fmm/$name.$n.log"
    timeout "$TIMEOUT" "${command[@]}" < /dev/null > "$out/fmm/$name.$n.md" 2>> "$out/fmm/$name.$n.log"
    echo "fmm/$name.$n: exit $?" | tee -a "$out/runs.log"
}

for stage in "$@"; do
    if [ "$(uname)" = Darwin ] && { [ "$stage" = pairs ] || [ "$stage" = fmm ]; } && [ -z "${DRY_RUN:-}" ]; then
        echo "stage $stage is timed: never on the development Mac (root CLAUDE.md)" >&2
        exit 2
    fi
    echo "=== $(date '+%Y-%m-%d %H:%M:%S') stage $stage ($split)" | tee -a "$out/runs.log"
    case $stage in
    accuracy)
        # shellcheck disable=SC2086 # STAGES is words
        SPLIT=$split BIN=$fmm3d "$here/ch9-0b2-runs.sh" "$out/auto" ${STAGES:-w1 w1-normal w3}
        # shellcheck disable=SC2086 # as above
        SPLIT=$split BIN=$reference "$here/ch9-0b2-runs.sh" "$out/reference" ${STAGES:-w1 w1-normal w3}
        ;;
    avx2)
        for side in auto reference; do
            binary=$fmm3d
            [ "$side" = reference ] && binary=$reference
            SPLIT=$split BIN=$binary CASES=${CASES:-$worst} SUFFIX=-avx2 AGAIN='--p2p avx2' \
                "$here/ch9-0b2-runs.sh" "$out/$side" again
        done
        ;;
    pairs)
        if [ -n "${DRY_RUN:-}" ]; then
            echo "pairs: $pairs > $out/pairs.md"
        else
            if $gate; then
                while [ "$(others)" -gt "$QUIET" ]; do sleep 10; done
            fi
            "$pairs" > "$out/pairs.md" 2> "$out/pairs.log"
            echo "pairs: exit $?" | tee -a "$out/runs.log"
        fi
        ;;
    fmm)
        for charges in complex real; do
            problem=(--workload w1 --kd 100 --charges "$charges" --moments random --sources dipoles
                --settings defaults --eps 1e-6 --evaluations 3)
            for setting in A B B A A B; do
                if [ "$setting" = A ]; then
                    timed "fmm-$charges-A" "$fmm3d" "${problem[@]}"
                else
                    timed "fmm-$charges-B" "$reference" "${problem[@]}"
                fi
            done
        done
        ;;
    *)
        echo "unknown stage $stage (accuracy, avx2, pairs, fmm)" >&2
        exit 2
        ;;
    esac
done
