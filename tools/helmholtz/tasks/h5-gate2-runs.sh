#!/bin/bash
# tools/helmholtz/tasks/h5-gate2-runs.sh: the machine runs of the H5 gate's second run
# (docs/helmholtz/gates/H5.md §0), accuracy only, under the default H5 closes with (CH5.4b2's term and
# the form at ε_l, CH5.5's range), from the repository root:
#
#     tools/helmholtz/tasks/h5-gate2-runs.sh <out-dir> <stage…>
#
# On Kathleen inside a job, <out-dir> outside the synced tree, for example
#
#     tools/kathleen/submit.sh --time=06:00:00 --exclude=node-c11b-004,node-c11b-013 -- run.sbatch \
#         'tools/helmholtz/tasks/h5-gate2-runs.sh /scratch/scratch/ucahtbe/fmm/runs/h5-gate2/avx512 fmm3d-x86'
#
# on locust `tools/gh200/remote.sh 'tools/helmholtz/tasks/h5-gate2-runs.sh /data/ucahtbe/runs/h5-gate2/neon
# fmm3d-neon'`, and on the M6 `tools/helmholtz/tasks/h5-gate2-runs.sh <out-dir> boxes` after
# `cargo build --release -p tetraleaf-validate --example helmholtz_boxes`.
# Stages:
#   fmm3d-neon  `tools/fmm3d/run.sh helmholtz` (README.md there) under the library's defaults
#               (`H_SETTINGS=defaults`), §9.1's complex charges, the constant density, D1's six ε, FMM3D
#               default at the same eps and at 10⁻¹² for the full-target crosscheck (the measure of §9.1
#               as defined): W1 (§9.1's N) at 500 + 7i (the first run's M28 case), 300 + 10i, 300 + 30i
#               and 500 + 100i (CH5.4b2's NEON runs above ε over its "all targets"; review 2026-12-08,
#               B27), W2 (§9.1's N) at 500 + 0.1i (CH5.3's worst box; B28)
#   fmm3d-x86   the same on W2 at 500 + 0.1i, W1 at 500 + 7i and W1 at 30 + 1000i (CH5.5's fix at §9.1's
#               N on x86; B29), at run.sh's split (4 × 10 under Slurm)
#   boxes       the first run's §1.7 matrix under the new default: `helmholtz_boxes` (BIN), W3 and W4's
#               sphere, Plummer sphere and clusters at 10⁵ points, `--m2l defaults --pruning default`,
#               complex charges, both densities, D1's six ε; W3 at Re kD 10, 30, 100, 300, 500 × Im kD
#               1, 10, 30, 100, 300, W4 at Re kD 3, 30, 100 × Im kD 1, 10, 30, 100 (122 launches)
# DRY_RUN (print the cases only) and TIMEOUT (per launch, default 7200 s) pass through.
set -eu
out=$1
shift
mkdir -p "$out"
out=$(cd "$out" && pwd)
six=1e-3,1e-4,1e-5,1e-6,1e-7,1e-8

# `cases <case…>`: one call of run.sh's `helmholtz` step, FMM3D default.
cases() {
    echo "=== $(date '+%Y-%m-%d %H:%M:%S') cases: $*"
    OUT=$out H_SETTINGS=defaults H_CHARGES=complex H_T1_CASES='' H_EPS=$six VARIANTS=default \
        H_CASES="$*" tools/fmm3d/run.sh helmholtz
}

# `boxes`: the §1.7 matrix, one launch per case, the reference cached per case.
boxes() {
    local x=${BIN:-${CARGO_TARGET_DIR:-target}/release/examples/helmholtz_boxes} cores launch
    if [ "$(uname)" = Darwin ]; then
        export HWLOC_COMPONENTS=${HWLOC_COMPONENTS--darwin}
        cores=${CORES:-$(sysctl -n hw.perflevel0.physicalcpu 2> /dev/null || echo 6)}
        launch="mpirun --mca btl_tcp_if_include lo0 --mca oob_tcp_if_include lo0 --bind-to none --host localhost:$cores --map-by slot -n 1"
    else
        cores=${CORES:-$(env -u OMP_NUM_THREADS nproc)}
        launch="mpirun --map-by slot:PE=$cores --bind-to core -n 1"
    fi
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 \
        BLIS_NUM_THREADS=1
    local common=(--charges complex --threads "$cores" --eps "$six" --m2l defaults --pruning default)
    local d re im t
    one() {
        local n=$1 tree=$2 re=$3 im=$4 d=$5 cache="$out/cache/$1"
        n="$n-$d"
        if [ -n "${DRY_RUN:-}" ]; then
            echo "$n: $x --workload $tree --kd $re --kim $im --density $d ${common[*]}"
            return 0
        fi
        mkdir -p "$cache"
        local start=$SECONDS status=0
        {
            echo "# $(date '+%Y-%m-%d %H:%M:%S') $(hostname)"
            echo "# load: $(uptime)"
        } > "$out/$n.err"
        # shellcheck disable=SC2086
        timeout "${TIMEOUT:-7200}" $launch "$x" --workload "$tree" --kd "$re" --kim "$im" \
            --density "$d" "${common[@]}" --reference-cache "$cache" < /dev/null \
            > "$out/$n.md" 2>> "$out/$n.err" || status=$?
        echo "$n: exit $status, $((SECONDS - start)) s, $(date +%T)" | tee -a "$out/runs.log"
    }
    for d in constant random; do
        for re in 10 30 100 300 500; do
            for im in 1 10 30 100 300; do one "w3-$re-$im" w3:100000 "$re" "$im" "$d"; done
        done
    done
    for t in sphere plummer clusters; do
        for d in constant random; do
            for re in 3 30 100; do
                for im in 1 10 30 100; do one "w4-$t-$re-$im" "w4-$t:100000" "$re" "$im" "$d"; done
            done
        done
    done
}

for stage in "$@"; do
    case $stage in
    fmm3d-neon)
        cases w1@500+7i/constant w1@300+10i/constant w1@300+30i/constant w1@500+100i/constant \
            w2@500+0.1i/constant
        ;;
    fmm3d-x86) cases w2@500+0.1i/constant w1@500+7i/constant w1@30+1000i/constant ;;
    boxes) boxes ;;
    *)
        echo "unknown stage $stage" >&2
        exit 2
        ;;
    esac
done
