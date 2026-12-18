#!/bin/bash
# tools/helmholtz/tasks/ch5-3-runs.sh: the machine runs of Helmholtz CH5.3, complex k beside FMM3D
# (docs/helmholtz/tasks/CH5.3.md, "Machine runs"), from the repository root:
#
#     tools/helmholtz/tasks/ch5-3-runs.sh <out-dir> <stage…>
#
# On Kathleen inside a job (tools/kathleen/README.md), one node, <out-dir> outside the synced tree
# (tools/kathleen/sync.sh deletes what exists only on Kathleen in it), for example
#
#     tools/kathleen/submit.sh --time=06:00:00 --exclude=node-c11b-004,node-c11b-013 -- run.sbatch \
#         'tools/helmholtz/tasks/ch5-3-runs.sh /scratch/scratch/ucahtbe/fmm/runs/ch5-3/grid-500 grid-500'
#
# on locust `tools/gh200/remote.sh 'tools/helmholtz/tasks/ch5-3-runs.sh /data/ucahtbe/runs/ch5-3/neon worst'`,
# and on the M6 `FMM3D_ROOT=/Volumes/data/agentt/projects/fmm3d tools/helmholtz/tasks/ch5-3-runs.sh <out-dir>
# smoke` (run.sh waits for a quiet machine there). Each stage calls `tools/fmm3d/run.sh helmholtz`
# (README.md there) on its cases at complex k (`@<Re kD>+<Im kD>i`), our side under the library's
# defaults (`H_SETTINGS=defaults`), §9.1's complex charges, FMM3D at the same eps (the variants of
# VARIANTS) and its first variant also at 10⁻¹² for the full-target crosscheck, no one-thread cases,
# FMM3D's peak memory per eps. H_P2P (run.sh's; default auto) names our P2P kernel and with it the
# machine class (`avx2` on Kathleen for AVX2's rules): give each class its own <out-dir>.
# `tools/helmholtz/tasks/ch5-3-tables.py` makes the report's tables from <out-dir>'s helmholtz-<case>.md.
# Stages:
#   smoke     W1 (§9.1's N) at 30 + 10i, both densities, ε 10⁻³ and 10⁻⁶, FMM3D default (a check of the
#             script and the driver's complex k)
#   grid-low  W1 (§9.1's N from Re kD) at Re kD 10, 30, 100 × Im kD in GRID_IM (default 1 10 30 100 300),
#             the random and the constant density, ε 10⁻³, 10⁻⁶, 10⁻⁸, FMM3D default and fastker
#   grid-300  the same at Re kD = 300
#   grid-500  the same at Re kD = 500
#   worst     CH5.2's worst cases (its report §2), the constant density, D1's six ε, FMM3D default: W1 at
#             10⁵ points with 16 per leaf at 500 + 3i; W1 at 500 + 30i; W2 (§9.1's N) at 500 + 0.1i; W2 at
#             10⁵ points at 300 + 0.1i
#   worst-w2  CH5.2's x86 ℓ2 worst at §9.1's N, W2 at 300 + 0.1i (about 1.15·10⁶ points), as `worst` (added after
#             the self-review: `worst` had run its 10⁵-point twin only)
# DRY_RUN (print the cases only) and TIMEOUT (per launch, run.sh's, default 7200 s) pass through.
# shellcheck disable=SC2046 # grid's output is a list of words by design
set -eu
out=$1
shift
mkdir -p "$out"
export OUT=$out H_SETTINGS=defaults H_CHARGES=complex H_T1_CASES=
GRID_IM=${GRID_IM:-1 10 30 100 300}
three=1e-3,1e-6,1e-8
six=1e-3,1e-4,1e-5,1e-6,1e-7,1e-8

# `cases <eps> <variants> <leaf size or ''> <case…>`: one call of run.sh's `helmholtz` step.
cases() {
    local eps=$1 variants=$2 leaf=$3
    shift 3
    echo "=== $(date '+%Y-%m-%d %H:%M:%S') cases: $* (ε $eps; FMM3D: $variants${leaf:+; $leaf points per leaf})"
    H_EPS=$eps VARIANTS=$variants H_LEAF_SIZE=$leaf H_CASES="$*" tools/fmm3d/run.sh helmholtz
}

# `grid <Re kD…>`: W1's cases at those Re kD × GRID_IM, both densities.
grid() {
    local re im
    for re in "$@"; do
        for im in $GRID_IM; do printf 'w1@%s+%si w1@%s+%si/constant ' "$re" "$im" "$re" "$im"; done
    done
}

for stage in "$@"; do
    case "$stage" in
    smoke) cases 1e-3,1e-6 default '' w1@30+10i w1@30+10i/constant ;;
    grid-low) cases $three "default fastker" '' $(grid 10 30 100) ;;
    grid-300) cases $three "default fastker" '' $(grid 300) ;;
    grid-500) cases $three "default fastker" '' $(grid 500) ;;
    worst)
        cases $six default 16 w1:100000@500+3i/constant
        cases $six default '' w1@500+30i/constant w2:100000@300+0.1i/constant w2@500+0.1i/constant
        ;;
    worst-w2) cases $six default '' w2@300+0.1i/constant ;;
    *)
        echo "ch5-3-runs.sh: unknown stage $stage (smoke, grid-low, grid-300, grid-500, worst, worst-w2)" >&2
        exit 2
        ;;
    esac
done
