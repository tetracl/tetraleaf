#!/bin/bash
# tools/helmholtz/tasks/ch2-5-runs.sh: the machine runs of Helmholtz CH2.5, Yukawa beside FMM3D
# (docs/helmholtz/tasks/CH2.5.md, "Machine runs"), from the repository root:
#
#     tools/helmholtz/tasks/ch2-5-runs.sh <out-dir> <stage…>
#
# On Kathleen inside a job (tools/kathleen/README.md), one node, for example
#
#     tools/kathleen/submit.sh --time=06:00:00 -- run.sbatch \
#         'tools/helmholtz/tasks/ch2-5-runs.sh /scratch/scratch/ucahtbe/fmm/runs/ch2-5/gate-w1 gate-w1'
#
# and on the M6 `FMM3D_ROOT=/Volumes/data/agentt/projects/fmm3d tools/helmholtz/tasks/ch2-5-runs.sh
# <out-dir> smoke` (run.sh waits for a quiet machine there). Each stage is one call of
# `tools/fmm3d/run.sh helmholtz` (README.md there) on its cases at purely imaginary k (`@i<κD>`,
# k = iκ), with our side under the library's defaults (`H_SETTINGS=defaults`) at ε = 10⁻³, 10⁻⁶,
# 10⁻⁸, FMM3D at the same eps (the variants of VARIANTS, by default `default fastker`) and the first
# variant at 10⁻¹² for the full-target crosscheck, no one-thread cases, and FMM3D's peak memory per
# eps. Real charges (`H_CHARGES=real`, Yukawa's real path) but in `controls`.
# `tools/helmholtz/tasks/ch2-5-tables.py` makes the report's tables from <out-dir>'s helmholtz-<case>.md.
# Stages:
#   smoke     W1's sphere at 10⁴ points at κD = 1, 30, 100 (a check of the script and the driver's
#             imaginary k)
#   gate-w1   W1's sphere at 10⁶ points (`w1:1000000`) at κD = 0.1, 1, 3, 10, 30, 100, 300, 1000
#   gate-w3   W3's cube at 10⁶ points (`w3:1000000`) at the same κD
#   worst     CH2.3d2's worst box: W1's sphere at 10⁵ points, 16 points per leaf
#             (`H_LEAF_SIZE=16`), the constant density, at κD = 30, 100, 300, 500, 1000
#   controls  W1's sphere at 10⁶ points with complex charges (§9.1's) at κD = 10 and 100
# DRY_RUN (print the cases only) and TIMEOUT (per launch, run.sh's, default 7200 s) pass through.
# shellcheck disable=SC2046,SC2086 # grid's output and $kappas are lists of words by design
set -eu
out=$1
shift
mkdir -p "$out"
export OUT=$out H_SETTINGS=defaults H_EPS=${H_EPS:-1e-3,1e-6,1e-8} H_T1_CASES=
both=${VARIANTS:-default fastker}
kappas="0.1 1 3 10 30 100 300 1000"

# `cases <charges> <leaf size or ''> <case…>`: one call of run.sh's `helmholtz` step.
cases() {
    local charges=$1 leaf=$2
    shift 2
    echo "=== $(date '+%Y-%m-%d %H:%M:%S') cases: $* ($charges charges${leaf:+, $leaf points per leaf}; FMM3D: $both)"
    VARIANTS=$both H_CHARGES=$charges H_LEAF_SIZE=$leaf H_CASES="$*" tools/fmm3d/run.sh helmholtz
}

# `grid <workload> <density suffix or ''> <κD…>`: the cases of a workload over κD.
grid() {
    local workload=$1 density=$2
    shift 2
    for kappa in "$@"; do printf '%s@i%s%s ' "$workload" "$kappa" "$density"; done
}

for stage in "$@"; do
    case "$stage" in
    smoke) cases real '' $(grid w1:10000 '' 1 30 100) ;;
    gate-w1) cases real '' $(grid w1:1000000 '' $kappas) ;;
    gate-w3) cases real '' $(grid w3:1000000 '' $kappas) ;;
    worst) cases real 16 $(grid w1:100000 /constant 30 100 300 500 1000) ;;
    controls) cases complex '' $(grid w1:1000000 '' 10 100) ;;
    *)
        echo "ch2-5-runs.sh: unknown stage $stage (smoke, gate-w1, gate-w3, worst, controls)" >&2
        exit 2
        ;;
    esac
done
