#!/usr/bin/env bash
# Helmholtz CH7.7: the host FMM in f32 against the f64 direct sum (accuracy only, no timing;
# docs/helmholtz/tasks/CH7.7.md, "Readings"). Usage: ch7-7-runs.sh <stage> <out-dir>
#   probe   the plan's grid at the library's defaults, f32 and f64 (W1 at fixed N; Yukawa as --kd 0 --kim κ)
#   floor   the probe's grid in f32 at 10⁻⁵ and 10⁻⁶ (the f32 floor)
#   forms   the M2L forms in f32 against Rotation's f32 on the high-frequency and complex corners
# Runs on any machine (one rank, one thread); correctness only, so the M6 may run it.
set -euo pipefail
stage=${1:?stage}; out=${2:?out-dir}
mkdir -p "$out"
cd "$(dirname "$0")/../../.."
[[ "$(uname)" == Darwin ]] && export HWLOC_COMPONENTS=${HWLOC_COMPONENTS:--darwin}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
cargo build --release -p tetraleaf-validate --example helmholtz_accuracy
bin=target/release/examples/helmholtz_accuracy
N=${N:-30000}
run() { local name=$1; shift; echo "== $name: $*"; timeout 3600 "$bin" --workload "w1:$N" --settings defaults "$@" > "$out/$name.txt" 2>&1 || echo "   exit $?"; }
case $stage in
probe)
  for p in f32 f64; do
    run "real-$p" --kd 10,100,500 --eps 1e-3,1e-4 --precision "$p"
    run "complex-$p" --kd 100 --kim 1,10 --eps 1e-3,1e-4 --precision "$p"
    run "yukawa-$p" --kd 0 --kim 1,30 --eps 1e-3,1e-4 --precision "$p"
    run "constant-$p" --kd 500 --eps 1e-3,1e-4 --density constant --precision "$p"
    run "constant-complex-$p" --kd 100 --kim 10 --eps 1e-3,1e-4 --density constant --precision "$p"
  done ;;
floor)
  for e in 1e-5 1e-6; do
    run "floor-real-$e" --kd 10,100,500 --eps "$e" --precision f32
    run "floor-complex-$e" --kd 100 --kim 1,10 --eps "$e" --precision f32
    run "floor-yukawa-$e" --kd 0 --kim 1,30 --eps "$e" --precision f32
    run "floor-constant-$e" --kd 500 --eps "$e" --density constant --precision f32
    run "floor-constant-complex-$e" --kd 100 --kim 10 --eps "$e" --density constant --precision f32
  done ;;
forms)
  run "forms-nodiagonal-f32" --kd 100,500 --eps 1e-3,1e-4 --m2l rotation --diagonal off --precision f32
  run "forms-nodiagonal-complex-f32" --kd 100 --kim 1,10 --eps 1e-3,1e-4 --m2l rotation --diagonal off --precision f32
  for m in rotation auto planewave; do
    run "forms-$m-f32" --kd 100,500 --eps 1e-3,1e-4 --m2l "$m" --precision f32
    run "forms-$m-complex-f32" --kd 100 --kim 1,10 --eps 1e-3,1e-4 --m2l "$m" --precision f32
  done ;;
refusal)
  # The NaN of the floor stage (Yukawa κD = 30 at 10⁻⁶: degrees 19–20 at s < 1) under the f32 range check.
  run "refusal-yukawa" --kd 0 --kim 30 --eps 1e-6 --precision f32 ;;
*) echo "unknown stage $stage" >&2; exit 2 ;;
esac
