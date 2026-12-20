#!/bin/bash
# Run inside the machine environment on an exclusive node or quiet GH200.
# Full patch replay (sources.sha256 + trial.patch) targets base commit f0211cab.
set -euo pipefail
here=tetraleaf-validate/results/m1/rcr
c=$1
out=$2
mkdir "$out"
unset ONE_CORE LANES BATCH HOT_PAIR M1_WAVE_EXPORT M1_DRIFT_EXPORT CARGO_TARGET_DIR
export CARGO_BUILD_JOBS=16 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
sha256sum -c "$here/sources.sha256"
mkdir -p "$PWD/target"
trial=$(mktemp -d "$PWD/target/rcr-$c.XXXXXXXX")
cp -R Cargo.toml Cargo.lock rust-toolchain.toml tetraleaf-* "$trial/"
(cd "$trial" && patch -p1 < "$here/trial.patch" &&
    cargo build --locked --release -p tetraleaf-validate --example helmholtz_accuracy --example helmholtz_rcr_pair)
bin=$trial/target/release/examples
# Keep Cargo's resolution of unrelated spike dependencies in a disposable copy.
cp -R spikes "$trial/"
cargo build --manifest-path "$trial/spikes/Cargo.toml" --target-dir target/s6 -p tetraleaf-spike-diagonal --release --example times
taskset -c 0 target/s6/release/examples/times --p 131 --reps 9 > "$out/s6"
for mode in ordered lanes; do
    if [[ $mode == lanes ]]; then export LANES=1; fi
    HOT_PAIR=$out/$mode.bin taskset -c 0 "$bin/helmholtz_rcr_pair" --cases 131@62.5 --reps 9 > "$out/$mode"
done
unset LANES
mpi=(timeout 1800 mpirun --report-bindings --map-by slot:PE="$c" --bind-to core -n 1)
args=(--settings defaults --workload w1 --kd 500 --levels --threads "$c" --evaluations 1)
# Use the unmodified harness to census current defaults and verify the instrumented control.
CARGO_TARGET_DIR=target/baseline cargo build --locked --release -p tetraleaf-validate --example helmholtz_accuracy
base=target/baseline/release/examples/helmholtz_accuracy
"${mpi[@]}" "$base" "${args[@]}" --eps 1e-3,1e-6,1e-8 > "$out/auto"
args+=(--eps 1e-6 --rule ch3-3 --diagonal off --rcr-split pairs)
M1_WAVE_EXPORT=$out/base "${mpi[@]}" "$base" "${args[@]}" > "$out/base"
for run in scalar batched batched1 scalar1 batched2 scalar2; do
    unset BATCH ONE_CORE
    if [[ $run == batched* ]]; then export BATCH=1; fi
    if [[ $run == *1 ]]; then export ONE_CORE=1; fi
    uptime
    M1_WAVE_EXPORT=$out/$run "${mpi[@]}" "$bin/helmholtz_accuracy" "${args[@]}" > "$out/$run" 2>"$out/$run.err"
    grep 'level two:' "$out/$run.err"
    cmp "$out/base.bits-0" "$out/$run.bits-0"
done
