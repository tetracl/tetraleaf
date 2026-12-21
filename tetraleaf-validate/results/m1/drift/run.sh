#!/bin/bash
# Run from the workspace root via tools/kathleen/jobs/run.sbatch.
# Full two-side patch replay (sources.sha256 + pool.patch) targets base commit d99b448d.
# Pass --control-only to verify control placement and repeated-build bits on later commits.
set -euo pipefail
here=tetraleaf-validate/results/m1/drift
unset M1_DRIFT_EXPORT M1_WAVE_EXPORT DRY_RUN CARGO_TARGET_DIR
out=${TETRALEAF_KATHLEEN_ROOT:?}/logs/drift-${SLURM_JOB_ID:?}
mkdir "$out"
uptime
test "$(env -u OMP_NUM_THREADS nproc)" = 40
command -v numastat numactl
sides=(control)
if [[ $# == 0 ]]; then
    # The zero-context patch belongs to this version of the stores only.
    sha256sum -c "$here/sources.sha256"
    trial=$PWD/target/drift-$SLURM_JOB_ID
    mkdir -p "$trial"
    cp -R Cargo.toml Cargo.lock rust-toolchain.toml tetraleaf-* "$trial/"
    (cd "$trial" && patch -p1 < "$here/pool.patch")
    sides+=(pool)
elif [[ $# == 1 && $1 == --control-only ]]; then
    touch "$out/control-only"
else
    exit 2
fi
for side in "${sides[@]}"; do
    src=$PWD
    if [[ $side == pool ]]; then src=$trial; fi
    (cd "$src" && cargo build --locked --release -p tetraleaf-validate --example helmholtz_accuracy)
    binary=$src/target/release/examples/helmholtz_accuracy
    uptime
    DRY_RUN=1 tools/helmholtz/tasks/group-c-runs.sh "$out/dry" drift "$binary" > "$out/$side.dry"
    test "$(grep -c -- "--threads 40" "$out/$side.dry")" = 18
    tools/helmholtz/tasks/group-c-runs.sh "$out/$side" drift "$binary"
    test "$(grep -c 'exit 0,' "$out/$side/runs.log")" = 24

    # Separate correctness runs keep output I/O out of the placement sample.
    for eps in 1e-6 1e-8; do
        for r in 1 2; do
            t=$((40/r))
            map=slot:PE=40
            if [[ $r == 2 ]]; then map=ppr:1:socket:PE=20; fi
            prefix=$out/$side/w3-1000000-200-$eps-${r}x$t
            M1_DRIFT_EXPORT=$prefix timeout 1800 mpirun --map-by "$map" --bind-to core -n "$r" \
                "$binary" --levels --threads "$t" --workload w3:1000000 --kd 200 --eps "$eps" \
                --near-v cost --near-wx cost --m2l auto-pw --diagonal-build interpolated \
                --evaluations 2 --diagonal off,off,off,off > "$prefix.md"
        done
    done
done
uptime
