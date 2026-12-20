#!/bin/bash
# Inside the machine environment, one exclusive or quiet node. Use a
# separate checkout and output directory per build.
set -euo pipefail
cores=$1
out=$2
shift 2
mkdir "$out"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RUST_MIN_STACK=8388608
uptime
cargo build --locked --release -j 14 -p tetraleaf-validate --example vector_translations
for mode in "$@"; do
    for w in w1 w3; do
        for eps in 1e-6 1e-8; do
            uptime
            timeout 1800 mpirun --report-bindings --map-by slot:PE=$((cores/4)) --bind-to core -n 4 \
                "${CARGO_TARGET_DIR:-target}/release/examples/vector_translations" "$w" "$eps" "$mode" "$out" >> "$out/times"
        done
    done
done
uptime
