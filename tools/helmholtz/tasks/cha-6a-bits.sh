#!/bin/bash
# tools/helmholtz/tasks/cha-6a-bits.sh: Helmholtz CHA.6a's A/B of Laplace's plane-wave M2L outputs
# (docs/helmholtz/tasks/CHA.6a.md, "Tests that prove it"), from the repository root:
#
#     tools/helmholtz/tasks/cha-6a-bits.sh <checkout A> <checkout B> <out-dir>
#
# Copies tools/helmholtz/tasks/cha-6a-bits.rs into tetraleaf-validate/examples/ of both checkouts (and
# removes it again), runs it in release on each (CARGO_TARGET_DIR <checkout>/target unless TARGET_A
# or TARGET_B name one) on one rank and on 2 under `mpirun` (MPIRUN_FLAGS added; on macOS the
# loopback flags by default), and compares every output file byte for byte, A's against B's and, on each
# side, every split and thread count against `parents` at 1 thread. Exits 1 on any difference.
# BACKEND=metal or cuda builds with that feature and runs the device cases (the example's docs;
# Metal in f32 alone, outside the macOS sandbox); their files are compared A against B only.
# Helmholtz CHA.6b added BACKEND=cpu (the CubeCL CPU runtime) and cuda; CHA.19 removed the runtime
# and added metal, for an A/B of Laplace's device outputs on the Mac.
# Correctness only: no time is read.
set -u
A=$1 B=$2 OUT=$3
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$OUT/A" "$OUT/B"
OUT=$(cd "$OUT" && pwd)
if [ "$(uname)" = Darwin ]; then
    export HWLOC_COMPONENTS=${HWLOC_COMPONENTS:--darwin}
    export PRTE_MCA_rmaps_default_mapping_policy=${PRTE_MCA_rmaps_default_mapping_policy:-slot:OVERSUBSCRIBE}
    MPIRUN_FLAGS=${MPIRUN_FLAGS:---mca btl_tcp_if_include lo0 --mca oob_tcp_if_include lo0}
fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
status=0
for side in A B; do
    dir=${!side}
    target=$([ $side = A ] && echo "${TARGET_A:-$dir/target}" || echo "${TARGET_B:-$dir/target}")
    example=$dir/tetraleaf-validate/examples/cha-6a-bits.rs
    cp "$here/cha-6a-bits.rs" "$example"
    (cd "$dir" && CARGO_TARGET_DIR=$target cargo build -q --release -p tetraleaf-validate \
        ${BACKEND:+--features $BACKEND} --example cha-6a-bits) > "$OUT/$side.log" 2>&1 || status=1
    rm -f "$example"
    binary=$target/release/examples/cha-6a-bits
    "$binary" "$OUT/$side" ${BACKEND:-} >> "$OUT/$side.log" 2>&1 || status=1
    # shellcheck disable=SC2086
    mpirun ${MPIRUN_FLAGS:-} -n 2 "$binary" "$OUT/$side" ${BACKEND:-} >> "$OUT/$side.log" 2>&1 ||
        status=1
done
[ $status = 0 ] || { echo "a run failed: $OUT/A.log, $OUT/B.log"; exit 1; }
files=0 differ=0
for f in "$OUT"/A/*.bin; do
    name=$(basename "$f")
    files=$((files + 1))
    cmp -s "$f" "$OUT/B/$name" || { echo "differs A/B: $name"; differ=$((differ + 1)); }
    [ -n "${BACKEND:-}" ] && continue
    base=${name%-*-t*.bin}
    for side in A B; do
        cmp -s "$OUT/$side/$name" "$OUT/$side/$base-parents-t1.bin" ||
            { echo "differs from parents at 1 thread on $side: $name"; differ=$((differ + 1)); }
    done
done
echo "$files files compared, $differ differences"
[ $differ = 0 ]
