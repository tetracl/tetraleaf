#!/bin/bash
# From the workspace root in the GH200 environment, after the quiet checks.
# Supply an unused absolute output directory and one of profile, timing, order.
# Historical shared.patch targets base commit d99b448d (abe5acc6~1); export.patch applies on current main.
set -euo pipefail
out=$1
mode=$2
[[ $out = /* ]]
mkdir "$out"
mkdir "$out/oracle"
here=$PWD/tetraleaf-validate/results/m1/points
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RUST_MIN_STACK=8388608
export CARGO_TARGET_DIR="$out/build"
unset M1_POINT_ORDER
case "$mode" in
    timing) threads=72 ;;
    order|profile)
        threads="72 1"
        mkdir "$out/src"
        cp -R Cargo.toml Cargo.lock rust-toolchain.toml tetraleaf-* "$out/src/"
        if [[ $mode = order ]]; then
            (cd "$out/src" && patch -p1 -F0 < "$here/export.patch")
        fi
        (cd "$out/src" && python3 "$here/profile.py") ;;
    *) exit 2 ;;
esac
(if [[ $mode != timing ]]; then cd "$out/src"; fi
 cargo build --release --locked -p tetraleaf-validate --features cuda --example helmholtz_fmm3d)
binary=$CARGO_TARGET_DIR/release/examples/helmholtz_fmm3d
for id in w3-100 w2-500 w1-500 w3u-200 w1-100 w2-100 dp-w1-100 clus-10 cube-10; do
    read -r spec sources < <(awk -v id="$id" '$2==id { print $3,$5 }' tools/helmholtz/ch9-1-matrix.txt)
    for e in 1e-6 1e-3 1e-8; do
        key=$id-$e
        if [[ $mode = profile && ! $key =~ ^(w3-100|w2-500|w3u-200)-1e-6$ ]]; then continue; fi
        if [[ $mode = order ]]; then
            export M1_POINT_ORDER="$out/$key-point-order"
            mkdir "$M1_POINT_ORDER"
        fi
        for t in $threads; do
            prefix=$out/$key-$t
            while ps -eo comm=,pcpu= | awk '$1!="ps" {sum+=$2} END{exit !(sum>50)}'; do sleep 5; done
            echo "$prefix $(uptime)"
            timeout 900 mpirun --map-by slot:PE=$t --bind-to core -n 1 "$binary" compare \
                --workload "${spec%@*}" --kd "${spec#*@}" --charges complex --sources "$sources" \
                --settings defaults --threads "$t" --oracle-cache "$out/oracle" \
                --eps "$e" --evaluations 2 --backend cuda >"$prefix.md" 2>"$prefix.err"
            grep -q "ours cuda .* | 1 × $t |" "$prefix.md"
        done
        if [[ $mode = order ]]; then
            a=$M1_POINT_ORDER/serial b=$M1_POINT_ORDER/cuda-1x72
            cmp "$a" "$b"
            printf '%s' "$key" >>"$out/A7"
            for file in "$a" "$b"; do
                printf ' %s %s' "$(stat -c %s "$file")" "$(sha256sum "$file" | cut -d' ' -f1)" >>"$out/A7"
            done
            echo >>"$out/A7"
        fi
    done
done
