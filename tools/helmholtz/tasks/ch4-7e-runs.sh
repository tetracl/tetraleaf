#!/bin/bash
# CH4.0d3 matrix for A8, after group-c-runs.sh's leaves stage on a quiet GH200.
# Use current library defaults, one setting per launch and the second evaluation.
set -eu
out=$1
mkdir "$out"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
binary=${2:-${CARGO_TARGET_DIR:-target}/release/examples/helmholtz_accuracy}
[[ -x "$binary" ]] || { echo "Missing executable $binary" >&2; exit 1; }
group=$(ps -o pgid= -p $$ | tr -d ' ')
others() {
    ps -A -o %cpu=,pgid=,comm= | awk -v me="$group" '
        $2 != me && $3 != "ps" { s += $1 } END { printf "%d", s }'
}
for w in w1 w3 cube sphere plummer clusters; do
    case "$w" in
        w1) workload=w1; frequencies="10 30 100" ;;
        w3) workload=w3; frequencies="10 30" ;;
        *) workload=w4-$w:100000; frequencies="1 10 100" ;;
    esac
    for kd in $frequencies; do
        for eps in 1e-3 1e-6 1e-8; do
            for round in 1 2; do
                order="128 256"
                if [[ $round == 2 ]]; then order="256 128"; fi
                for leaf in $order; do
                    name=$out/$w-$kd-$eps-1x72-leaf$leaf-r$round
                    while [[ $(others) -gt 50 ]]; do sleep 10; done
                    echo "$name $(uptime)"
                    timeout 1800 mpirun --report-bindings --map-by slot:PE=72 --bind-to core -n 1 \
                        "$binary" --levels --threads 72 --settings defaults --evaluations 2 \
                        --workload "$workload" --kd "$kd" --eps "$eps" --leaf-size "$leaf" \
                        </dev/null >"$name.md" 2>"$name.err"
                done
            done
        done
    done
done
