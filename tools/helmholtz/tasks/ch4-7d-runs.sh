#!/bin/bash
# CH4.3b2a with group C's fresh processes and defaults. Run forced first,
# then machine with the fitted binary. Keep output outside the sync tree.
set -eu
out=$1
case $2 in
    forced) trials="waves form" ;;
    machine) trials=machine ;;
    *) exit 2 ;;
esac
cores=$(env -u OMP_NUM_THREADS nproc)
case $cores in 40|72) ;; *) exit 2 ;; esac
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir -p "$out"
for ranks in 1 "$cores"; do
    t=$((cores/ranks))
    map=slot
    if [[ $ranks == 40 ]]; then map=ppr:20:socket; fi
    for eps in 1e-7 1e-8; do
        for trial in $trials; do
            name=$out/$cores-$ranks-$eps-$trial
            flags=(--diagonal auto --diagonal-costs "$trial")
            if [[ $trial == waves ]]; then flags=(--diagonal off); fi
            echo "$(date -u) $name"
            uptime
            timeout 1800 mpirun --report-bindings --bind-to core --map-by "$map:PE=$t" -n "$ranks" \
                "${CARGO_TARGET_DIR:-target}/release/examples/helmholtz_accuracy" \
                --settings defaults --workload w3:1000000 --kd 500 --eps "$eps" \
                --levels --threads "$t" --evaluations 2 "${flags[@]}" \
                </dev/null >"$name.md" 2>"$name.err"
        done
    done
done
uptime
