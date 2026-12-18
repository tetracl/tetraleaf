#!/bin/bash
# tools/helmholtz/tasks/ch4-7b2d1-runs.sh: the runs of Helmholtz CH4.7b2d1 (docs/helmholtz/tasks/CH4.7b2d1.md, "Machine runs"),
# from the repository root after building `helmholtz_accuracy` in release
# (`cargo build --release -p tetraleaf-validate --example helmholtz_accuracy`):
#
#     tools/helmholtz/tasks/ch4-7b2d1-runs.sh <out-dir> <stage> <binary…>
#
# Every launch is `helmholtz_accuracy --settings defaults --levels` on one case at one ε and one split (ranks × threads),
# writing <out-dir>/<stage>/<name>.md (stdout) and .err; a line per launch in <out-dir>/runs.log. A case is
# `<workload>@<kD> <split> <ε> [<density>]`. The fit cases are CH4.7a's (the nine flagged runs of CH9.1c §3 on this
# machine and locust's W2 at kD = 10 at 10⁻³ and 10⁻⁸); the held-out ones CH4.5 §3.4's six rows (W1 and W2 at kD = 30 and
# W3 at kD = 10, both densities, 10⁻³) at the node's split and two cases where the cap's count crosses T (W1 at kD = 50
# and W3 at kD = 20 at 1 × T, 10⁻⁶):
#
#     Kathleen (K): fit w1@10 2x20 1e-3; w2@10 4x10 1e-3; w3@10 1x40 1e-3; w3@10 4x10 1e-8; w4-sphere:100000@10 4x10 1e-3
#     locust (L):   fit w2@10 1x72 1e-6, 1e-3, 1e-8; w3@10 1x72 1e-3, 1e-6; w4-cube:100000@10 4x18 1e-3
#     both:         held out (4x10 on K, 4x18 on L) w1@30, w2@30, w3@10 at 1e-3, random and constant; w1@50, w3@20 1xT 1e-6
#
# Stages:
#   threads <b>  every fit and held-out case with both caps off at 1, 2, 4, 8, 16 threads and the split's own count, the
#                split's ranks kept, three rounds (forward, reversed, forward): `--points-per-thread off
#                --work-per-thread 1e-12`, so that each launch reports the planned work W (no cap binds at 1e-12 s per
#                thread). The times behind w.
#   cap <b>      every fit and held-out case, the work cap at W_SECONDS (`--work-per-thread $W_SECONDS`, the fitted w;
#                `work`) against the points cap (`--work-per-thread off`, CH4.7a's default; `points`), A B B A A B.
#   ab <a> <b>   the fit cases with binary <a> and <b> in A B B A A B order (three launches each): `main` against the
#                branch (`base`, `after` in the names); each binary's own defaults.
#   large <b>    CH4.5's large cases at the best split and 1 × N, the work cap at W_SECONDS and the points cap, one launch
#                each: the threads used and the checksums (K: w1@100 4x10 and 1x40, w3@100 4x10 and 1x40; L: w1@100
#                4x18 and 1x72, w3@100 4x18 and 1x72; ε 1e-6).
#   large-ab <b> the large cases, the two caps A B B A A B (three launches each; added after `large`'s one launch per
#                setting showed W3 at kD = 100, 1 × 40 evaluating 1.28× slower at the same threads).
#   smoke <b>    one launch per fit case, the branch's defaults and `--work-per-thread 1e-12` (the script's check).
#
# MACHINE (K, L or M; from Slurm, /data/ucahtbe or neither), P2P (an extra `--p2p` value, e.g. avx2: the AVX2 class on
# Kathleen), W_SECONDS (the work cap's seconds per thread for `cap` and `large`), TIMEOUT per launch (default 600 s),
# DRY_RUN (print the launches only), GATE=1 (wait for a quiet machine before each launch and repeat a contended one;
# QUIET, DURING, RETRIES in % of a core, default 50, 100, 2), as tools/helmholtz/ch4-7a-runs.sh.
# `tools/helmholtz/tasks/ch4-7b2d1-tables.py <stage> <out-dir>…` reads the outputs. Times are read on Kathleen's exclusive nodes
# and a quiet locust only, never asserted.
set -u
out=$1
stage=$2
shift 2
mkdir -p "$out/$stage"
out=$(cd "$out" && pwd)
if [ "$(uname)" = Darwin ]; then
    export HWLOC_COMPONENTS=${HWLOC_COMPONENTS--darwin}
    cores=6
else
    cores=$(env -u OMP_NUM_THREADS nproc)
fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 \
    BLIS_NUM_THREADS=1
if [ -n "${SLURM_JOB_ID:-}" ]; then
    slurm=1 MACHINE=${MACHINE:-K}
elif [ -d /data/ucahtbe ]; then
    slurm=0 MACHINE=${MACHINE:-L}
else
    slurm=0 MACHINE=${MACHINE:-M}
fi
TIMEOUT=${TIMEOUT:-600}
QUIET=${QUIET:-50}
DURING=${DURING:-100}
RETRIES=${RETRIES:-2}
P2P=${P2P:-}
gate=false
[ "${GATE:-0}" = 1 ] && gate=true

case $MACHINE in
K) FIT=("w1@10 2x20 1e-3" "w2@10 4x10 1e-3" "w3@10 1x40 1e-3" "w3@10 4x10 1e-8" "w4-sphere:100000@10 4x10 1e-3")
   node=4x10 full=1x40
   LARGE=("w1@100 4x10" "w1@100 1x40" "w3@100 4x10" "w3@100 1x40") ;;
L) FIT=("w2@10 1x72 1e-6" "w2@10 1x72 1e-3" "w2@10 1x72 1e-8" "w3@10 1x72 1e-3" "w3@10 1x72 1e-6"
       "w4-cube:100000@10 4x18 1e-3")
   node=4x18 full=1x72
   LARGE=("w1@100 4x18" "w1@100 1x72" "w3@100 4x18" "w3@100 1x72") ;;
*) FIT=("w2@10 1x6 1e-6" "w3@10 2x3 1e-8")
   node=2x3 full=1x6
   LARGE=("w3@100 2x3") ;;
esac
HELD=()
for d in random constant; do
    for p in w1@30 w2@30 w3@10; do
        HELD+=("$p $node 1e-3 $d")
    done
done
HELD+=("w1@50 $full 1e-6" "w3@20 $full 1e-6")
[ "$MACHINE" = M ] && HELD=("w1@30 $node 1e-3 constant" "w3@20 $full 1e-6")
W_SECONDS=${W_SECONDS:-}

# `note <line>`: a line in runs.log and on stdout.
note() { echo "$*" | tee -a "$out/runs.log"; }

# The CPU percentage of every process outside this script's process group and the launch's, but ps itself and this
# user's FMM examples and Open MPI 5's launcher daemons (tools/helmholtz/ch9-1-runs.sh's gate).
group=$(ps -o pgid= -p $$ | tr -d ' ')
others() {
    ps -A -o %cpu=,pgid=,user=,comm= | awk -v me="$group" -v launch="${1:-0}" -v user="$(id -un)" \
        '$2 != me && $2 != launch && $4 !~ /(^| |\/)ps$/ &&
         !($3 == user && $4 ~ /^(helmholtz_|prterun|prted|python3)/) { s += $1 }
         END { printf "%d", s }'
}

# `mpi <ranks> <threads>`: the launcher of a split (tools/helmholtz/ch9-1-runs.sh's, one node).
mpi() {
    local r=$1 t=$2
    if [ "$(uname)" = Darwin ]; then
        echo "mpirun --mca btl_tcp_if_include lo0 --mca oob_tcp_if_include lo0 --bind-to none --host localhost:$cores --map-by slot -n $r"
    elif [ "$slurm" = 1 ] && [ $((r % 2)) -eq 0 ]; then
        echo "mpirun --report-bindings --map-by ppr:$((r / 2)):socket:PE=$t --bind-to core -n $r"
    else
        echo "mpirun --report-bindings --map-by slot:PE=$t --bind-to core -n $r"
    fi
}

# `run <name> <binary> <case> <ε> <ranks>x<binding threads> <threads> [options…]`: one launch under the timeout (and the
# gate). The launcher binds the split's threads per rank; `--threads` may ask for fewer.
run() {
    local n=$1 binary=$2 problem=$3 eps=$4 split=$5 threads=$6
    shift 6
    local r=${split%x*} t=${split#*x} workload=${problem%@*} kd=${problem#*@}
    local md=$out/$stage/$n.md err=$out/$stage/$n.err
    local p2p=()
    [ -n "$P2P" ] && p2p=(--p2p "$P2P")
    # Word splitting of the launcher is intended.
    # shellcheck disable=SC2046,SC2207
    local command=($(mpi "$r" "$t") "$binary" --workload "$workload" --kd "$kd" --eps "$eps" --settings defaults
        --levels --threads "$threads" ${p2p[@]+"${p2p[@]}"} "$@")
    if [ -n "${DRY_RUN:-}" ]; then
        echo "$n: ${command[*]}"
        return 0
    fi
    local attempt=0
    while :; do
        if $gate; then
            while [ "$(others)" -gt "$QUIET" ]; do sleep 10; done
        fi
        local start=$SECONDS before
        before=$($gate && others || echo -)
        {
            echo "# $(date '+%Y-%m-%d %H:%M:%S') $(hostname) job ${SLURM_JOB_ID:-none} load $(uptime | sed 's/.*load average[s]*: //')"
            echo "# ${command[*]}"
        } > "$err"
        timeout "$TIMEOUT" "${command[@]}" < /dev/null > "$md" 2>> "$err" &
        local pid=$! peak=0
        if $gate; then
            while kill -0 "$pid" 2> /dev/null; do
                sleep 2
                local now
                now=$(others "$pid")
                [ "$now" -gt "$peak" ] && peak=$now
            done
        fi
        wait "$pid"
        local status=$?
        [ "$status" = 0 ] || echo "FAILED: exit $status" >> "$err"
        note "$stage/$n: exit $status, $((SECONDS - start)) s, others ${before}% before, ${peak}% peak, $(date +%T)"
        if $gate && [ "$peak" -gt "$DURING" ] && [ "$attempt" -lt "$RETRIES" ]; then
            attempt=$((attempt + 1))
            note "$stage/$n: contended, repeat $attempt"
            continue
        fi
        return "$status"
    done
}

# `label <case> <ε> <split> [<density>]`: a file-name part, e.g. w4-sphere-10-1e-3-4x10, w1-30-1e-3-4x10-constant.
label() {
    local name=${1%%[:@]*} kd=${1#*@}
    echo "$name-$kd-$2-$3${4:+-$4}"
}

# `density <density>`: the harness's option for a case's density (none for the default, random).
density() {
    [ -n "${1:-}" ] && [ "$1" != random ] && echo "--density $1"
}

{
    echo "# $(date '+%Y-%m-%d %H:%M:%S') $(hostname) job ${SLURM_JOB_ID:-none} nodes ${SLURM_JOB_NODELIST:-$(hostname)} stage $stage ${P2P:+p2p $P2P }$*"
    uname -r
    uptime
} >> "$out/env.txt"

case $stage in
threads)
    b=$1
    for round in 1 2 3; do
        for c in "${FIT[@]}" "${HELD[@]}"; do
            read -r problem split eps dens <<< "$c"
            l=$(label "$problem" "$eps" "$split" "$dens") all=${split#*x}
            counts=$(printf '%s\n' 1 2 4 8 16 "$all" | awk -v f="$all" '$1 <= f' | sort -n | uniq)
            [ "$round" = 2 ] && counts=$(echo "$counts" | sort -rn)
            for t in $counts; do
                # shellcheck disable=SC2046
                run "$l-t$t-r$round" "$b" "$problem" "$eps" "$split" "$t" --points-per-thread off \
                    --work-per-thread 1e-12 $(density "$dens")
            done
        done
    done
    ;;
cap)
    b=$1
    [ -n "$W_SECONDS" ] || { echo "ch4-7b2d1-runs.sh: cap needs W_SECONDS" >&2; exit 2; }
    for c in "${FIT[@]}" "${HELD[@]}"; do
        read -r problem split eps dens <<< "$c"
        l=$(label "$problem" "$eps" "$split" "$dens") t=${split#*x}
        i=0
        for side in a b b a a b; do
            i=$((i + 1))
            # shellcheck disable=SC2046
            if [ "$side" = a ]; then
                run "$l-points-$i" "$b" "$problem" "$eps" "$split" "$t" --work-per-thread off $(density "$dens")
            else
                run "$l-work-$i" "$b" "$problem" "$eps" "$split" "$t" --work-per-thread "$W_SECONDS" $(density "$dens")
            fi
        done
    done
    ;;
ab)
    a=$1 b=$2
    for c in "${FIT[@]}"; do
        read -r problem split eps <<< "$c"
        l=$(label "$problem" "$eps" "$split") t=${split#*x}
        i=0
        for side in a b b a a b; do
            i=$((i + 1))
            if [ "$side" = a ]; then bin=$a name=base; else bin=$b name=after; fi
            run "$l-$name-$i" "$bin" "$problem" "$eps" "$split" "$t"
        done
    done
    ;;
large)
    b=$1
    [ -n "$W_SECONDS" ] || { echo "ch4-7b2d1-runs.sh: large needs W_SECONDS" >&2; exit 2; }
    for c in "${LARGE[@]}"; do
        read -r problem split <<< "$c"
        l=$(label "$problem" 1e-6 "$split") t=${split#*x}
        run "$l-work" "$b" "$problem" 1e-6 "$split" "$t" --work-per-thread "$W_SECONDS"
        run "$l-points" "$b" "$problem" 1e-6 "$split" "$t" --work-per-thread off
    done
    ;;
large-ab)
    b=$1
    [ -n "$W_SECONDS" ] || { echo "ch4-7b2d1-runs.sh: large-ab needs W_SECONDS" >&2; exit 2; }
    for c in "${LARGE[@]}"; do
        read -r problem split <<< "$c"
        l=$(label "$problem" 1e-6 "$split") t=${split#*x}
        i=0
        for side in a b b a a b; do
            i=$((i + 1))
            if [ "$side" = a ]; then
                run "$l-points-$i" "$b" "$problem" 1e-6 "$split" "$t" --work-per-thread off
            else
                run "$l-work-$i" "$b" "$problem" 1e-6 "$split" "$t" --work-per-thread "$W_SECONDS"
            fi
        done
    done
    ;;
smoke)
    b=$1
    for c in "${FIT[@]}" "${HELD[@]}"; do
        read -r problem split eps dens <<< "$c"
        # shellcheck disable=SC2046
        run "$(label "$problem" "$eps" "$split" "$dens")" "$b" "$problem" "$eps" "$split" "${split#*x}" \
            --work-per-thread 1e-12 $(density "$dens")
    done
    ;;
*)
    echo "ch4-7b2d1-runs.sh: unknown stage $stage" >&2
    exit 2
    ;;
esac
