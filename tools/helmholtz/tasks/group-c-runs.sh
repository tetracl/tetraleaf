#!/bin/bash
# tools/helmholtz/tasks/group-c-runs.sh: the machine runs of Helmholtz group C (docs/helmholtz/tasks/group-c.md, "Machine
# runs"), from the repository root after building `helmholtz_accuracy` in release
# (`cargo build --release -p tetraleaf-validate --example helmholtz_accuracy`):
#
#     tools/helmholtz/tasks/group-c-runs.sh <out-dir> <stage> <binary…>
#
# Each launch runs `helmholtz_accuracy --levels` on one case at one ε and one split (ranks × threads), writing
# <out-dir>/<stage>/<name>.md (stdout) and .err, and a line per launch in <out-dir>/runs.log. Stages:
#   drift <b>   CH4.3f, Kathleen's drift within a launch (CH4.3b2c §6; review 2026-11-24, B12): W3 at N = 10⁶,
#               kD = 200, ε 10⁻⁶ and 10⁻⁸, CH4.3b2c's settings with `--diagonal off,off,off,off` (the same setting
#               four times, a build each), at 1 × T and at 2 × T/2 (a rank per socket), at 1 × T under
#               `numactl --interleave=all`, and at 1 × T with one build and `--evaluations 4`; three rounds. A sampler
#               writes `numastat -p` of the example's processes every 5 s beside each launch (<name>.numa).
#   ab <a> <b>  CH4.7b2c and CH4.7b2d2's baseline: binaries <a> (`main`) and <b> (the branch) in A B B A A B order (three
#               launches each), `--settings defaults --levels`: the flagged runs of CH9.1c on this machine (CH4.7a's fit
#               cases) under the defaults and under `--form-choice build`, and CH4.5's large cases at the node's split at
#               10⁻⁶ and 10⁻⁸ (K: W1 and W3 at kD = 100, 4 × 10; L: 4 × 18). The build's parts (counts, replan, the waves'
#               tables) and the checksums.
#   ranks <b>   CH4.3f, the waves' cost per box at many ranks per node (CH4.3b2c §8): W3 at N = 10⁶, kD = 500, 10⁻⁸
#               and W1 at kD = 500, 10⁻⁶ and 10⁻⁸, `--settings defaults --levels`, one setting per launch (the drift
#               stage: a second build in a 1 × T launch is slower) — the defaults, `--diagonal off` (the waves where the
#               rules keep them) and `--diagonal-costs form` (the form where a class passes) — at 1 × T, 2 × T/2, 4 × T/4
#               and T × 1 (L: 1 × 72, 2 × 36, 4 × 18, 72 × 1); with WAVE_SOURCES=1 also `--wave-sources ranks` (the
#               time rule's opt-in price per source a rank computes, CH4.3f); ROUNDS rounds (default 1).
#   isolate <b> CHA.13a (review 2026-12-16, A32): the diagonal pair apart from the box. W1 at kD = 100, 200, 500 and
#               1000 at 10⁻⁶, W1 at kD = 200 and 500 at 10⁻⁸, W3 at N = 10⁶, kD = 200 and 500 at 10⁻⁶ and 10⁻⁸ (pairs per
#               box from the cube's interior to the surface's, q from about 20 to 130), `--settings defaults --levels`,
#               one launch per setting at 1 × T: the form forced where a class passes (`--diagonal-costs form`; the
#               "Diagonal M2L" table's S → F, F → R and pair thread-seconds) and RCR forced (`--diagonal-costs rcr`);
#               ROUNDS rounds (default 3).
#   campaign <b> CH4.7b2b's campaign: every flagged run (FLAGGED), CH4.5 §3.4's six rows (W1 and W2 at kD = 30 and W3 at
#               kD = 10 at 10⁻³, random and constant density, at the node's split) and CH4.5's large cases (W1 and W3 at
#               kD = 100 at 10⁻⁶, at the node's split and 1 × T), `--settings defaults --levels` under `--form-choice
#               rules` (today's default), `build` and `decided` (CHOICES, the words of `--form-choice`), one setting per
#               launch, three rounds (in turn, reversed, rotated by one; two settings A B B A A B); CAMPAIGN_SET=large
#               the large cases alone, FIRST_ROUND and LAST_ROUND (default 1 and 3) the rounds.
#   leaves <b>  CH4.7c's A11 (NEON): W1 and W2 at kD = 250, 500 and 1000 at 10⁻⁶ at 1 × T and 4 × T/4, `--leaf-size 128`
#               against 256, three rounds, A B B A.
#   cache <b>   CHA.7d5 (NEON): W1 at kD = 250, 350 and 400 at 10⁻⁶ at T × 1, held out from CHA.7d3's fit set, where the
#               diagonal levels' signatures per node cross about 1.7 × 10⁶ values, under CHA.7d3's settings
#               (tools/helmholtz/cha-7d3-runs.sh: `--work --evaluations 3 --m2l auto-pw --diagonal auto` and its
#               DEFAULTS), each launch's output `ver-w1-<kD>.r<T>.md` for tools/helmholtz/cha-7d3-fit.py; two rounds.
# P2P (an extra `--p2p` value of every `--settings defaults` launch, e.g. avx2: the AVX2 class on Kathleen),
# MACHINE (K, L or M; from Slurm, /data/ucahtbe or neither), TIMEOUT per launch (default 1800 s), DRY_RUN (print the
# launches only), GATE=1 (wait for a quiet machine before each launch; QUIET in % of a core, default 50), as
# tools/helmholtz/tasks/ch4-7b2d1-runs.sh. `tools/helmholtz/tasks/group-c-tables.py <stage> <out-dir>…` reads the outputs. Times are
# read on Kathleen's exclusive nodes and a quiet locust only, never asserted.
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
TIMEOUT=${TIMEOUT:-1800}
QUIET=${QUIET:-50}
gate=false
[ "${GATE:-0}" = 1 ] && gate=true

# `note <line>`: a line in runs.log and on stdout.
note() { echo "$*" | tee -a "$out/runs.log"; }

# The CPU percentage of every process outside this script's process group, but ps itself and this user's FMM examples
# and Open MPI 5's launcher daemons (tools/helmholtz/ch9-1-runs.sh's gate).
group=$(ps -o pgid= -p $$ | tr -d ' ')
others() {
    ps -A -o %cpu=,pgid=,user=,comm= | awk -v me="$group" -v user="$(id -un)" \
        '$2 != me && $4 !~ /(^| |\/)ps$/ &&
         !($3 == user && $4 ~ /^(helmholtz_|prterun|prted|python3|numastat|sleep)/) { s += $1 }
         END { printf "%d", s }'
}

# `mpi <ranks> <threads>`: the launcher of a split on one node (tools/helmholtz/tasks/ch4-7b2d1-runs.sh's).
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

# `sampler <file>`: `numastat -p` of the example's processes every 5 s, until killed.
sampler() {
    local file=$1
    command -v numastat > /dev/null || return 0
    while :; do
        echo "## $(date +%T)"
        numastat -p helmholtz_accuracy 2> /dev/null | sed -n '/Total/p;/^PID/p;/^---/d'
        sleep 5
    done > "$file"
}

# `run <name> <binary> <ranks>x<threads> <prefix command or -> <options…>`: one launch under the timeout (and the
# gate), with the NUMA sampler beside it.
run() {
    local n=$1 binary=$2 split=$3 prefix=$4
    shift 4
    local r=${split%x*} t=${split#*x}
    local md=$out/$stage/$n.md err=$out/$stage/$n.err
    # A5 compares the private-wave baseline and the candidate with every
    # other family shared. Export full outputs on the forced waves trial.
    if [[ $stage == ranks && ${M1_WAVES:-0} == 1 ]]; then
        set -- "$@" --node-tables node
        if [[ $n == *-off-* ]]; then
            local -x M1_WAVE_EXPORT=$out/$stage/$n
        fi
    fi
    local pre=()
    [ "$prefix" != - ] && read -r -a pre <<< "$prefix"
    # Word splitting of the launcher is intended.
    # shellcheck disable=SC2046,SC2207
    local command=($(mpi "$r" "$t") ${pre[@]+"${pre[@]}"} "$binary" --levels --threads "$t" "$@")
    if [ -n "${DRY_RUN:-}" ]; then
        echo "$n: ${command[*]}"
        return 0
    fi
    if $gate; then
        while [ "$(others)" -gt "$QUIET" ]; do sleep 10; done
    fi
    local start=$SECONDS
    {
        echo "# $(date '+%Y-%m-%d %H:%M:%S') $(hostname) job ${SLURM_JOB_ID:-none} load $(uptime | sed 's/.*load average[s]*: //')"
        echo "# ${command[*]}"
    } > "$err"
    sampler "$out/$stage/$n.numa" &
    local sampler_pid=$!
    timeout "$TIMEOUT" "${command[@]}" < /dev/null > "$md" 2>> "$err"
    local status=$?
    kill "$sampler_pid" 2> /dev/null
    wait "$sampler_pid" 2> /dev/null
    [ "$status" = 0 ] || echo "FAILED: exit $status" >> "$err"
    note "$stage/$n: exit $status, $((SECONDS - start)) s, $(date +%T)"
    return "$status"
}

{
    echo "# $(date '+%Y-%m-%d %H:%M:%S') $(hostname) job ${SLURM_JOB_ID:-none} nodes ${SLURM_JOB_NODELIST:-$(hostname)} stage $stage $*"
    uname -r
    uptime
    command -v numactl > /dev/null && numactl -H
} >> "$out/env.txt"

# CH4.3b2c's settings (its runs script's COMMON), so that its §6 table repeats.
CH4_3B2C=(--near-v cost --near-wx cost --m2l auto-pw --diagonal-build interpolated)

case $MACHINE in
K) FLAGGED=("w1@10 2x20 1e-3" "w2@10 4x10 1e-3" "w3@10 1x40 1e-3" "w3@10 4x10 1e-8" "w4-sphere:100000@10 4x10 1e-3")
   LARGE=("w1@100 4x10 1e-6" "w1@100 4x10 1e-8" "w3@100 4x10 1e-6" "w3@100 4x10 1e-8") ;;
L) FLAGGED=("w2@10 1x72 1e-6" "w2@10 1x72 1e-3" "w2@10 1x72 1e-8" "w3@10 1x72 1e-3" "w3@10 1x72 1e-6"
       "w4-cube:100000@10 4x18 1e-3")
   LARGE=("w1@100 4x18 1e-6" "w1@100 4x18 1e-8" "w3@100 4x18 1e-6" "w3@100 4x18 1e-8") ;;
*) FLAGGED=("w2@10 1x6 1e-6" "w3@10 2x3 1e-8")
   LARGE=("w3@100 2x3 1e-6") ;;
esac

# `case_run <name> <binary> <case: problem split ε> <options…>`: one launch of a case at its split, the library's
# settings.
case_run() {
    local n=$1 b=$2 problem split eps
    read -r problem split eps <<< "$3"
    shift 3
    local workload=${problem%@*} kd=${problem#*@}
    local p2p=()
    [ -n "${P2P:-}" ] && p2p=(--p2p "$P2P")
    run "$n" "$b" "$split" - --workload "$workload" --kd "$kd" --eps "$eps" --settings defaults \
        ${p2p[@]+"${p2p[@]}"} "$@"
}

# `label <case>`: a file-name part, e.g. w4-sphere-10-1e-3-4x10.
label() {
    local problem split eps
    read -r problem split eps <<< "$1"
    local name=${problem%%[:@]*} kd=${problem#*@}
    echo "$name-$kd-$eps-$split"
}

case $MACHINE in
K) node=4x10 full=1x40 ;;
L) node=4x18 full=1x72 ;;
*) node=2x3 full=1x6 ;;
esac
SIX=()
for dens in random constant; do
    for p in w1@30 w2@30 w3@10; do
        SIX+=("$p $node 1e-3 $dens")
    done
done
CAMPAIGN_LARGE=("w1@100 $node 1e-6" "w1@100 $full 1e-6" "w3@100 $node 1e-6" "w3@100 $full 1e-6")

case $stage in
cache)
    b=$1
    for round in 1 2; do
        for kd in 250 350 400; do
            run "ver-w1-$kd.r$cores-round$round" "$b" "${cores}x1" - --workload w1 --kd "$kd" --eps 1e-6 \
                --work --evaluations 3 --m2l auto-pw --diagonal auto --near-v cost --near-wx cost \
                --diagonal-build interpolated --pruning default --node-tables auto
        done
    done
    ;;
campaign)
    b=$1
    read -r -a choices <<< "${CHOICES:-rules build decided}"
    reversed=()
    for ((i = ${#choices[@]} - 1; i >= 0; i--)); do reversed+=("${choices[i]}"); done
    cases=("${FLAGGED[@]}" "${SIX[@]}" "${CAMPAIGN_LARGE[@]}")
    [ "${CAMPAIGN_SET:-all}" = large ] && cases=("${CAMPAIGN_LARGE[@]}")
    for round in $(seq "${FIRST_ROUND:-1}" "${LAST_ROUND:-3}"); do
        # The settings in turn, reversed, then rotated by one.
        case $((round % 3)) in
        1) order="${choices[*]}" ;;
        2) order="${reversed[*]}" ;;
        *) [ ${#choices[@]} -gt 2 ] && order="${choices[*]:1} ${choices[0]}" || order="${choices[*]}" ;;
        esac
        for c in "${cases[@]}"; do
            read -r problem split eps dens <<< "$c"
            l=$(label "$problem $split $eps")${dens:+-$dens}
            extra=()
            [ -n "$dens" ] && [ "$dens" != random ] && extra=(--density "$dens")
            for choice in $order; do
                case_run "$l-$choice-r$round" "$b" "$problem $split $eps" --form-choice "$choice" \
                    ${extra[@]+"${extra[@]}"}
            done
        done
    done
    ;;
leaves)
    b=$1
    for round in 1 2 3; do
        for c in "w1@250" "w1@500" "w1@1000" "w2@250" "w2@500" "w2@1000"; do
            for split in $full $node; do
                l=$(label "$c $split 1e-6")
                if [ "$round" = 2 ]; then order="256 128"; else order="128 256"; fi
                for leaf in $order; do
                    case_run "$l-leaf$leaf-r$round" "$b" "$c $split 1e-6" --leaf-size "$leaf"
                done
            done
        done
    done
    ;;
isolate)
    b=$1
    for round in $(seq 1 "${ROUNDS:-3}"); do
        for c in "w1@100 1e-6" "w1@200 1e-6" "w1@500 1e-6" "w1@1000 1e-6" "w1@200 1e-8" "w1@500 1e-8" \
            "w3:1000000@200 1e-6" "w3:1000000@500 1e-6" "w3:1000000@200 1e-8" "w3:1000000@500 1e-8"; do
            read -r problem eps <<< "$c"
            l=$(label "$problem 1x$cores $eps")
            if [ "$round" = 2 ]; then order="rcr form"; else order="form rcr"; fi
            for costs in $order; do
                case_run "$l-$costs-r$round" "$b" "$problem 1x$cores $eps" --diagonal-costs "$costs"
            done
        done
    done
    ;;
ranks)
    b=$1
    layouts="1x$cores 2x$((cores / 2)) 4x$((cores / 4)) ${cores}x1"
    for round in $(seq 1 "${ROUNDS:-1}"); do
        for c in "w3:1000000@500 - 1e-8" "w1@500 - 1e-6" "w1@500 - 1e-8"; do
            read -r problem _ eps <<< "$c"
            for split in $layouts; do
                l=$(label "$problem $split $eps")
                case_run "$l-defaults-r$round" "$b" "$problem $split $eps"
                case_run "$l-off-r$round" "$b" "$problem $split $eps" --diagonal off
                case_run "$l-form-r$round" "$b" "$problem $split $eps" --diagonal-costs form
                if [ -n "${WAVE_SOURCES:-}" ]; then
                    case_run "$l-ranks-r$round" "$b" "$problem $split $eps" --wave-sources ranks
                fi
            done
        done
    done
    ;;
ab)
    a=$1 b=$2
    for round in 1 2 3; do
        for c in "${FLAGGED[@]}" "${LARGE[@]}"; do
            l=$(label "$c")
            if [ "$round" = 2 ]; then order="b a"; else order="a b"; fi
            for side in $order; do
                bin=$a
                [ "$side" = b ] && bin=$b
                case_run "$l-$side-r$round" "$bin" "$c"
            done
        done
        for c in "${FLAGGED[@]}"; do
            l=$(label "$c")
            if [ "$round" = 2 ]; then order="b a"; else order="a b"; fi
            for side in $order; do
                bin=$a
                [ "$side" = b ] && bin=$b
                case_run "$l-form-$side-r$round" "$bin" "$c" --form-choice build
            done
        done
    done
    ;;
drift)
    b=$1
    half=$((cores / 2))
    for round in 1 2 3; do
        for eps in 1e-6 1e-8; do
            w3=(--workload w3:1000000 --kd 200 --eps "$eps" "${CH4_3B2C[@]}")
            run "w3-200-$eps-1x$cores-off4-r$round" "$b" "1x$cores" - "${w3[@]}" --evaluations 2 \
                --diagonal off,off,off,off
            run "w3-200-$eps-2x$half-off4-r$round" "$b" "2x$half" - "${w3[@]}" --evaluations 2 \
                --diagonal off,off,off,off
            run "w3-200-$eps-1x$cores-interleave-off4-r$round" "$b" "1x$cores" "numactl --interleave=all" \
                "${w3[@]}" --evaluations 2 --diagonal off,off,off,off
            run "w3-200-$eps-1x$cores-eval4-r$round" "$b" "1x$cores" - "${w3[@]}" --evaluations 4 --diagonal off
        done
    done
    ;;
*)
    echo "group-c-runs.sh: unknown stage $stage" >&2
    exit 2
    ;;
esac
