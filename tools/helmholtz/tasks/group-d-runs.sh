#!/bin/bash
# tools/helmholtz/tasks/group-d-runs.sh: the machine runs of Helmholtz group D (CH2.3h, CH2.3g, CH2.1d3d,
# CH2.1d3c3; docs/helmholtz/tasks/group-d.md, "Machine runs"), from the repository root after
#
#     cargo build --release -p tetraleaf-validate --example helmholtz_accuracy --example helmholtz_boxes
#     tools/helmholtz/tasks/group-d-runs.sh <out-dir> <stage…>
#
# On Kathleen <out-dir> lies outside the tree, at the root's runs/group-d/<stage>
# (/scratch/scratch/ucahtbe/fmm/runs/…): tools/kathleen/sync.sh deletes whatever exists only on Kathleen
# in the tree. On locust likewise outside the synced tree.
#
# Every launch runs one rank with every core (THREADS), `--settings defaults` (every setting the
# library's, its pruning included) with the setting under test named and the group's other candidates
# on (CANDIDATES, default `--pruning-spacing on --wave-halving on`, less the flag of the setting under
# test: the configuration the defaults become where D-3 and D-4 adopt them), real charges, §9.1's
# samples; HOST (Linux) pins every launch to that node of a several-node allocation (one stream of
# stages per node, `group-d-campaign.sh`); κD is
# `--kim` with `--kd 0` (Yukawa) or `--kd <re> --kim <im>` (complex k; D = 1 for W1's §9.1 N from Re kD).
# P2P (default auto) names the P2P kernel and with it the machine class (`avx2` on an AVX-512 node: AVX2's
# class, CH2.3f1's precedent). The accuracy stages read errors only (several ε per launch); the time
# stages run one setting per launch in the order A B B A A B (three launches per setting: the skill's
# rule for a default read on times), `--levels --evaluations 2`. The settings of the time stages:
#   term       `--no-gradients --rule ch5-4b`: Yukawa's and complex k's terms without gradients (CH2.3h's
#              before)
#   plateau    `--no-gradients --rule ch2-3h-plateau`: CH2.3h's first candidate
#   spaceoff   `--pruning-spacing off`; spaceon `--pruning-spacing on` (CH2.3g)
#   full       `--wave-halving off`; halved `--wave-halving on` (CH2.1d3d)
#   before, chosen, predicted  `--yukawa-v <setting>` (CH2.1d3c3)
# Stages:
#   smoke      W1 at 20,000 points, Yukawa κD = 30, 10⁻⁶: each setting once (a check of the script)
#   deg-y      CH2.3h on Yukawa, accuracy: `helmholtz_accuracy --no-gradients --rule ch2-3h-plateau` on
#              DEG_TREES (default CH2.3d2's worst: W1 at 10⁵ with 16 points per leaf, W2 at n = 10⁵ with
#              the cap at 10× and 100×, W3 at 10⁵) at κD = DEG_KAPPAS (default 3 10 30 100 300 1000),
#              DENSITIES (default random constant), the six ε; CH2.1b's cases (W1, W3, W4's four at 10⁵,
#              κD 0.01–1000, 10⁻³, 10⁻⁶, 10⁻⁸; W3 at 10⁶ at 10⁻⁶); and the box measure
#              `helmholtz_boxes --rule potentials:ch2-3h-plateau` on DEG_TREES (φ's columns: the
#              degrees of a build without gradients)
#   deg-c      CH2.3h on complex k, accuracy: for each rule of DEG_C_RULES (default ch2-3h-plateau
#              ch2-3h-fieldnorm), `helmholtz_boxes --rule potentials:<rule>` and `helmholtz_accuracy
#              --no-gradients --rule <rule>` on CH5.4b2's `ends` (W1 and W1@16 at Re kD 100–500 ×
#              Im kD 1, 2.5; Re kD 30, 100, 300, 500 × Im kD 500, 1000) and CH5.1b's grid (W1@16, W2, W2×100
#              at Re kD 30, 100, 300, 500 × Im kD 1, 10, 30, 100, 300), the constant density, the six ε
#   norm       A23, with gradients: `helmholtz_boxes --rule ch2-3h-norm` on the same ends and grid
#   prune      CH2.3g, accuracy, `--pruning default --pruning-spacing on`: CH2.3c's 1,128 cases (`theta`:
#              W1, W3 and W4's sphere, Plummer sphere and clusters at 10⁵ at κD 0.01–1000; `large`: W3
#              at 10⁶ at κD 30–1000; `deep`: W1, W3 at 10⁵ with 16 points per leaf and W3 at 10⁶ with 32
#              at κD 1–1000; `transition`: W3 at 10⁶ with 32 and 8, W1 and W3 at 10⁵ with 16 at κD 35–80;
#              both densities, the six ε) and SPARSE_TREES (default W3 and W4's clusters at 10⁵ with 2 and
#              4 points per leaf, W1 at 10⁵ with 2) at κD 1–1000
#   prune-boxes  the box measure with the clause on, `helmholtz_boxes --m2l defaults --pruning-spacing on`
#              on W1, W3 at 10⁵ and SPARSE_TREES at κD 30 100 300 1000, both densities, the six ε
#   halve      CH2.1d3d, accuracy: CH2.1b's 114 cases and the sweep's trees (SWEEP_TREES at SWEEP_KAPPAS,
#              SWEEP_EPS) under `--wave-halving off` and `on`, one launch each
#   time-deg   CH2.3h's time: W1 and W3 at 10⁶ (random charges) at κD 10, 100, 1000 and ε 10⁻³, 10⁻⁶,
#              10⁻⁸, `term` against `plateau`
#   time-prune CH2.3g's time: W3 and W1 at 10⁶ at κD 300, 1000 and ε 10⁻³, 10⁻⁶, 10⁻⁸, `spaceoff`
#              against `spaceon`
#   time-halve CH2.1d3d's time: SWEEP_TREES at SWEEP_KAPPAS and SWEEP_EPS (CH2.1d3b's sweep), `full`
#              against `halved`
#   time-halve-large  the same at 10⁶ (LARGE_TREES, default W1, W3 and W4's cube and clusters at 10⁶, at κD 1, 10,
#              100, 300 and SWEEP_EPS), where an evaluation takes about a second, above the 10⁵ runs' spread
#   time-pred  CH2.1d3c3's time: CH2.1b's cases at 10⁻³, 10⁻⁶, 10⁻⁸ (W3 at 10⁶ at 10⁻⁶) and the sweep,
#              `before`, `chosen`, `predicted`
#   fit, ver   CHA.7d4's fit and held-out verification (and CH2.1d3c3's Rotation refit), as CHA.7d3's: one launch
#              per kind and κD at RANKS (default every core) ranks × 1 thread, `--work --levels --evaluations 3`, ε
#              10⁻⁶, Yukawa on W1 at FIT_N points (default 10⁶); kinds `w1` (the defaults), `bat` (`--m2l batched`),
#              `den` (`--m2l dense`), `rot` (`--m2l rotation`) and, with FIT_AVX2=1, `avx2` (`--p2p avx2`); κD in
#              FIT_KAPPAS (default 3 30 300) or VER_KAPPAS (default 10 100)
# THREADS (default every core), TIMEOUT per launch (default 3600 s), ONLY (a regular expression on the
# launch names), DRY_RUN (print the launches only), GATE=1 (wait for a quiet machine before each launch
# and repeat a contended one; QUIET, DURING and RETRIES in % of a core, default 150, 200, 2). Each launch
# writes <out-dir>/<name>.md and .err and a line in <out-dir>/runs.log. No timed run on the M6.
set -u
out=$1
shift
mkdir -p "$out"
out=$(cd "$out" && pwd)
target=${CARGO_TARGET_DIR:-target}/release/examples
B=$target/helmholtz_accuracy
X=$target/helmholtz_boxes
if [ "$(uname)" = Darwin ]; then
    export HWLOC_COMPONENTS=${HWLOC_COMPONENTS--darwin}
    cores=$(sysctl -n hw.perflevel0.physicalcpu 2> /dev/null || echo 6)
else
    # GNU nproc honours OMP_NUM_THREADS: count the cores without it.
    cores=$(env -u OMP_NUM_THREADS nproc)
fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 \
    BLIS_NUM_THREADS=1
TIMEOUT=${TIMEOUT:-3600}
THREADS=${THREADS:-$cores}
P2P=${P2P:-auto}
N=100000
SIX=1e-3,1e-4,1e-5,1e-6,1e-7,1e-8
W4S="cube sphere plummer clusters"
TREES="w1:$N w3:$N $(for d in $W4S; do echo "w4-$d:$N"; done)"
KAPPAS=${KAPPAS:-0.01 0.1 1 10 100 1000}
DENSITIES=${DENSITIES:-random constant}
DEG_TREES=${DEG_TREES:-w1:$N@16 w2:${N}x10 w2:${N}x100 w3:$N}
DEG_KAPPAS=${DEG_KAPPAS:-3 10 30 100 300 1000}
DEG_C_RULES=${DEG_C_RULES:-ch2-3h-plateau ch2-3h-fieldnorm}
SPARSE_TREES=${SPARSE_TREES:-w3:$N@2 w3:$N@4 w4-clusters:$N@2 w4-clusters:$N@4 w1:$N@2}
SWEEP_TREES=${SWEEP_TREES:-w1:$N w3:$N w4-cube:$N w4-clusters:$N}
SWEEP_KAPPAS=${SWEEP_KAPPAS:-1 3 10 30 100 300}
SWEEP_EPS=${SWEEP_EPS:-1e-3 1e-6 1e-8}
LARGE_TREES=${LARGE_TREES:-w1:1000000 w3:1000000 w4-cube:1000000 w4-clusters:1000000}
LARGE_KAPPAS=${LARGE_KAPPAS:-1 10 100 300}
CANDIDATES=${CANDIDATES:---pruning-spacing on --wave-halving on}
RANKS=${RANKS:-$cores}
FIT_N=${FIT_N:-1000000}
FIT_KAPPAS=${FIT_KAPPAS:-3 30 300}
VER_KAPPAS=${VER_KAPPAS:-10 100}
QUIET=${QUIET:-150}
DURING=${DURING:-200}
RETRIES=${RETRIES:-2}
gate=false
[ "${GATE:-0}" = 1 ] && gate=true

# `mpi <ranks>`: the launcher of r ranks of cores/r threads each.
mpi() {
    local r=$1
    if [ "$(uname)" = Darwin ]; then
        echo "mpirun --mca btl_tcp_if_include lo0 --mca oob_tcp_if_include lo0 --bind-to none --host localhost:$cores --map-by slot -n $r"
    else
        echo "mpirun --report-bindings --map-by slot:PE=$((cores / r)) --bind-to core ${HOST:+--host $HOST:$cores} -n $r"
    fi
}

# The CPU percentage of every process but ps itself outside this script's process group and the
# launch's (`others <pid>`), and but this user's FMM examples and Open MPI 5's launcher daemons
# (CH2.1d3c2's gate).
group=$(ps -o pgid= -p $$ | tr -d ' ')
others() {
    ps -A -o %cpu=,pgid=,user=,comm= | awk -v me="$group" -v launch="${1:-0}" -v user="$(id -un)" \
        '$2 != me && $2 != launch && $4 !~ /(^| |\/)ps$/ &&
         !($3 == user && $4 ~ /^(helmholtz_|prterun|prted)/) { s += $1 } END { printf "%d", s }'
}

# `record <name> <command…>`: one launch under the timeout (and the gate), its output in <name>.md
# and .err.
record() {
    local n=$1
    shift
    [[ "$n" =~ ${ONLY:-.} ]] || return 0
    if [ -n "${DRY_RUN:-}" ]; then
        echo "$n: $*"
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
            echo "# $(date '+%Y-%m-%d %H:%M:%S') $(hostname) job ${SLURM_JOB_ID:-none}"
            echo "# load: $(uptime)"
            echo "# $*"
        } > "$out/$n.err"
        timeout "$TIMEOUT" "$@" < /dev/null > "$out/$n.md" 2>> "$out/$n.err" &
        local pid=$! peak=0
        if $gate; then
            while kill -0 "$pid" 2> /dev/null; do
                sleep 5
                local now
                now=$(others "$pid")
                [ "$now" -gt "$peak" ] && peak=$now
            done
        fi
        wait "$pid"
        local status=$?
        echo "$n: exit $status, $((SECONDS - start)) s, others ${before}% before, ${peak}% peak" \
            "during, $(date +%T)" | tee -a "$out/runs.log"
        if $gate && [ "$peak" -gt "$DURING" ] && [ "$attempt" -lt "$RETRIES" ]; then
            attempt=$((attempt + 1))
            echo "$n: contended, repeat $attempt" | tee -a "$out/runs.log"
            continue
        fi
        return
    done
}

# `tree_args <tree>`: the workload and, if named, the leaf size of `<workload>[@<leaf>]`.
tree_args() {
    local w=${1%@*}
    if [ "$w" = "$1" ]; then
        echo "--workload $w"
    else
        echo "--workload $w --leaf-size ${1#*@}"
    fi
}

# `tag <tree>`: a launch name's part for a tree (`w2:100000x100@16` → `w2-100000x100-n16`).
tag() {
    echo "$1" | sed -e 's/:/-/' -e 's/@/-n/'
}

# `cand <arguments…>`: CANDIDATES less each flag (with its value) the arguments name already.
cand() {
    local named=" $* " r="" flag
    # shellcheck disable=SC2086
    set -- $CANDIDATES
    while [ $# -gt 1 ]; do
        flag=$1
        case $named in
        *" $flag "*) ;;
        *) r="$r $1 $2" ;;
        esac
        shift 2
    done
    echo "$r"
}

# `reversed <words…>`: the words in reverse order.
reversed() {
    local r=""
    for w in "$@"; do r="$w $r"; done
    echo "$r"
}

# `setting_args <setting>`: the arguments of a time stage's setting (the header).
setting_args() {
    case $1 in
    term) echo "--no-gradients --rule ch5-4b" ;;
    plateau) echo "--no-gradients --rule ch2-3h-plateau" ;;
    spaceoff) echo "--pruning-spacing off" ;;
    spaceon) echo "--pruning-spacing on" ;;
    full) echo "--wave-halving off" ;;
    halved) echo "--wave-halving on" ;;
    before | chosen | predicted) echo "--yukawa-v $1" ;;
    *)
        echo "group-d-runs.sh: unknown setting $1" >&2
        exit 2
        ;;
    esac
}

# `per_setting <prefix> <trees> <kappas> <eps> <settings>`: one launch per (tree, κ, ε, setting), the
# settings forward (`-a`), reversed (`-b`), forward (`-c`) per case, Yukawa (`--kd 0`).
per_setting() {
    local prefix=$1 trees=$2 kappas=$3 eps=$4 settings=$5
    local backward
    # shellcheck disable=SC2086
    backward=$(reversed $settings)
    for t in $trees; do
        for kappa in $kappas; do
            for e in $eps; do
                for o in a b c; do
                    local list=$settings
                    [ "$o" = b ] && list=$backward
                    for s in $list; do
                        # shellcheck disable=SC2046
                        record "$prefix-$(tag "$t")-$kappa-$e-$s-$o" $(mpi 1) "$B" --settings defaults \
                            --charges real --kd 0 $(tree_args "$t") --kim "$kappa" --eps "$e" \
                            $(setting_args "$s") $(cand $(setting_args "$s")) \
                            --p2p "$P2P" --levels --evaluations 2 --threads "$THREADS"
                    done
                done
            done
        done
    done
}

# `cases <prefix> <arguments…>`: CH2.1b's 114 cases (errors) under the arguments, Yukawa.
cases() {
    local prefix=$1
    shift
    for kappa in $KAPPAS; do
        for w in $TREES; do
            # shellcheck disable=SC2046
            record "$prefix-$(tag "$w")-$kappa" $(mpi 1) "$B" --settings defaults --charges real \
                --kd 0 --workload "$w" --kim "$kappa" --eps 1e-3,1e-6,1e-8 "$@" $(cand "$@") \
                --p2p "$P2P" --levels --threads "$THREADS"
        done
    done
    for kappa in $KAPPAS; do
        # shellcheck disable=SC2046
        record "$prefix-w3-1000000-$kappa" $(mpi 1) "$B" --settings defaults --charges real --kd 0 \
            --workload w3:1000000 --kim "$kappa" --eps 1e-6 "$@" $(cand "$@") --p2p "$P2P" \
            --levels --threads "$THREADS"
    done
}

# `complex_cases`: CH5.4b2's ends and CH5.1b's grid, as `<tree> <re> <im>` lines.
complex_cases() {
    for t in w1 w1@16; do
        for re in 100 200 300 400 500; do
            for im in 1 2.5; do echo "$t $re $im"; done
        done
        for re in 30 100 300 500; do
            for im in 500 1000; do echo "$t $re $im"; done
        done
    done
    for t in w1@16 w2 w2x100; do
        for re in 30 100 300 500; do
            for im in 1 10 30 100 300; do echo "$t $re $im"; done
        done
    done
}

# `complex_tree <tree>`: the workload arguments of a complex-k case's tree as CH5.1b and CH5.4b2 ran
# them: W1 with §9.1's N from Re kD, W1 at 10⁵ with 16 points per leaf, W2 at n = 10⁵ (the cap at 10×,
# and refined 100×).
complex_tree() {
    case $1 in
    w1) echo "--workload w1" ;;
    w1@16) echo "--workload w1:$N --leaf-size 16" ;;
    w2) echo "--workload w2:$N" ;;
    w2x100) echo "--workload w2:${N}x100" ;;
    esac
}

# `boxes <name> <tree args> <k args> <arguments…>`: the box measure under the library's defaults.
boxes() {
    local n=$1 tree=$2 k=$3
    shift 3
    # shellcheck disable=SC2046,SC2086
    record "$n" $(mpi 1) "$X" $tree $k --eps "$SIX" --charges real --m2l defaults \
        --pruning default --p2p "$P2P" "$@" $(cand "$@") --threads "$THREADS"
}

# `accuracy <name> <tree args> <k args> <arguments…>`: the errors at the samples, every setting the
# library's.
accuracy() {
    local n=$1 tree=$2 k=$3
    shift 3
    # shellcheck disable=SC2046,SC2086
    record "$n" $(mpi 1) "$B" --settings defaults --charges real $tree $k --eps "$SIX" \
        --p2p "$P2P" "$@" $(cand "$@") --levels --threads "$THREADS"
}

for stage in "$@"; do
    case $stage in
    smoke)
        for s in term plateau spaceoff spaceon full halved before chosen predicted; do
            # shellcheck disable=SC2046
            record "smoke-$s" $(mpi 1) "$B" --settings defaults --charges real --kd 0 \
                --workload w1:20000 --kim 30 --eps 1e-6 $(setting_args "$s") --p2p "$P2P" --levels \
                --threads "$THREADS"
        done
        boxes smoke-boxes "--workload w1:20000" "--kd 0 --kim 30" --rule potentials:ch2-3h-plateau
        ;;
    deg-y)
        for t in $DEG_TREES; do
            for kappa in $DEG_KAPPAS; do
                for d in $DENSITIES; do
                    accuracy "degy-$(tag "$t")-$kappa-$d" "$(tree_args "$t")" "--kd 0 --kim $kappa" \
                        --density "$d" --no-gradients --rule ch2-3h-plateau
                    boxes "degyb-$(tag "$t")-$kappa-$d" "$(tree_args "$t")" "--kd 0 --kim $kappa" \
                        --density "$d" --rule potentials:ch2-3h-plateau
                done
            done
        done
        cases degy-cases --no-gradients --rule ch2-3h-plateau
        ;;
    deg-c)
        for rule in $DEG_C_RULES; do
            while read -r t re im; do
                name="$(tag "$t")-$re-$im-$rule"
                accuracy "degc-$name" "$(complex_tree "$t")" "--kd $re --kim $im" \
                    --density constant --no-gradients --rule "$rule"
                boxes "degcb-$name" "$(complex_tree "$t")" "--kd $re --kim $im" \
                    --density constant --rule "potentials:$rule"
            done < <(complex_cases)
        done
        ;;
    norm)
        while read -r t re im; do
            boxes "norm-$(tag "$t")-$re-$im" "$(complex_tree "$t")" "--kd $re --kim $im" \
                --density constant --rule ch2-3h-norm
        done < <(complex_cases)
        ;;
    prune)
        on=(--pruning default --pruning-spacing on)
        for d in $DENSITIES; do
            for w in w1:$N w3:$N w4-sphere:$N w4-plummer:$N w4-clusters:$N; do
                for kappa in 0.01 0.1 1 3 10 30 100 300 1000; do
                    accuracy "prune-theta-$(tag "$w")-$kappa-$d" "--workload $w" \
                        "--kd 0 --kim $kappa" --density "$d" "${on[@]}"
                done
            done
            for kappa in 30 100 300 1000; do
                accuracy "prune-large-w3-1000000-$kappa-$d" "--workload w3:1000000" \
                    "--kd 0 --kim $kappa" --density "$d" "${on[@]}"
            done
            for t in w1:$N@16 w3:$N@16 w3:1000000@32; do
                for kappa in 1 3 10 30 100 300 1000; do
                    accuracy "prune-deep-$(tag "$t")-$kappa-$d" "$(tree_args "$t")" \
                        "--kd 0 --kim $kappa" --density "$d" "${on[@]}"
                done
            done
            for t in w3:1000000@32 w3:1000000@8 w1:$N@16 w3:$N@16; do
                for kappa in 35 40 50 60 70 80; do
                    accuracy "prune-transition-$(tag "$t")-$kappa-$d" "$(tree_args "$t")" \
                        "--kd 0 --kim $kappa" --density "$d" "${on[@]}"
                done
            done
            for t in $SPARSE_TREES; do
                for kappa in 1 3 10 30 100 300 1000; do
                    accuracy "prune-sparse-$(tag "$t")-$kappa-$d" "$(tree_args "$t")" \
                        "--kd 0 --kim $kappa" --density "$d" "${on[@]}"
                done
            done
        done
        ;;
    prune-boxes)
        for d in $DENSITIES; do
            for t in w1:$N w3:$N $SPARSE_TREES; do
                for kappa in 30 100 300 1000; do
                    boxes "pruneb-$(tag "$t")-$kappa-$d" "$(tree_args "$t")" "--kd 0 --kim $kappa" \
                        --density "$d" --pruning-spacing on
                done
            done
        done
        ;;
    halve)
        for h in off on; do
            cases "halve-$h" --wave-halving "$h"
            for t in $SWEEP_TREES; do
                for kappa in $SWEEP_KAPPAS; do
                    # shellcheck disable=SC2046
                    record "halve-$h-sweep-$(tag "$t")-$kappa" $(mpi 1) "$B" --settings defaults \
                        --charges real --kd 0 $(tree_args "$t") --kim "$kappa" \
                        --eps "$(echo "$SWEEP_EPS" | tr ' ' ',')" --wave-halving "$h" \
                        $(cand --wave-halving) --p2p "$P2P" --levels --threads "$THREADS"
                done
            done
        done
        ;;
    time-deg)
        per_setting "tdeg-$P2P" "w1:1000000 w3:1000000" "10 100 1000" "1e-3 1e-6 1e-8" "term plateau"
        ;;
    time-prune)
        per_setting "tprune-$P2P" "w3:1000000 w1:1000000" "300 1000" "1e-3 1e-6 1e-8" \
            "spaceoff spaceon"
        ;;
    time-halve)
        per_setting "thalve-$P2P" "$SWEEP_TREES" "$SWEEP_KAPPAS" "$SWEEP_EPS" "full halved"
        ;;
    time-halve-large)
        per_setting "thalvel-$P2P" "$LARGE_TREES" "$LARGE_KAPPAS" "$SWEEP_EPS" "full halved"
        ;;
    time-pred)
        per_setting "tpred-$P2P" "$TREES" "$KAPPAS" "1e-3 1e-6 1e-8" "before chosen predicted"
        per_setting "tpred-$P2P" w3:1000000 "$KAPPAS" 1e-6 "before chosen predicted"
        per_setting "tpreds-$P2P" "$SWEEP_TREES" "$SWEEP_KAPPAS" "$SWEEP_EPS" \
            "before chosen predicted"
        ;;
    fit | ver)
        kappas=$FIT_KAPPAS
        [ "$stage" = ver ] && kappas=$VER_KAPPAS
        kinds="w1 bat den rot"
        [ "${FIT_AVX2:-0}" = 1 ] && kinds="$kinds avx2"
        for kind in $kinds; do
            case $kind in
            w1) extra=() ;;
            bat) extra=(--m2l batched) ;;
            den) extra=(--m2l dense) ;;
            rot) extra=(--m2l rotation) ;;
            avx2) extra=(--p2p avx2) ;;
            esac
            for kappa in $kappas; do
                # shellcheck disable=SC2046
                record "$stage-$kind-$kappa" $(mpi "$RANKS") "$B" --settings defaults --charges real --kd 0 \
                    --workload "w1:$FIT_N" --kim "$kappa" --eps 1e-6 ${extra[@]+"${extra[@]}"} --work --levels \
                    --evaluations 3 --threads 1
            done
        done
        ;;
    *)
        echo "group-d-runs.sh: unknown stage $stage" >&2
        exit 2
        ;;
    esac
done
