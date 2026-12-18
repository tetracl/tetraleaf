#!/bin/bash
# tools/helmholtz/tasks/ch5-4-runs.sh: the machine runs of Helmholtz CH5.4, complex k's degree term by the
# field's norm (docs/helmholtz/tasks/CH5.4a.md, "Machine runs"), from the repository root after
#
#     cargo build --release -p tetraleaf-validate --example helmholtz_boxes --example helmholtz_calibrate
#     tools/helmholtz/tasks/ch5-4-runs.sh <out-dir> <stage…>
#
# On Kathleen <out-dir> lies outside the tree, at the root's runs/ch5-4a/<class>
# (/scratch/scratch/ucahtbe/fmm/runs/…): tools/kathleen/sync.sh deletes whatever exists only on
# Kathleen in the tree; on locust likewise outside the synced copy.
#
# Accuracy only, nothing timed for a decision: every launch runs `helmholtz_boxes` on one rank with every
# core, complex charges, gradients, the constant density (the record's worst for the degrees), the
# library's defaults with its pruning (`--m2l defaults --pruning default`), D1's six ε, and the box measure
# of the deepest level against the direct sum. W1 is W1's sphere at §9.1's N (from Re kD), W1@16 at 10⁵
# points with 16 per leaf. P2P names the P2P kernel and with it the machine class (`--p2p`; empty: the
# machine's own); the launch names end with CLASS (default: P2P, or `native`). References are cached per
# case in <out-dir>/cache. Launches are named `<stage>-<tree>-<re>-<im>-<rule>-<class>`, the rule
# `default` (the library's, no `--complex`), `f<f>` (`scaled:1e9,0,<f>`: every level and the waves at
# ε / f) or the `--complex` value with `:` and `,` as `_`. Stages:
#   smoke  W1@16 at 500 + 7i, 10⁻⁵, under the default, f100 and CANDIDATE (a check of the script)
#   need   NEED_TREES (default W1, W1@16) at Re kD in NEED_RE (default 100 300 500) × Im kD in NEED_IM
#          (default 3 4 5 6 7 8 10) under the default and f in FACTORS (default 10 30 100 300 1000)
#   scans  `helmholtz_calibrate --scan levels` (Rotation, pruning off, D1's six ε) on W1@16 at SCAN_CASES
#          (default 500/6 500/7 300/7; `<re>/<im>[/<level>]`)
#   window WINDOW_TREES (default W1, W1@16) at Re kD in WINDOW_RE (default 100 200 300 400 500) × Im kD
#          in WINDOW_IM (default 3 4 5 6 7 8 9 10) under each of WINDOW_RULES (default: `default` and
#          CANDIDATE); a launch whose output exists is skipped (the need stage's `default` launches)
# Helmholtz CH5.4b (docs/helmholtz/tasks/CH5.4b.md, "Machine runs") names every rule, so that no launch
# reads the binary's default: OLD (default `scaled:12,0.1,100`, CH5_1B_COMPLEX, the default before CH5.4b)
# and CANDIDATE (CH5.4b's `norm:12,0.1,100,1.7320508,0.8660254`, set by the caller). Its stages:
#   ends   ENDS_TREES (default W1, W1@16) at Re kD in ENDS_LOW_RE (default 100 200 300 400 500) × Im kD
#          in ENDS_LOW_IM (default 2.5) and Re kD in ENDS_HIGH_RE (default 30 100 300 500) × Im kD in
#          ENDS_HIGH_IM (default 500 1000), under OLD and CANDIDATE
#   random W1 with random charges at the window's cases and the ends', under OLD and CANDIDATE
#   form   WINDOW_TREES at the window's cases under CANDIDATE, the diagonal form off and on (`--diagonal
#          off,default`: the form's levels on RCR, then the default), its added error in one launch
#          (the window's CANDIDATE launches repeat the second run)
#   f1000  W1 at 500 + {F1000_IM}i (default 6 7 8), ε = 10⁻³, under f1000, f300 and CANDIDATE, each with
#          `--diagonal off,default`, and at 500 + 7i under f1000 with `--study m2l`
#   weak   CH5.2's WEAK_TREES (default W2 at §9.1's N and W3 at 10⁶) at its weakly damped k with
#          Im kD ≥ 3 (WEAK_CASES, default 30/3 100/3 100/10 300/3 300/10 300/30 500/3 500/10 500/30
#          500/50), both densities, under CANDIDATE, `--diagonal off,default` (CH5.2's launch); its
#          references cached as CH5.2's (`<tree>-<re>-<im>-<density>`)
#   time   W1 with random charges at TIME_CASES (default 100/5 300/5 500/5 500/10 500/30 500/100 30/300)
#          × ε in TIME_EPS (default 1e-3 1e-5 1e-8), OLD against CANDIDATE, one rule and ε per launch in
#          the order A B B A per case (OLD, CANDIDATE, CANDIDATE, OLD; the launch names end `-a`/`-b`)
# Helmholtz CH5.4b1 (docs/helmholtz/tasks/CH5.4b1.md): FORM (default empty) runs `need` and `window` with
# `--diagonal FORM` (`level`: the diagonal form's classes at each level's ε_l, `DiagonalTolerance::Level`;
# `off,level`: the form off, then at ε_l, its added error in one launch), the launch names' rule part
# ending `-FORM` with `,` as `_`.
# Helmholtz CH5.4b2 (docs/helmholtz/tasks/CH5.4b2.md, "Taken up") runs CH5.4b1's signed-off candidate, the
# model with the form at ε_l: CANDIDATE named with FieldNorm::MODEL's digits by the caller
# (`norm:12,0.1,100,1.1547005383792515,0.5773502691896258`), and each rule's diagonal form named too:
# CAND_FORM (default `level`) for CANDIDATE and OLD_FORM (default `fmm`, the form at ε, the default
# before CH5.4b2) for OLD, in `ends`, `random`, `time` (the launch names' rule part ending `-<form>`) and
# `ch51b`; `weak` runs CANDIDATE with `--diagonal off,CAND_FORM`. Its defaults: ENDS_LOW_IM `1 2.5` (the
# model departs from the ramp only from Im kD ≈ 3.65; below it the form at ε_l is the change), WEAK_CASES
# CH5.2's 22 (Re kD 30–500 × Im kD 0.1–50 with Im kD ≤ Re kD / 10). Its stage:
#   ch51b  CH5.1b's runs under CANDIDATE: its `grid` (CH51B_TREES, default W1@16, W2 and W2x100 at 10⁵,
#          at Re kD 30 100 300 500 × Im kD 1 10 30 100 300, the constant density) and its `w1` (W1 at
#          §9.1's N at Re kD 10 30 100 300 500 × the same Im kD, random and constant densities)
# GATE=1 waits for a quiet machine before each launch and repeats a contended one (QUIET, DURING,
# RETRIES in % of a core, default 150, 200, 2; tools/helmholtz/ch2-1d3c2-runs.sh's gate): for `time` on
# locust.
# CANDIDATE (default the model, `norm:12,0.1,100,1.1547005,0.57735027`: CH5.1b's ramp with
# FieldNorm::MODEL). TIMEOUT per launch (default 3600 s), ONLY (a regular expression on the launch names),
# DRY_RUN (print the launches only). Each launch writes <out-dir>/<name>.md and .err and a line in
# <out-dir>/runs.log.
set -u
out=$1
shift
mkdir -p "$out/cache"
out=$(cd "$out" && pwd)
target=${CARGO_TARGET_DIR:-target}/release/examples
X=$target/helmholtz_boxes
C=$target/helmholtz_calibrate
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
W16=w1:100000@16
P2P=${P2P:-}
CLASS=${CLASS:-${P2P:-native}}
CANDIDATE=${CANDIDATE:-norm:12,0.1,100,1.1547005,0.57735027}
NEED_TREES=${NEED_TREES:-w1 $W16}
NEED_RE=${NEED_RE:-100 300 500}
NEED_IM=${NEED_IM:-3 4 5 6 7 8 10}
FACTORS=${FACTORS:-10 30 100 300 1000}
SCAN_CASES=${SCAN_CASES:-500/6 500/7 300/7}
WINDOW_TREES=${WINDOW_TREES:-w1 $W16}
WINDOW_RE=${WINDOW_RE:-100 200 300 400 500}
WINDOW_IM=${WINDOW_IM:-3 4 5 6 7 8 9 10}
WINDOW_RULES=${WINDOW_RULES:-default $CANDIDATE}
EPS=${EPS:-1e-3,1e-4,1e-5,1e-6,1e-7,1e-8}
OLD=${OLD:-scaled:12,0.1,100}
ENDS_TREES=${ENDS_TREES:-w1 $W16}
ENDS_LOW_RE=${ENDS_LOW_RE:-100 200 300 400 500}
ENDS_LOW_IM=${ENDS_LOW_IM:-1 2.5}
ENDS_HIGH_RE=${ENDS_HIGH_RE:-30 100 300 500}
ENDS_HIGH_IM=${ENDS_HIGH_IM:-500 1000}
F1000_IM=${F1000_IM:-6 7 8}
WEAK_TREES=${WEAK_TREES:-w2 w3:1000000}
WEAK_CASES=${WEAK_CASES:-30/0.1 30/0.3 30/1 30/3 100/0.1 100/0.3 100/1 100/3 100/10 300/0.1 300/0.3 300/1 300/3 300/10 300/30 500/0.1 500/0.3 500/1 500/3 500/10 500/30 500/50}
CAND_FORM=${CAND_FORM:-level}
OLD_FORM=${OLD_FORM:-fmm}
CH51B_TREES=${CH51B_TREES:-w1:100000@16 w2:100000 w2:100000x100}
CH51B_RE=${CH51B_RE:-30 100 300 500}
CH51B_W1_RE=${CH51B_W1_RE:-10 30 100 300 500}
CH51B_IM=${CH51B_IM:-1 10 30 100 300}
TIME_CASES=${TIME_CASES:-100/5 300/5 500/5 500/10 500/30 500/100 30/300}
TIME_EPS=${TIME_EPS:-1e-3 1e-5 1e-8}
QUIET=${QUIET:-150}
DURING=${DURING:-200}
RETRIES=${RETRIES:-2}
gate=false
[ "${GATE:-0}" = 1 ] && gate=true
COMMON=(--charges complex --pruning default --threads "$cores")
if [ -n "$P2P" ]; then
    COMMON+=(--p2p "$P2P")
fi

# `mpi <ranks>`: the launcher of r ranks of cores/r threads each.
mpi() {
    local r=$1
    if [ "$(uname)" = Darwin ]; then
        echo "mpirun --mca btl_tcp_if_include lo0 --mca oob_tcp_if_include lo0 --bind-to none --host localhost:$cores --map-by slot -n $r"
    else
        echo "mpirun --report-bindings --map-by slot:PE=$((cores / r)) --bind-to core -n $r"
    fi
}

# The CPU percentage of every process but ps itself outside this script's process group and the
# launch's (`others <pid>`), and but this user's FMM examples and Open MPI 5's launcher daemons
# (tools/helmholtz/ch2-1d3c2-runs.sh's gate, unchanged).
group=$(ps -o pgid= -p $$ | tr -d ' ')
others() {
    ps -A -o %cpu=,pgid=,user=,comm= | awk -v me="$group" -v launch="${1:-0}" -v user="$(id -un)" \
        '$2 != me && $2 != launch && $4 !~ /(^| |\/)ps$/ &&
         !($3 == user && $4 ~ /^(helmholtz_|prterun|prted)/) { s += $1 } END { printf "%d", s }'
}

# `record <name> <command…>`: one launch under the timeout (and the gate), its output in <name>.md and
# .err; skipped where <name>.md exists and SKIP_DONE is set.
record() {
    local n=$1
    shift
    [[ "$n" =~ ${ONLY:-.} ]] || return 0
    if [ -n "${SKIP_DONE:-}" ] && [ -s "$out/$n.md" ]; then
        return 0
    fi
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

# `tag <tree>`: a launch name's part for a tree (`w1:100000@16` → `w1-100000-n16`).
tag() {
    echo "$1" | sed -e 's/:/-/' -e 's/@/-n/'
}

# `rule_args <rule>`: the `--complex` option of a rule (`default`: none; `f<f>`: every level at ε / f).
rule_args() {
    case $1 in
    default) ;;
    f*) echo "--complex scaled:1e9,0,${1#f}" ;;
    *) echo "--complex $1" ;;
    esac
}

# `rule_tag <rule>`: a launch name's part for a rule (`norm:12,0.1,…` → `norm_12_0.1_…`).
rule_tag() {
    echo "$1" | tr ':,' '__'
}

# `cache <tree> <re> <im> [<density>]`: the reference cache of a case (one directory per case and
# density, named as CH5.1b's and CH5.2's, so that their caches seed these).
cache() {
    local d
    d="$out/cache/$(tag "$1")-$2-$3-${4:-constant}"
    mkdir -p "$d"
    echo "--reference-cache $d"
}

# `boxes <stage> <tree> <re> <im> <rule> [<eps> [<density> [<suffix> [<extra>…]]]]`: one
# `helmholtz_boxes` launch; the suffix (with its leading `-`) ends the rule's part of the name, the extra
# arguments follow the rule's.
boxes() {
    local stage=$1 t=$2 re=$3 im=$4 r=$5 e=${6:-$EPS} d=${7:-constant} sfx=${8:-}
    shift 5
    shift $(($# < 3 ? $# : 3))
    local dn=""
    [ "$d" = constant ] || dn="-$d"
    # shellcheck disable=SC2046
    record "$stage-$(tag "$t")-$re-$im$dn-$(rule_tag "$r")$sfx-$CLASS" $(mpi 1) "$X" $(tree_args "$t") \
        --kd "$re" --kim "$im" --eps "$e" --density "$d" "${COMMON[@]}" $(cache "$t" "$re" "$im" "$d") \
        --m2l defaults $(rule_args "$r") "$@"
}

# `form_boxes <stage> <tree> <re> <im> <rule>`: `boxes` with FORM's `--diagonal`, where FORM is set.
form_boxes() {
    if [ -n "${FORM:-}" ]; then
        boxes "$@" "$EPS" constant "-$(echo "$FORM" | tr ',' '_')" --diagonal "$FORM"
    else
        boxes "$@"
    fi
}

# `form_tag`: the name's suffix FORM gives (empty without it).
form_tag() {
    [ -n "${FORM:-}" ] && echo "-$(echo "$FORM" | tr ',' '_')"
}

# `rule_boxes <stage> <tree> <re> <im> <rule> [<eps> [<density> [<suffix>]]]`: `boxes` with the rule's
# diagonal form (CAND_FORM for CANDIDATE, OLD_FORM for OLD, none otherwise), the form ending the name's
# rule part before the suffix.
rule_boxes() {
    local f=""
    [ "$5" = "$CANDIDATE" ] && f=$CAND_FORM
    [ "$5" = "$OLD" ] && f=$OLD_FORM
    if [ -n "$f" ]; then
        boxes "$1" "$2" "$3" "$4" "$5" "${6:-$EPS}" "${7:-constant}" "-$f${8:-}" --diagonal "$f"
    else
        boxes "$@"
    fi
}

# `ends_cases`: the ends' cases, `<re>/<im>` per line.
ends_cases() {
    for re in $ENDS_LOW_RE; do for im in $ENDS_LOW_IM; do echo "$re/$im"; done; done
    for re in $ENDS_HIGH_RE; do for im in $ENDS_HIGH_IM; do echo "$re/$im"; done; done
}

# `window_cases`: the window's cases, `<re>/<im>` per line.
window_cases() {
    for re in $WINDOW_RE; do for im in $WINDOW_IM; do echo "$re/$im"; done; done
}

for stage in "$@"; do
    case $stage in
    smoke)
        for r in default f100 "$CANDIDATE"; do
            boxes smoke "$W16" 500 7 "$r" 1e-5
        done
        ;;
    need)
        for t in $NEED_TREES; do
            for re in $NEED_RE; do
                for im in $NEED_IM; do
                    for r in default $(for f in $FACTORS; do echo "f$f"; done); do
                        form_boxes need "$t" "$re" "$im" "$r"
                    done
                done
            done
        done
        ;;
    scans)
        for c in $SCAN_CASES; do
            IFS=/ read -r re im level <<< "$c"
            only=()
            name="scans-$(tag "$W16")-$re-$im"
            if [ -n "$level" ]; then
                only=(--level "$level")
                name="$name-l$level"
            fi
            # shellcheck disable=SC2046
            record "$name-$CLASS" $(mpi 1) "$C" --workload "${W16%@*}" --leaf-size "${W16#*@}" \
                --kd "$re" --kim "$im" --eps "$EPS" --density constant --charges complex \
                --scan levels --threads "$cores" ${only[@]+"${only[@]}"}
        done
        ;;
    window)
        for t in $WINDOW_TREES; do
            for re in $WINDOW_RE; do
                for im in $WINDOW_IM; do
                    for r in $WINDOW_RULES; do
                        # The need stage's `default` launch of the same case serves here.
                        if [ "$r" = default ] && [ -s "$out/need-$(tag "$t")-$re-$im-default$(form_tag)-$CLASS.md" ]; then
                            continue
                        fi
                        SKIP_DONE=1 form_boxes window "$t" "$re" "$im" "$r"
                    done
                done
            done
        done
        ;;
    ends)
        for t in $ENDS_TREES; do
            for c in $(ends_cases); do
                for r in $OLD $CANDIDATE; do
                    rule_boxes ends "$t" "${c%/*}" "${c#*/}" "$r"
                done
            done
        done
        ;;
    random)
        for c in $(window_cases) $(ends_cases); do
            for r in $OLD $CANDIDATE; do
                rule_boxes random w1 "${c%/*}" "${c#*/}" "$r" "$EPS" random
            done
        done
        ;;
    form)
        for t in $WINDOW_TREES; do
            for c in $(window_cases); do
                boxes form "$t" "${c%/*}" "${c#*/}" "$CANDIDATE" "$EPS" constant -offon --diagonal off,default
            done
        done
        ;;
    f1000)
        for im in $F1000_IM; do
            for r in f1000 f300 $CANDIDATE; do
                boxes f1000 w1 500 "$im" "$r" 1e-3 constant -offon --diagonal off,default
            done
        done
        boxes f1000 w1 500 7 f1000 1e-3 constant -study --study m2l
        ;;
    weak)
        for t in $WEAK_TREES; do
            for c in $WEAK_CASES; do
                for d in random constant; do
                    boxes weak "$t" "${c%/*}" "${c#*/}" "$CANDIDATE" "$EPS" "$d" "-off_$CAND_FORM" \
                        --diagonal "off,$CAND_FORM"
                done
            done
        done
        ;;
    time)
        for c in $TIME_CASES; do
            for e in $TIME_EPS; do
                rule_boxes time w1 "${c%/*}" "${c#*/}" "$OLD" "$e" random "-$e-a"
                rule_boxes time w1 "${c%/*}" "${c#*/}" "$CANDIDATE" "$e" random "-$e-a"
                rule_boxes time w1 "${c%/*}" "${c#*/}" "$CANDIDATE" "$e" random "-$e-b"
                rule_boxes time w1 "${c%/*}" "${c#*/}" "$OLD" "$e" random "-$e-b"
            done
        done
        ;;
    ch51b)
        for t in $CH51B_TREES; do
            for re in $CH51B_RE; do
                for im in $CH51B_IM; do
                    rule_boxes ch51b "$t" "$re" "$im" "$CANDIDATE"
                done
            done
        done
        for re in $CH51B_W1_RE; do
            for im in $CH51B_IM; do
                for d in random constant; do
                    rule_boxes ch51b w1 "$re" "$im" "$CANDIDATE" "$EPS" "$d"
                done
            done
        done
        ;;
    *)
        echo "ch5-4-runs.sh: unknown stage $stage" >&2
        exit 2
        ;;
    esac
done
