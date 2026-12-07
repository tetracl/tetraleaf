#!/bin/bash
# tools/helmholtz/ch5-4-runs.sh: the machine runs of Helmholtz CH5.4, complex k's degree term by the
# field's norm (docs/helmholtz/tasks/CH5.4a.md, "Machine runs"), from the repository root after
#
#     cargo build --release -p tetraleaf-validate --example helmholtz_boxes --example helmholtz_calibrate
#     tools/helmholtz/ch5-4-runs.sh <out-dir> <stage…>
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

# `record <name> <command…>`: one launch under the timeout, its output in <name>.md and .err; skipped
# where <name>.md exists and SKIP_DONE is set.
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
    local start=$SECONDS
    {
        echo "# $(date '+%Y-%m-%d %H:%M:%S') $(hostname) job ${SLURM_JOB_ID:-none}"
        echo "# load: $(uptime)"
        echo "# $*"
    } > "$out/$n.err"
    timeout "$TIMEOUT" "$@" < /dev/null > "$out/$n.md" 2>> "$out/$n.err"
    local status=$?
    echo "$n: exit $status, $((SECONDS - start)) s, $(date +%T)" | tee -a "$out/runs.log"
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

# `cache <tree> <re> <im>`: the reference cache of a case (one directory per case).
cache() {
    local d
    d="$out/cache/$(tag "$1")-$2-$3-constant"
    mkdir -p "$d"
    echo "--reference-cache $d"
}

# `boxes <stage> <tree> <re> <im> <rule> [<eps>]`: one `helmholtz_boxes` launch.
boxes() {
    local stage=$1 t=$2 re=$3 im=$4 r=$5 e=${6:-$EPS}
    # shellcheck disable=SC2046
    record "$stage-$(tag "$t")-$re-$im-$(rule_tag "$r")-$CLASS" $(mpi 1) "$X" $(tree_args "$t") \
        --kd "$re" --kim "$im" --eps "$e" --density constant "${COMMON[@]}" $(cache "$t" "$re" "$im") \
        --m2l defaults $(rule_args "$r")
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
                        boxes need "$t" "$re" "$im" "$r"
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
                        if [ "$r" = default ] && [ -s "$out/need-$(tag "$t")-$re-$im-default-$CLASS.md" ]; then
                            continue
                        fi
                        SKIP_DONE=1 boxes window "$t" "$re" "$im" "$r"
                    done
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
