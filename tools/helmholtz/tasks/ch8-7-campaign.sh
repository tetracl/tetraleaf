#!/bin/bash
# tools/helmholtz/tasks/ch8-7-campaign.sh: Helmholtz CH8.7's launches at one node count, in the order the plan fixes
# (docs/helmholtz/tasks/CH8.7.md, "Machine runs"), each through tools/helmholtz/tasks/ch8-7-runs.sh, from the repository root
# inside a Kathleen job of <nodes> nodes:
#
#     tools/helmholtz/tasks/ch8-7-campaign.sh <binary> <root> <nodes> [part…]
#
# Outputs under <root>/kathleen-<nodes>n/<part>/. Parts (all, in this order, when none is named; 4 nodes all of them,
# 2 nodes cut and cap):
#   cut      W1 kD 500, W2 kD 500, W4's Plummer sphere at 40 × 1 per node: per case off, on, on, off, off, on
#   avx2     (4 nodes) W1 kD 500 and the Plummer sphere with the AVX2 class: avx2off, avx2on, avx2on, avx2off, avx2off,
#            avx2on
#   cap      W1 kD 1000 at 40 × 1: cap1024, cap4096, cap4096, cap1024, cap1024, cap4096
#   split    (4 nodes) W1 kD 500, W1 kD 1000, W3 kD 500: 40 × 1 and 4 × 10 per node, both `off`, in the order 40 × 1,
#            4 × 10, 4 × 10, 40 × 1, 40 × 1, 4 × 10
#   untimed  (4 nodes) ε 10⁻⁸ and complex k on W1 kD 500, `mem`, at 160 ranks and at 40 (10 per node)
# DRY_RUN and TIMEOUT pass through to ch8-7-runs.sh. SMOKE=1 swaps every case for the M6's smoke cases (w1k100 for W1,
# W2 and W3, w4ps for the Plummer sphere, e8s and cplxs) and runs at <nodes> × 4 ranks, for checking the script and the
# tables only.
set -u
bin=$1
root=$2
nodes=$3
shift 3
parts=("$@")
if [ ${#parts[@]} = 0 ]; then
    if [ "$nodes" = 4 ]; then
        parts=(cut avx2 cap split untimed)
    else
        parts=(cut cap)
    fi
fi
here=$(dirname "$0")
base=$root/kathleen-${nodes}n
per_node=40
[ "${SMOKE:-0}" = 1 ] && per_node=4
cores=$((per_node * nodes))
splits=$((nodes * per_node / 10))
[ "$splits" -lt 1 ] && splits=1
quarter=$((cores / 4))

# The case's name, or its smoke stand-in.
c() {
    if [ "${SMOKE:-0}" != 1 ]; then
        echo "$1"
        return
    fi
    case $1 in
        w4p) echo w4ps ;;
        e8 | cplx) echo "${1}s" ;;
        *) echo w1k100 ;;
    esac
}

# `runs <part> <ranks> <threads> <stage…>`
runs() {
    local part=$1 ranks=$2 threads=$3
    shift 3
    THREADS=$threads "$here/ch8-7-runs.sh" "$bin" "$base/$part" "$ranks" "$@"
}

# `abbaab <part> <ranks> <a> <b> <case>`: one setting per launch, A B B A A B.
abbaab() {
    local part=$1 ranks=$2 a=$3 b=$4 w
    w=$(c "$5")
    runs "$part" "$ranks" 1 "$a-$w" "$b-$w" "$b-$w" "$a-$w" "$a-$w" "$b-$w"
}

for part in "${parts[@]}"; do
    case $part in
        cut)
            for w in w1k500 w2k500 w4p; do
                abbaab cut "$cores" off on "$w"
            done
            ;;
        avx2)
            [ "$nodes" = 4 ] || [ "${SMOKE:-0}" = 1 ] || continue
            for w in w1k500 w4p; do
                abbaab avx2 "$cores" avx2off avx2on "$w"
            done
            ;;
        cap)
            abbaab cap "$cores" cap1024 cap4096 w1k1000
            ;;
        split)
            [ "$nodes" = 4 ] || [ "${SMOKE:-0}" = 1 ] || continue
            for w in w1k500 w1k1000 w3k500; do
                w=$(c "$w")
                for s in a b b a a b; do
                    if [ "$s" = a ]; then
                        runs split "$cores" 1 "off-$w"
                    else
                        runs split "$splits" 10 "off-$w"
                    fi
                done
            done
            ;;
        untimed)
            [ "$nodes" = 4 ] || [ "${SMOKE:-0}" = 1 ] || continue
            for w in e8 cplx; do
                runs untimed "$cores" 1 "mem-$(c "$w")"
                runs untimed "$quarter" 1 "mem-$(c "$w")"
            done
            ;;
        *)
            echo "unknown part $part" >&2
            exit 2
            ;;
    esac
done
