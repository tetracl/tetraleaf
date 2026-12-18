#!/bin/bash
# tools/helmholtz/tasks/ch8-9-campaign.sh: Helmholtz CH8.9's launches at one node count, in the order the plan fixes
# (docs/helmholtz/tasks/CH8.9.md, "Machine runs"), each through tools/helmholtz/tasks/ch8-9-runs.sh, from the repository root
# inside a Kathleen job of <nodes> nodes:
#
#     tools/helmholtz/tasks/ch8-9-campaign.sh <binary> <root> <nodes> [part…]
#
# Outputs under <root>/kathleen-<nodes>n/<part>/. Parts (all, in this order, when none is named; 4 nodes all of them,
# 1 and 2 nodes memory):
#   timed    (4 nodes) at 40 × 1 per node, W1 kD 1000 then W3 kD 500, each c4, c1, c1, c4, c1, c4 (A B B A B A, three
#            launches per setting)
#   memory   at 40 × 1 per node, W1 kD 1000 and W3 kD 500: c4mem, c1mem
#   counted  (4 nodes) at 160 ranks per node, oversubscribed (CH8.2's counted cases), W3 kD 500 then W1 kD 500: c4mem,
#            c1mem (the largest launch last: PSM2's contexts)
# DRY_RUN and TIMEOUT pass through to ch8-9-runs.sh. SMOKE=1 swaps every case for w1k100 and runs at <nodes> × 4 ranks
# (counted at <nodes> × 8), for checking the script and the tables only.
set -u
bin=$1
root=$2
nodes=$3
shift 3
parts=("$@")
if [ ${#parts[@]} = 0 ]; then
    if [ "$nodes" = 4 ]; then
        parts=(timed memory counted)
    else
        parts=(memory)
    fi
fi
here=$(dirname "$0")
base=$root/kathleen-${nodes}n
per_node=40
[ "${SMOKE:-0}" = 1 ] && per_node=4
cores=$((per_node * nodes))
many=$((4 * cores))
[ "${SMOKE:-0}" = 1 ] && many=$((2 * cores))

# The case's name, or its smoke stand-in.
c() {
    if [ "${SMOKE:-0}" = 1 ]; then
        echo w1k100
    else
        echo "$1"
    fi
}

# `runs <part> <ranks> <stage…>`
runs() {
    local part=$1 ranks=$2
    shift 2
    "$here/ch8-9-runs.sh" "$bin" "$base/$part" "$ranks" "$@"
}

for part in "${parts[@]}"; do
    case $part in
        timed)
            [ "$nodes" = 4 ] || [ "${SMOKE:-0}" = 1 ] || continue
            for w in $(c w1k1000) $(c w3k500); do
                runs timed "$cores" "c4-$w" "c1-$w" "c1-$w" "c4-$w" "c1-$w" "c4-$w"
            done
            ;;
        memory)
            for w in $(c w1k1000) $(c w3k500); do
                runs memory "$cores" "c4mem-$w" "c1mem-$w"
            done
            ;;
        counted)
            [ "$nodes" = 4 ] || [ "${SMOKE:-0}" = 1 ] || continue
            for w in $(c w3k500) $(c w1k500); do
                LAUNCHER=oversubscribed runs counted "$many" "c4mem-$w" "c1mem-$w"
            done
            ;;
        *)
            echo "unknown part $part" >&2
            exit 2
            ;;
    esac
done
