#!/bin/bash
# tools/helmholtz/tasks/ch8-6-campaign.sh: Helmholtz CH8.6b's launches at one node count, in the order the plan fixes
# (docs/helmholtz/tasks/CH8.6.md, "CH8.6b: plan", "Machine runs"), each through tools/helmholtz/tasks/ch8-6-runs.sh, from the
# repository root inside a Kathleen job of <nodes> nodes:
#
#     tools/helmholtz/tasks/ch8-6-campaign.sh <binary> <root> <nodes> [part…]
#
# Outputs under <root>/kathleen-<nodes>n/<part>/. Parts (all, in this order, when none is named):
#   strong   W1 kD 500, W1 kD 1000, W3 kD 500 at 40 × 1 per node: per case shared, assigned, assigned, shared
#   split    (4 nodes) the same at 4 × 10 per node
#   avx2     (4 nodes) W1 kD 500 and W3 kD 500 at 40 × 1 with the AVX2 class: avx2s, avx2a, avx2a, avx2s
# DRY_RUN and TIMEOUT pass through to ch8-6-runs.sh.
set -u
bin=$1
root=$2
nodes=$3
shift 3
parts=("$@")
if [ ${#parts[@]} = 0 ]; then
    parts=(strong split avx2)
fi
here=$(dirname "$0")
base=$root/kathleen-${nodes}n
cores=$((40 * nodes))
splits=$((4 * nodes))

# `runs <part> <ranks> <threads> <stage…>`
runs() {
    local part=$1 ranks=$2 threads=$3
    shift 3
    THREADS=$threads "$here/ch8-6-runs.sh" "$bin" "$base/$part" "$ranks" "$@"
}

for part in "${parts[@]}"; do
    case $part in
        strong)
            for w in w1k500 w1k1000 w3k500; do
                runs strong "$cores" 1 "shared-$w" "assigned-$w" "assigned-$w" "shared-$w"
            done
            ;;
        split)
            [ "$nodes" = 4 ] || continue
            for w in w1k500 w1k1000 w3k500; do
                runs split "$splits" 10 "shared-$w" "assigned-$w" "assigned-$w" "shared-$w"
            done
            ;;
        avx2)
            [ "$nodes" = 4 ] || continue
            for w in w1k500 w3k500; do
                runs avx2 "$cores" 1 "avx2s-$w" "avx2a-$w" "avx2a-$w" "avx2s-$w"
            done
            ;;
        *)
            echo "unknown part $part" >&2
            exit 2
            ;;
    esac
done
