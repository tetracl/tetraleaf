#!/bin/bash
# tools/helmholtz/tasks/ch8-2-campaign.sh: Helmholtz CH8.2's launches at one node count, in the order the plan fixes
# (docs/helmholtz/tasks/CH8.2.md, "Machine runs"), each through tools/helmholtz/tasks/ch8-2-runs.sh, from the repository root
# inside a Kathleen job of <nodes> nodes:
#
#     tools/helmholtz/tasks/ch8-2-campaign.sh <binary> <root> <nodes> [part…]
#
# Outputs under <root>/kathleen-<nodes>n/<part>/. Parts (all, in this order, when none is named):
#   strong   W1 kD 500, W1 kD 1000, W3 kD 500 at 40 × 1 and 4 × 10 per node, the defaults: the splits in A B B A order
#   weak     W1 at about 12,400 points per rank (kD 250, 354, 500 at 1, 2, 4 nodes) and W3 at kD 500 with 0.5, 1, 2 × 10⁶
#            points, 40 × 1, two launches each (at 4 nodes W1 and at 2 nodes W3 are strong's cases, not repeated)
#   cut      (2 and 4 nodes) the cut off and on, A B B A, W1 kD 500 and W3 kD 500, AVX-512 and AVX2, 40 × 1
#   cap      (2 and 4 nodes) the byte cap 1 GiB, 4 GiB per node and off, A B C C B A, W1 kD 1000 and W3 kD 500, 40 × 1
#   memory   the node's peak Pss (the sampler, not timed): strong's cases at 40 × 1; at 2 and 4 nodes also the cap's
#            settings on W1 kD 1000 and W3 kD 500
#   routing  (4 nodes) the direct exchange against the tree, W1 kD 1000, 40 × 1, one launch each
#   counted  (4 nodes; last, since a failed oversubscribed launch can leave the nodes' HFI contexts busy) 80 and 160
#            ranks per node, W1 kD 500 and W3 kD 500, not timed
# DRY_RUN and TIMEOUT pass through to ch8-2-runs.sh.
set -u
bin=$1
root=$2
nodes=$3
shift 3
parts=("$@")
if [ ${#parts[@]} = 0 ]; then
    parts=(strong weak cut cap memory routing counted)
fi
here=$(dirname "$0")
base=$root/kathleen-${nodes}n
cores=$((40 * nodes))
splits=$((4 * nodes))

# `runs <part> <ranks> <threads> <stage…>`
runs() {
    local part=$1 ranks=$2 threads=$3
    shift 3
    THREADS=$threads "$here/ch8-2-runs.sh" "$bin" "$base/$part" "$ranks" "$@"
}

for part in "${parts[@]}"; do
    case $part in
        strong)
            cases=(base-w1k500 base-w1k1000 base-w3k500)
            runs strong "$cores" 1 "${cases[@]}"
            runs strong "$splits" 10 "${cases[@]}"
            runs strong "$splits" 10 "${cases[@]}"
            runs strong "$cores" 1 "${cases[@]}"
            ;;
        weak)
            case $nodes in
                1) cases=(base-w1k250 base-w3hk500) ;;
                2) cases=(base-w1k354) ;;
                4) cases=(base-w3dk500) ;;
                *) cases=() ;;
            esac
            if [ ${#cases[@]} -gt 0 ]; then
                runs weak "$cores" 1 "${cases[@]}"
                runs weak "$cores" 1 "${cases[@]}"
            fi
            ;;
        cut)
            [ "$nodes" -ge 2 ] || continue
            for w in w1k500 w3k500; do
                runs cut "$cores" 1 "base-$w" "cuton-$w" "cuton-$w" "base-$w"
                runs cut "$cores" 1 "avx2-$w" "avx2on-$w" "avx2on-$w" "avx2-$w"
            done
            ;;
        cap)
            [ "$nodes" -ge 2 ] || continue
            for w in w1k1000 w3k500; do
                runs cap "$cores" 1 "base-$w" "cap4096-$w" "capoff-$w" "capoff-$w" "cap4096-$w" "base-$w"
            done
            ;;
        memory)
            runs memory "$cores" 1 mem-w1k500 mem-w1k1000 mem-w3k500
            if [ "$nodes" -ge 2 ]; then
                runs memory "$cores" 1 mem4096-w1k1000 memoff-w1k1000 mem4096-w3k500 memoff-w3k500
            fi
            ;;
        routing)
            [ "$nodes" = 4 ] || continue
            runs routing "$cores" 1 base-w1k1000 direct-w1k1000
            ;;
        counted)
            [ "$nodes" = 4 ] || continue
            runs counted $((80 * nodes)) 1 counted-w1k500 counted-w3k500
            runs counted $((160 * nodes)) 1 counted-w1k500 counted-w3k500
            ;;
        *)
            echo "unknown part $part" >&2
            exit 2
            ;;
    esac
done
