#!/bin/bash
# tools/helmholtz/tasks/group-c-locust.sh: Helmholtz group C's locust session (docs/helmholtz/tasks/group-c.md, "Machine runs"),
# one detached sequence from the branch's tree on locust after both binaries are built:
#
#     tools/helmholtz/tasks/group-c-locust.sh <main binary> <branch binary> <out-dir> [<stage>…]
#
# Every stage is tools/helmholtz/tasks/group-c-runs.sh's with GATE=1 (the quiet gate), in this order unless stages are named:
#   ab        CH4.7b2c's parts at 4 × 18 and CH4.7b2d2's W2 at kD = 10, 10⁻⁸: main against the branch
#   ranks     CH4.3f at 1 × 72, 2 × 36, 4 × 18, 72 × 1: main (<out>/ranks-main) and the branch (<out>/ranks-branch,
#             with `--wave-sources ranks` too)
#   isolate   CHA.13a on NEON, the branch
#   cache     CHA.7d5's held-out W1 at kD = 250, 350, 400, main (today's constants; the measured times are the input)
#   campaign  CH4.7b2b's campaign, the branch: `rules`, `build`, `decided` and `matrices` (CHOICES)
#   leaves    CH4.7c's A11, the branch
# A line per stage in <out-dir>/locust.log. Times are read on a quiet locust only (the gate), never asserted.
set -u
main=$1 branch=$2 out=$3
shift 3
stages=("$@")
[ ${#stages[@]} = 0 ] && stages=(ab ranks isolate cache campaign leaves)
runs=$(dirname "$0")/group-c-runs.sh
mkdir -p "$out"
export GATE=1 MACHINE=L
for stage in "${stages[@]}"; do
    echo "$(date '+%Y-%m-%d %H:%M:%S') start $stage" >> "$out/locust.log"
    case $stage in
    ab) "$runs" "$out" ab "$main" "$branch" ;;
    ranks)
        "$runs" "$out/ranks-main" ranks "$main"
        WAVE_SOURCES=1 "$runs" "$out/ranks-branch" ranks "$branch"
        ;;
    isolate) "$runs" "$out" isolate "$branch" ;;
    cache) "$runs" "$out" cache "$main" ;;
    campaign) CHOICES=${CHOICES:-rules build decided matrices} "$runs" "$out" campaign "$branch" ;;
    leaves) "$runs" "$out" leaves "$branch" ;;
    *) echo "unknown stage $stage" >> "$out/locust.log" ;;
    esac
    echo "$(date '+%Y-%m-%d %H:%M:%S') end $stage" >> "$out/locust.log"
done
echo "$(date '+%Y-%m-%d %H:%M:%S') done" >> "$out/locust.log"
