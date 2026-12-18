#!/bin/bash
# tools/helmholtz/tasks/group-d-campaign.sh: Helmholtz group D's Kathleen campaign in one several-node
# allocation (docs/helmholtz/tasks/group-d.md, "Machine runs"): one stream of
# tools/helmholtz/tasks/group-d-runs.sh stages per node, each pinned to its node (`HOST`), the streams in
# parallel, from the repository root inside the job after the release build:
#
#     tools/helmholtz/tasks/group-d-campaign.sh <out-root> <p2p>:<stage>[,<stage>…][@<regex>] …
#
# A stream's `@<regex>` is its ONLY (group-d-runs.sh: the launches whose names match), so that one stage's
# cases split over several nodes, each case's launches (A B B A A B) on one node.
# Stream i runs on the allocation's node i (`scontrol show hostnames`), its stages one after the other
# into <out-root>/<p2p>/ (the P2P kernel and with it the machine class: `auto` AVX-512's on Kathleen,
# `avx2` AVX2's), its log in <out-root>/stream-<i>.log. A node runs one stream, so a stream's times are
# its node's alone. Fails unless there are at least as many nodes as streams.
set -u
root=$1
shift
mkdir -p "$root"
mapfile -t nodes < <(scontrol show hostnames "${SLURM_JOB_NODELIST:?inside a Slurm allocation}")
if [ "$#" -gt "${#nodes[@]}" ]; then
    echo "group-d-campaign.sh: $# streams for ${#nodes[@]} nodes" >&2
    exit 2
fi
i=0
for stream in "$@"; do
    p2p=${stream%%:*}
    stages=${stream#*:}
    only=.
    case $stages in
    *@*)
        only=${stages#*@}
        stages=${stages%%@*}
        ;;
    esac
    echo "stream $i on ${nodes[$i]}: P2P $p2p, stages $stages, launches $only" | tee -a "$root/streams.txt"
    # shellcheck disable=SC2086 # the stages, one word each
    HOST=${nodes[$i]} P2P=$p2p ONLY=$only tools/helmholtz/tasks/group-d-runs.sh "$root/$p2p" ${stages//,/ } \
        > "$root/stream-$i.log" 2>&1 &
    i=$((i + 1))
done
status=0
for _ in "$@"; do
    wait -n || status=1
done
echo "streams done, status $status" | tee -a "$root/streams.txt"
exit $status
