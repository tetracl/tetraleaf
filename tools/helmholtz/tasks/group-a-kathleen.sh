#!/bin/bash
# tools/helmholtz/tasks/group-a-kathleen.sh: Helmholtz group A's Kathleen job (docs/helmholtz/tasks/group-a.md, "Machine runs"),
# one exclusive `singlenode` node, from the branch's tree:
#
#     tools/kathleen/submit.sh --exclude=node-c11b-004,node-c11b-013 --time=06:00:00 -- \
#         run.sbatch 'tools/helmholtz/tasks/group-a-kathleen.sh <main tree> <anchor tree> <out-dir>'
#
# Stages (STAGES, default "ab anchor aligned"):
#   ab       CHA.6c's A/B on AVX-512: release builds of the harness in <main tree> and here, then
#            tools/helmholtz/cha-5d-ab.py on tools/helmholtz/tasks/group-a-lines.txt into <out-dir>/ab
#   anchor   CHA.6d's anchor, host only, normal builds: tools/helmholtz/tasks/group-a-anchor.sh <anchor tree> . <out-dir>/anchor
#   aligned  the same with both sides' loops aligned (-C llvm-args=-align-loops=64; target-aligned) into
#            <out-dir>/anchor-aligned (review 2026-12-14, B33)
# <out-dir> outside every tree (sync.sh deletes what exists only on Kathleen in a tree).
set -u
MAIN=$(cd "$1" && pwd) ANCHOR=$(cd "$2" && pwd) OUT=$3
mkdir -p "$OUT"
OUT=$(cd "$OUT" && pwd)
here=$(pwd)
status=0
for stage in ${STAGES:-ab anchor aligned}; do
    echo "[$(date +%T)] stage $stage on $(hostname)"
    case $stage in
        ab)
            for dir in "$MAIN" "$here"; do
                (cd "$dir" && CARGO_TARGET_DIR=target cargo build -q --release -p tetraleaf-validate \
                    --example helmholtz_accuracy --example helmholtz_boxes --example helmholtz_fmm3d) || exit 1
            done
            python3 tools/helmholtz/cha-5d-ab.py "$MAIN/target/release/examples" "$here/target/release/examples" \
                "$OUT/ab" tools/helmholtz/tasks/group-a-lines.txt || status=1
            ;;
        anchor)
            BACKENDS=host tools/helmholtz/tasks/group-a-anchor.sh "$ANCHOR" "$here" "$OUT/anchor" || status=1
            ;;
        aligned)
            RUSTFLAGS='-C llvm-args=-align-loops=64' TARGET_A="$ANCHOR/target-aligned" TARGET_B="$here/target-aligned" \
                BACKENDS=host tools/helmholtz/tasks/group-a-anchor.sh "$ANCHOR" "$here" "$OUT/anchor-aligned" || status=1
            ;;
    esac
done
exit $status
