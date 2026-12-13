#!/bin/sh
# tools/dps31/sync.sh: copies this working tree to dps31 (Helmholtz CHA.17). POSIX sh.
#
#     tools/dps31/sync.sh [host [directory]]
#
# Run it on the development Mac, anywhere inside a checkout or worktree. It copies the
# working tree, uncommitted changes included, to <host>:<directory>, by default
# dps31:/local/betcke/fmm/<branch>, so that work is built on dps31 without a commit
# (root CLAUDE.md, "Working agreement"). It leaves out target/ and .git (and the
# session-local .claude/), deletes remote files that are gone locally, and keeps the
# remote target/ so builds stay incremental. It first writes .source-revision
# (`git describe --always --dirty` and the branch; ignored by git), which travels with
# the tree.
#
# ssh reads ~/.ssh, which the sandbox denies: run it outside the sandbox.

set -eu

host=${1:-dps31}
top=$(git rev-parse --show-toplevel)
branch=$(git -C "$top" rev-parse --abbrev-ref HEAD)
[ "$branch" != HEAD ] || branch=detached-$(git -C "$top" rev-parse --short HEAD)
case "$branch" in
repo) echo "sync.sh: branch 'repo' would overwrite the clone /local/betcke/fmm/repo" >&2; exit 1 ;;
esac
dest=${2:-/local/betcke/fmm/$branch}
case "$dest" in
/local/betcke/*) ;;
*) echo "sync.sh: $dest is not under /local/betcke" >&2; exit 1 ;;
esac

printf '%s\n%s\n' "$(git -C "$top" describe --always --dirty)" "$branch" \
    >"$top/.source-revision"

rsync -a --delete --compress \
    --exclude=/target/ --exclude=/.git --exclude=/.claude/ \
    --rsync-path="mkdir -p '$dest' && rsync" \
    "$top/" "$host:$dest/"
echo "synced $(head -n 1 "$top/.source-revision") ($branch) to $host:$dest"
