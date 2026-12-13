#!/bin/sh
# tools/dps31/remote.sh: runs a command on dps31 inside the environment (Helmholtz CHA.17).
# POSIX sh.
#
#     tools/dps31/remote.sh cargo test -p tetraleaf-math
#     tools/dps31/remote.sh 'nvidia-smi; uptime'
#
# Run it on the development Mac, inside the checkout that tools/dps31/sync.sh copied. It
# runs the command in the branch's directory on dps31 (/local/betcke/fmm/<branch>) after
# `. tools/dps31/env.sh`, and returns its exit status. As with ssh, the arguments are
# joined by spaces and read by the remote shell (bash), so quote what that shell should
# see as one word, a pipe or a `;`.
#
# TETRALEAF_DPS31_HOST (default dps31) and TETRALEAF_DPS31_DIR (default the branch's
# directory) override the target. ssh reads ~/.ssh, which the sandbox denies: run it
# outside the sandbox.

set -eu

[ "$#" -gt 0 ] || { echo "usage: remote.sh <command> [args...]" >&2; exit 2; }
host=${TETRALEAF_DPS31_HOST:-dps31}
branch=$(git rev-parse --abbrev-ref HEAD)
[ "$branch" != HEAD ] || branch=detached-$(git -C "$(git rev-parse --show-toplevel)" rev-parse --short HEAD)
dir=${TETRALEAF_DPS31_DIR:-/local/betcke/fmm/$branch}

exec ssh "$host" "cd '$dir' && . tools/dps31/env.sh && $*"
