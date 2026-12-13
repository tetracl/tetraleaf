#!/bin/sh
# tools/dps31/check-root.sh: shows what was written outside /local/betcke (Helmholtz CHA.17).
# POSIX sh.
#
#     tools/dps31/check-root.sh
#
# Run it on dps31, inside the environment or not. It lists every file and directory
# under the real NFS home directory (from the password database, not $HOME, which
# env.sh moves), up to depth 3 (an unbounded find over the NFS home crawls large
# existing trees; depth 3 catches every top-level dotfile and cache such as
# ~/.cache/tracel, ~/.local/share/tracel, ~/.nv/ComputeCache, ~/.cargo, ~/.rustup and
# ~/.spack), that is newer than the marker setup.sh wrote, $TETRALEAF_DPS31_ROOT/.root-marker.
# It also lists what this user owns, newer than the marker, in /tmp, /var/tmp and
# /dev/shm, where tools write when TMPDIR is not honoured. Expected: nothing, apart
# from what an interactive login itself writes (the shell history, .ssh).
#
# Exits 0 when nothing is listed, 1 otherwise, 2 without a marker.

set -u

root=${TETRALEAF_DPS31_ROOT:-/local/betcke}
marker=$root/.root-marker
user=$(id -un)
home=$(getent passwd "$user" | cut -d: -f6)

[ -e "$marker" ] || { echo "check-root.sh: no marker $marker; run setup.sh" >&2; exit 2; }
echo "check-root.sh: newer than $marker ($(cat "$marker")), outside $root:"

found=0
list() {
    # $1: label; the rest: find arguments
    label=$1
    shift
    out=$(find "$@" -newer "$marker" 2>/dev/null)
    if [ -n "$out" ]; then
        found=1
        printf '%s\n' "$out" | sed "s|^|  $label: |"
    fi
}

list home "$home" -mindepth 1 -maxdepth 3
for d in /tmp /var/tmp /dev/shm; do
    list "$d" "$d" -mindepth 1 -maxdepth 2 -user "$user"
done

[ "$found" = 0 ] && echo "  nothing"
exit "$found"
