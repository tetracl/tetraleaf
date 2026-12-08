#!/usr/bin/env python3
"""tools/helmholtz/cha-7a2-compare.py: Helmholtz CHA.7a2's checksum comparison
(docs/helmholtz/tasks/CHA.7a2.md): the outputs of `tools/helmholtz/cha-7a2-runs.sh` on `main`'s binary
and on the branch's, table by table and row by row, every cell but the times and memory equal.

    python3 tools/helmholtz/cha-7a2-compare.py <main-dir> <branch-dir>

Compares every `*.md` of <main-dir> with the file of the same name in <branch-dir>: the same tables
under the same headings, the same rows in the same order, every cell equal but those of a column
whose header names a time or memory (`… s`, `s per …`, `ns per …`, `share`, `MB`, `GB`), and the
lines outside the tables but those that carry a time or memory (the oracle's, `Machine:`, `Rank …
resident`). Prints per file the rows and cells compared, the checksums seen, and whether the second
plans fired (the `after the plan` column's `replanned`, Yukawa's Chosen columns); exits 1 on any
difference. Python 3.9 standard library only; on `tools/helmholtz/common.py` (CHA.10a).
"""

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common  # noqa: E402

_TIMED = re.compile(r"(^| )s$|^s |s per|ns per|share|MB|GB|seconds|thread-s")
_UNTIMED_LINE = re.compile(r"oracle|^Machine:|resident|^# ")


def timed(name):
    """Whether a column's header names a time or memory."""
    return bool(_TIMED.search(name))


def prose(path):
    """The lines outside the tables that carry no time or memory."""
    return [
        line
        for line in Path(path).read_text(encoding="utf-8").splitlines()
        if line and not line.startswith("|") and not _UNTIMED_LINE.search(line)
    ]


def compare(a, b):
    """The differences between two outputs, and what was compared."""
    errors, rows, cells, checksums, replanned = [], 0, 0, set(), 0
    ta, tb = common.tables(a), common.tables(b)
    if len(ta) != len(tb):
        errors.append(f"{len(ta)} tables against {len(tb)}")
    for x, y in zip(ta, tb):
        if (x.heading, x.header) != (y.heading, y.header):
            errors.append(f"table '{x.heading}' against '{y.heading}' (or their headers)")
            continue
        if len(x.rows) != len(y.rows):
            errors.append(f"'{x.heading}': {len(x.rows)} rows against {len(y.rows)}")
        for i, (r, s) in enumerate(zip(x.rows, y.rows)):
            rows += 1
            for name in x.header:
                if timed(name):
                    continue
                cells += 1
                if r.get(name) != s.get(name):
                    errors.append(
                        f"'{x.heading}' row {i + 1}, {name}: {r.get(name)!r} against {s.get(name)!r}"
                    )
                if name == "checksum":
                    checksums.add(r.get(name))
                if r.get(name) == "replanned":
                    replanned += 1
    pa, pb = prose(a), prose(b)
    if pa != pb:
        errors.append("the lines outside the tables differ")
    return errors, rows, cells, checksums, replanned


def main(main_dir, branch_dir):
    failed = False
    files = sorted(Path(main_dir).glob("*.md"))
    if not files:
        print(f"no outputs in {main_dir}")
        return 1
    for a in files:
        b = Path(branch_dir) / a.name
        if not b.exists():
            print(f"{a.name}: missing on the branch")
            failed = True
            continue
        errors, rows, cells, checksums, replanned = compare(a, b)
        status = "equal" if not errors else f"{len(errors)} differences"
        print(
            f"{a.name}: {status}; {rows} rows, {cells} cells, {len(checksums)} checksums, "
            f"{replanned} cells 'replanned'"
        )
        for e in errors[:20]:
            print(f"  {e}")
        failed |= bool(errors)
    return 1 if failed else 0


if __name__ == "__main__":
    if len(sys.argv) != 3:
        print(__doc__)
        sys.exit(2)
    sys.exit(main(sys.argv[1], sys.argv[2]))
