#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch2-3k-tables.py: the report tables of Helmholtz CH2.3k (docs/helmholtz/tasks/CH2.3k.md,
"Machine runs"; tools/helmholtz/tasks/ch2-3k-runs.sh's outputs).

    python3 tools/helmholtz/tasks/ch2-3k-tables.py errors <dir> <prefix>
    python3 tools/helmholtz/tasks/ch2-3k-tables.py same <dir> <prefix> <reference dir> <reference prefix>
    python3 tools/helmholtz/tasks/ch2-3k-tables.py census <dir>
    python3 tools/helmholtz/tasks/ch2-3k-tables.py selftest

- `errors`: per `helmholtz_boxes` launch `<prefix>-<tree>-<κD>-<density>` (Yukawa) or `<prefix>-<tree>-<Re kD>-<Im kD>-
  <density>` (complex k, prefix `complex…`) and ε, ∇φ at §9.1's samples over ε and the worst box of ∇φ over ε (`a / b`),
  φ's beside where it is the larger; then the worst of each measure, the runs above ε (the samples, φ or ∇φ) and above
  100 ε (the worst box, §9.1's bound, gated at κD or |k|D ≤ 500 and reported above), each with its launch and ε.
- `same`: each launch of `<prefix>` against the launch of the same tree, k and density under `<reference prefix>` in
  `<reference dir>` (e.g. CH2.3k's `verify` against CH2.3i's `before` or `verify`): per ε whether the degrees by level are
  the same and the errors (samples, every point, worst box) the same as printed; the launches that differ, listed.
- `census`: per `helmholtz_accuracy` launch `census-*` the tree (workload, N, leaf size), its points per occupied leaf and
  the occupied boxes' growth per level that Yukawa's term reads (the "Leaves" table's last column).

Python 3.9 standard library only; imports tools/helmholtz/common.py.
"""

import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

BOUND = 100.0
GATED = 500.0


def launches(directory, prefix):
    """{name without the prefix: runs} of the launches `<prefix>-*.md` in `directory`, by name."""
    out = {}
    for path in sorted(Path(directory).glob(f"{prefix}-*.md")):
        runs = common.boxes_runs(path)
        if runs:
            out[path.stem[len(prefix) + 1:]] = runs
    return out


def size_of(name, complex_k):
    """|k|D of a launch name: κD (the second field from the end), or |Re kD + i Im kD| (the third and second)."""
    f = name.split("-")
    if complex_k:
        return math.hypot(float(f[-3]), float(f[-2]))
    return float(f[-2])


def errors(directory, prefix):
    found = launches(directory, prefix)
    if not found:
        print(f"no launches {prefix}-*.md in {directory}")
        return 1
    complex_k = prefix.startswith("complex")
    eps = sorted({r.eps for runs in found.values() for r in runs}, key=float, reverse=True)
    print(f"∇φ at §9.1's samples over ε / the worst box of ∇φ over ε (`helmholtz_boxes`, every point the "
          f"reference); φ's where larger in brackets. Launches `{prefix}-*` in `{directory}`.\n")
    print("| launch | " + " | ".join(eps) + " |")
    print("| --- |" + " ---: |" * len(eps))
    worst_s, worst_b = (0.0, None), (0.0, None)
    above_eps, above_bound = [], []
    for name, runs in found.items():
        by = {r.eps: r for r in runs}
        row = []
        for e in eps:
            r = by.get(e)
            if r is None:
                row.append("–")
                continue
            s = max(r.s91) / float(e)
            b = max(r.worst)
            cell = f"{r.s91[1] / float(e):.3f} / {r.worst[1]:.1f}"
            if r.s91[0] > r.s91[1] or r.worst[0] > r.worst[1]:
                cell += f" ({r.s91[0] / float(e):.3f} / {r.worst[0]:.1f})"
            row.append(cell)
            if s > worst_s[0]:
                worst_s = (s, f"{name} at {e}")
            if b > worst_b[0]:
                worst_b = (b, f"{name} at {e}")
            if s > 1.0:
                above_eps.append(f"{name} at {e}: {s:.3f} ε")
            if b > BOUND:
                gated = "gated" if size_of(name, complex_k) <= GATED else "reported"
                above_bound.append(f"{name} at {e}: {b:.1f} ε ({gated})")
        print(f"| {name} | " + " | ".join(row) + " |")
    print(f"\nWorst at the samples: {worst_s[0]:.3f} ε ({worst_s[1]}); worst box: {worst_b[0]:.1f} ε ({worst_b[1]}).")
    print(f"Above ε at the samples: {len(above_eps)}" + ("; " + "; ".join(above_eps) if above_eps else "."))
    print(f"Above {BOUND:.0f} ε in the box: {len(above_bound)}" + ("; " + "; ".join(above_bound) if above_bound else "."))
    return 0


def same(directory, prefix, ref_directory, ref_prefix):
    found, ref = launches(directory, prefix), launches(ref_directory, ref_prefix)
    runs, same_p, same_all, missing, differ = 0, 0, 0, [], []
    for name, mine in found.items():
        theirs = {r.eps: r for r in ref.get(name, [])}
        if not theirs:
            missing.append(name)
            continue
        for r in mine:
            t = theirs.get(r.eps)
            if t is None:
                missing.append(f"{name} at {r.eps}")
                continue
            runs += 1
            p = r.p == t.p
            values = p and r.s91 == t.s91 and r.all == t.all and r.worst == t.worst
            same_p += p
            same_all += values
            if not values:
                differ.append(f"{name} at {r.eps}: p {r.p} / {t.p}, ∇φ {r.s91[1]:.3e} / {t.s91[1]:.3e}, "
                              f"box {r.worst[1]:.2f} / {t.worst[1]:.2f}")
    print(f"`{prefix}` in `{directory}` against `{ref_prefix}` in `{ref_directory}`: {runs} runs, the degrees the same "
          f"in {same_p}, the degrees and every error as printed in {same_all}.")
    if missing:
        print(f"Without a reference: {len(missing)}; " + "; ".join(missing))
    for line in differ:
        print(f"- {line}")
    return 0


def census(directory):
    print("| tree | N | leaf size | N per occupied | growth |")
    print("| --- | ---: | ---: | ---: | ---: |")
    for path in sorted(Path(directory).glob("census-*.md")):
        t = common.find_table(common.tables(path), heading="Leaves")
        if t is None or not t.rows:
            print(f"| {path.stem[len('census-'):]} | – | – | – | – |")
            continue
        r = t.rows[0]
        print(f"| {path.stem[len('census-'):]} | {r.get('N', '–')} | {r.get('leaf size', '–')} "
              f"| {r.get('N per occupied', '–')} | {r.get('growth', '–')} |")
    return 0


def selftest():
    assert size_of("w1-100000-n2-1000-constant", False) == 1000.0
    assert abs(size_of("w1-100000-n2-300-400-constant", True) - 500.0) < 1e-12
    assert size_of("w1-100000-n2-30-2.5-constant", True) > 30.0
    print("selftest passed")
    return 0


def main(argv):
    if len(argv) >= 2 and argv[1] == "selftest":
        return selftest()
    if len(argv) == 4 and argv[1] == "errors":
        return errors(argv[2], argv[3])
    if len(argv) == 6 and argv[1] == "same":
        return same(argv[2], argv[3], argv[4], argv[5])
    if len(argv) == 3 and argv[1] == "census":
        return census(argv[2])
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv))
