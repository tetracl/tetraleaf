#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch2-3i-tables.py: the report tables of Helmholtz CH2.3i (docs/helmholtz/tasks/CH2.3i.md,
"Machine runs"; tools/helmholtz/tasks/ch2-3i-runs.sh's outputs, `helmholtz_boxes` launches).

    python3 tools/helmholtz/tasks/ch2-3i-tables.py errors <dir> <prefix>
    python3 tools/helmholtz/tasks/ch2-3i-tables.py cost <dir> <prefix> <reference prefix>
    python3 tools/helmholtz/tasks/ch2-3i-tables.py selftest

- `errors`: per launch `<prefix>-<tree>-<κD>-<density>` (or the grid's `<prefix>-<tree>-<κD>-f<f>`) and ε, ∇φ at §9.1's
  samples over ε and the worst box of ∇φ over ε (`a / b`), φ's beside where it is the larger; then the worst of each
  measure over every launch, the runs above ε (the samples, φ or ∇φ) and above 100 ε (the worst box, §9.1's bound, read on
  κD ≤ 500 and reported at 1000), each with its launch and ε. The pass as the plan reads it.
- `cost`: per launch and ε the degrees of `<prefix>`'s launch beside the reference prefix's same launch (e.g. `verify`
  against `before`), the evaluation's seconds over the reference's (one launch each: reported, not a decision), and the
  geometric mean per tree.

Python 3.9 standard library only; imports tools/helmholtz/common.py.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

BOUND = 100.0
GATED_KAPPA = 500.0


def launches(directory, prefix):
    """{name without the prefix: runs} of the launches `<prefix>-*.md` in `directory`, by name."""
    out = {}
    for path in sorted(Path(directory).glob(f"{prefix}-*.md")):
        runs = common.boxes_runs(path)
        if runs:
            out[path.stem[len(prefix) + 1:]] = runs
    return out


def kappa_of(name):
    """κD of a launch name `<tree>-<κD>-<density or f>` (the second field from the end)."""
    return float(name.split("-")[-2])


def errors(directory, prefix):
    found = launches(directory, prefix)
    if not found:
        print(f"no launches {prefix}-*.md in {directory}")
        return 1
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
                gated = "gated" if kappa_of(name) <= GATED_KAPPA else "reported"
                above_bound.append(f"{name} at {e}: {b:.1f} ε ({gated})")
        print(f"| {name} | " + " | ".join(row) + " |")
    print(f"\nWorst at the samples: {worst_s[0]:.3f} ε ({worst_s[1]}); worst box: {worst_b[0]:.1f} ε ({worst_b[1]}).")
    print(f"Above ε at the samples: {len(above_eps)}" + ("; " + "; ".join(above_eps) if above_eps else "."))
    print(f"Above {BOUND:.0f} ε in the box: {len(above_bound)}" + ("; " + "; ".join(above_bound) if above_bound else "."))
    return 0


def cost(directory, prefix, reference):
    found, ref = launches(directory, prefix), launches(directory, reference)
    print(f"`{prefix}` against `{reference}`: the degrees by level and the evaluation's seconds over the reference's "
          f"(one launch each, reported, not a decision).\n")
    print(f"| launch | ε | p ({prefix}) | p ({reference}) | evaluate s | ratio |")
    print("| --- | --- | --- | --- | ---: | ---: |")
    per_tree = {}
    for name, runs in found.items():
        if name not in ref:
            continue
        theirs = {r.eps: r for r in ref[name]}
        for r in runs:
            t = theirs.get(r.eps)
            if t is None or t.evaluate <= 0:
                continue
            ratio = r.evaluate / t.evaluate
            tree = "-".join(name.split("-")[:-2])
            per_tree.setdefault(tree, []).append(ratio)
            print(f"| {name} | {r.eps} | {r.p} | {t.p} | {r.evaluate:.2f} | {ratio:.2f} |")
    print()
    for tree, ratios in per_tree.items():
        print(f"- {tree}: geometric mean {common.gmean(ratios):.2f}, largest {max(ratios):.2f} ({len(ratios)} runs)")
    return 0


def selftest():
    assert kappa_of("w1-100000-n2-1000-constant") == 1000.0
    assert kappa_of("w1-100000-n2-300-f8") == 300.0
    print("selftest passed")
    return 0


def main(argv):
    if len(argv) >= 2 and argv[1] == "selftest":
        return selftest()
    if len(argv) == 4 and argv[1] == "errors":
        return errors(argv[2], argv[3])
    if len(argv) == 5 and argv[1] == "cost":
        return cost(argv[2], argv[3], argv[4])
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv))
