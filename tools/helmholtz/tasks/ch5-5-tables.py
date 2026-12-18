#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch5-5-tables.py: the tables of Helmholtz CH5.5's report
(tetraleaf-validate/results/helmholtz-ch5-5.md) from the outputs of tools/helmholtz/tasks/ch5-5-runs.sh
(docs/helmholtz/tasks/CH5.5.md).

    python3 tools/helmholtz/tasks/ch5-5-tables.py runs <dir>          # every run: errors over ε, worst box, classes
    python3 tools/helmholtz/tasks/ch5-5-tables.py same <dir-a> <dir-b>  # launch by launch: identical but for times?
    python3 tools/helmholtz/tasks/ch5-5-tables.py selftest

A launch is `g1-<tree>-<re>-<im>-<form>` (the form `default`, `radii` or `off`, pruning off) or
`ends-<tree>-<re>-<im>` (today's defaults), the tree `w1` (§9.1's N) or `w1-100000-n16` (W1@16). ℓ2 is
§9.1's relative ℓ2 at the samples over ε (φ, ∇φ), "all" the same over all the reference's targets, the
box the worst box of ∇φ on the deepest level over ε; within target: ℓ2 ≤ 1 and box ≤ 100 (proposal §9.1).
`same` compares every run row's cells but the times, and the classes and regimes by level. Python 3.9
standard library only.
"""

import math
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

_LAUNCH = re.compile(r"^(g1|ends)-(w1-100000-n16|w1)-([0-9.]+)-([0-9.]+)(?:-(default|radii|off))?$")
TREES = {"w1": "W1", "w1-100000-n16": "W1@16"}


def launches(directory):
    """The launches of `directory` in name order: (name, stage, tree, re, im, form, path)."""
    out = []
    for path in sorted(Path(directory).glob("*.md")):
        m = _LAUNCH.match(path.stem)
        if m:
            stage, tree, re_kd, im_kd, form = m.groups()
            out.append((path.stem, stage, TREES[tree], re_kd, im_kd, form or "defaults", path))
    return out


def over(value, eps):
    """`value` / ε, formatted: `NaN` where it is not finite."""
    if value is None:
        return "–"
    if not math.isfinite(value):
        return "NaN"
    return f"{value / eps:.3g}"


def classes_text(counts):
    """The classes by level, from level 2 (`34 34`), or `–`."""
    if not counts:
        return "–"
    return " ".join(str(c) for c in counts[2:]) or "–"


def run_rows(path):
    """Each run of a launch: (ε, ℓ2 φ, ℓ2 ∇φ, all φ, all ∇φ, box ∇φ, classes, within)."""
    classes = common.boxes_classes(path)
    rows = []
    for run in common.boxes_runs(path):
        eps = float(run.eps)
        values = run.s91 + [v for v in run.all if v is not None] + [run.worst[1]]
        finite = all(math.isfinite(v) for v in values)
        within = finite and max(run.s91) <= eps and run.worst[1] <= 100.0
        rows.append((run.eps, over(run.s91[0], eps), over(run.s91[1], eps), over(run.all[0], eps),
                     over(run.all[1], eps), f"{run.worst[1]:.3g}" if finite else "NaN",
                     classes_text(classes.get(run.label)), "yes" if within else "**no**"))
    return rows


def runs(directory):
    """Every run of every launch."""
    print("| launch | tree | kD | form | ε | ℓ2 φ, ∇φ / ε | all φ, ∇φ / ε | box ∇φ / ε | classes from "
          "level 2 | within |")
    print("| --- | --- | --- | --- | --- | --- | --- | ---: | --- | --- |")
    for name, stage, tree, re_kd, im_kd, form, path in launches(directory):
        for eps, phi, grad, aphi, agrad, box, classes, within in run_rows(path):
            print(f"| {stage} | {tree} | {re_kd} + {im_kd}i | {form} | {eps} | {phi}, {grad} | {aphi}, "
                  f"{agrad} | {box} | {classes} | {within} |")


def comparable(path):
    """A launch's run rows without their times, and its classes and regimes lines."""
    text = Path(path).read_text(encoding="utf-8").splitlines()
    rows = [common.cells(line)[:8] for line in text if line.startswith("| ε = ")]
    levels = [line for line in text if line.startswith(("- classes, ", "- regimes, "))]
    return rows, levels


def same(a, b):
    """Launch by launch, whether `a`'s and `b`'s outputs are the same but for the times."""
    names_b = {name: path for name, *_, path in launches(b)}
    print("| launch | runs | the same but for times | first difference |")
    print("| --- | ---: | --- | --- |")
    for name, *_, path in launches(a):
        if name not in names_b:
            print(f"| {name} | – | missing in {b} | |")
            continue
        (rows_a, levels_a), (rows_b, levels_b) = comparable(path), comparable(names_b[name])
        diff = ""
        if levels_a != levels_b:
            first = next((x, y) for x, y in zip(levels_a + [""], levels_b + [""]) if x != y)
            diff = f"`{first[0]}` → `{first[1]}`"
        elif rows_a != rows_b:
            first = next((x, y) for x, y in zip(rows_a, rows_b) if x != y)
            diff = f"{first[0][0]}: `{', '.join(first[0][3:5])}` → `{', '.join(first[1][3:5])}`"
        print(f"| {name} | {len(rows_a)} | {'yes' if not diff else '**no**'} | {diff} |")


def selftest():
    """The parsers on a written launch, and `same` on two copies differing in time only."""
    import tempfile

    row = ("| ε = 1e-6, defaults | 0×2, 17, 15 | 37640 | 2.0e-7, 4.0e-7 | 3.0e-7, 5.0e-7 | 0.10, 12.5 "
           "| 1, 2 | 0, 3 of 16778 | {} |")
    nan = "| ε = 1e-4, defaults | 0×2, 14 | 37640 | NaN, NaN | NaN, NaN | 0.00, 0.00 | 0, 0 | 0, 0 of 16778 | 0.5, 1.0 |"
    head = "| run | p | leaves | §9.1 | all | box | w | n | t |\n| --- | --- | --- | --- | --- | --- | --- | --- | --- |\n"
    with tempfile.TemporaryDirectory() as t:
        a, b = Path(t, "a"), Path(t, "b")
        a.mkdir()
        b.mkdir()
        body = head + "{}\n" + nan + "\n- classes, ε = 1e-6, defaults: 0 0 0 0\n"
        (a / "g1-w1-100000-n16-30-800-default.md").write_text(body.format(row.format("0.3, 0.5")),
                                                               encoding="utf-8")
        (b / "g1-w1-100000-n16-30-800-default.md").write_text(body.format(row.format("0.4, 0.9")),
                                                               encoding="utf-8")
        found = launches(a)
        assert [(f[1], f[2], f[3], f[4], f[5]) for f in found] == [("g1", "W1@16", "30", "800", "default")]
        rows = run_rows(found[0][6])
        assert rows[0] == ("1e-6", "0.2", "0.4", "0.3", "0.5", "12.5", "0 0", "yes"), rows[0]
        assert rows[1][1] == "NaN" and rows[1][7] == "**no**", rows[1]
        assert comparable(found[0][6]) == comparable(launches(b)[0][6])
        (b / "g1-w1-100000-n16-30-800-default.md").write_text(
            body.format(row.format("0.4, 0.9")).replace("2.0e-7", "2.1e-7"), encoding="utf-8")
        assert comparable(found[0][6]) != comparable(launches(b)[0][6])
        assert _LAUNCH.match("ends-w1-30-1000") and not _LAUNCH.match("ends-w2-30-1000")
    print("selftest: ok")


def main(argv):
    if len(argv) >= 2 and argv[1] == "selftest":
        selftest()
    elif len(argv) == 3 and argv[1] == "runs":
        runs(argv[2])
    elif len(argv) == 4 and argv[1] == "same":
        same(argv[2], argv[3])
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main(sys.argv)
