#!/usr/bin/env python3
"""tools/helmholtz/cha-7d2-fit.py: the fit of Helmholtz CHA.7d2's cost model per level and kind
(docs/helmholtz/tasks/CHA.7d2.md, "Machine runs"; `tetraleaf_exec::cost::helmholtz::HelmholtzCosts`).

    python3 tools/helmholtz/cha-7d2-fit.py <helmholtz_accuracy --work --levels output>…

Reads each output's tables "Work per level and kind" (per level and kind the count and the level-call
seconds, both summed over the ranks, the M2L's diagonal barriers) and "Diagonal M2L" (the level's
diagonal and RCR pairs, summed over the ranks), groups the files by machine class (`common.machine_class`)
and fits per class, by weighted least squares on every (file, level, kind) row with a count (weight 1 /
seconds, so that the rows carrying the time decide; coefficients kept non-negative by dropping the most
negative and solving again), the constants in ns of:

- P2M, L2P, P2L, M2P per counted unit: a + b q², q = p_l + 1;
- M2M (the row of the parent level l, children on l + 1) and L2L (the row of the child level l, parent
  on l − 1) per child: a + b Q³ + c q³, Q and q the larger and the smaller of the two levels' p + 1;
  `top` Q³ where one of them has p = 0 (levels 0 and 1: the translation runs at the other's degree),
  `zero` where both have;
- P2P per interaction: c;
- M2L, jointly over every level row: RCR per pair (the "rotation" levels' pairs and the diagonal levels'
  RCR pairs) b q³; the diagonal form per box with a V row a q² + b q³ and per diagonal pair
  a q² + b q³; the waves per box with a V row a W q² + b W and per pair c W (W the waves per
  direction, the table "M2L per level"); Batched and Dense per pair b q⁴; the M2L seconds net of the
  barriers.

Every degree is the table's p, the level's M2L degree (`HelmholtzOperator::degree`), where the library reads
`translation_degree` for the translations: the two are equal at ε = 10⁻⁶ under the defaults (no raise), the fit set's
only tolerance. The diagonal share is read from the run's "Diagonal M2L" table, the library's from the agreed
`diagonal_shapes`: the same pairs.

The fit set is the stages under the defaults (`fit-w1-*`, `fit-w3-500`, `fit-bat-100`, `fit-den-100`);
the stages with the diagonal form off (`fit-pw*`) run the waves and RCR on the high-frequency levels,
a regime the defaults do not run, and are read apart (the report's §3).

Prints per class the constants as Rust (`HelmholtzCosts`' fields) and the rows' modelled over measured
seconds, then per kind the time-weighted spread. Python 3.9 standard library only.
"""

import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common  # noqa: E402

LEAF = ("P2M", "L2P", "P2L", "M2P")
# The rows' weights: 1 / seconds ("time", the default: the rows that carry the time decide) or
# 1 / seconds² ("relative": every row's relative error alike). Environment variable WEIGHT.
WEIGHT = __import__("os").environ.get("WEIGHT", "time")
TRANSLATIONS = ("M2M", "L2L")


def family(ran):
    """The M2L family of a level's "ran" cell."""
    if ran.startswith("diagonal"):
        return "diagonal"
    if ran.startswith("planewave"):
        return "waves"
    for name in ("batched", "dense", "classes"):
        if ran.startswith(name):
            return name
    return "rotation"


def read(path):
    """The rows of one output: [{level, p, ran, kind, count, boxes, seconds, barriers}], and per level the
    diagonal and RCR pairs of the diagonal levels."""
    found = common.tables(path)
    work = common.find_table(found, "Work per level and kind")
    if work is None:
        raise SystemExit(f"{path}: no table 'Work per level and kind' (run with --work)")
    rows = []
    for r in work.rows:
        rows.append(
            dict(
                level=int(r["level"]),
                p=int(r["p"]),
                ran=r["ran"],
                kind=r["kind"],
                count=common.number(r["count"], 0.0),
                boxes=common.number(r["V boxes"], 0.0),
                seconds=common.number(r["seconds"], 0.0),
                barriers=common.number(r["barriers s"], 0.0),
            )
        )
    diagonal = {}
    table = common.find_table(found, "Diagonal M2L")
    if table is not None:
        for r in table.rows:
            diagonal[int(r["level"])] = (
                common.number(r["diagonal pairs"], 0.0),
                common.number(r["RCR pairs"], 0.0),
            )
    waves = {}
    table = common.find_table(found, "M2L per level")
    if table is not None:
        for r in table.rows:
            if r["level"].isdigit():
                waves[int(r["level"])] = common.number(r["waves"], 0.0)
    return rows, diagonal, waves


def degrees(rows):
    """p per level of one output (0 where no row names the level)."""
    p = defaultdict(int)
    for r in rows:
        p[r["level"]] = r["p"]
    return p


def features(r, p, diagonal, waves):
    """The model's features of one row (a dict: parameter → coefficient), its kind's group, or None."""
    kind, level, count = r["kind"], r["level"], r["count"]
    q = p[level] + 1
    if kind in LEAF:
        return kind, {"a": count, "b": count * q * q}
    if kind in TRANSLATIONS:
        other = p.get(level + 1 if kind == "M2M" else level - 1, 0)
        big, small = max(p[level], other) + 1, min(p[level], other) + 1
        if big == 1:
            return kind, {"zero": count}
        if small == 1:
            # A translation to or from level 0 or 1 (p = 0): it runs at the other level's degree.
            return kind, {"top": count * big**3}
        return kind, {"a": count, "b": count * big**3, "c": count * small**3}
    if kind == "P2P":
        return kind, {"c": count}
    if kind == "M2L":
        f = family(r["ran"])
        pairs, boxes = count, r["boxes"]
        if f == "rotation":
            return "M2L", {"rotation": pairs * q**3}
        if f == "diagonal":
            d, rcr = diagonal.get(level, (pairs, 0.0))
            # The table's pairs are summed over the ranks like the work's; scale to this row's pairs.
            total = d + rcr
            share = d / total if total else 1.0
            d, rcr = pairs * share, pairs * (1.0 - share)
            return "M2L", {
                "diagonal_box.a": boxes * q**2,
                "diagonal_box.b": boxes * q**3,
                "diagonal_pair.a": d * q**2,
                "diagonal_pair.b": d * q**3,
                "rotation": rcr * q**3,
            }
        if f == "waves":
            w = waves.get(level, 0.0)
            return "M2L", {
                "plane_wave.a": boxes * w * q**2,
                "plane_wave.b": boxes * w,
                "plane_wave.c": pairs * w,
            }
        if f == "batched":
            return "M2L", {"batched": pairs * q**4}
        return "M2L", {"dense": pairs * q**4}  # Dense, and Classes with it
    return None


def solve(matrix, rhs):
    """x of matrix x = rhs by Gaussian elimination with partial pivoting; None if singular."""
    n = len(rhs)
    a = [row[:] + [rhs[i]] for i, row in enumerate(matrix)]
    for c in range(n):
        pivot = max(range(c, n), key=lambda i: abs(a[i][c]))
        if abs(a[pivot][c]) < 1e-300:
            return None
        a[c], a[pivot] = a[pivot], a[c]
        for i in range(n):
            if i != c:
                f = a[i][c] / a[c][c]
                a[i] = [x - f * y for x, y in zip(a[i], a[c])]
    return [a[i][n] / a[i][i] for i in range(n)]


def fit(equations):
    """Non-negative weighted least squares: equations [(features dict, y)], weight 1 / y; returns
    {parameter: value} (a parameter dropped at 0)."""
    names = sorted({k for f, _ in equations for k in f})
    active = list(names)
    while active:
        # Normal equations, each row scaled so that the weight is 1 / y; columns scaled to unit size.
        scale = {k: max((abs(f.get(k, 0.0)) for f, _ in equations), default=1.0) or 1.0 for k in active}
        m = [[0.0] * len(active) for _ in active]
        v = [0.0] * len(active)
        for f, y in equations:
            w = 1.0 / y if WEIGHT == "time" else 1.0 / (y * y)
            row = [f.get(k, 0.0) / scale[k] for k in active]
            for i, xi in enumerate(row):
                v[i] += w * xi * y
                for j, xj in enumerate(row):
                    m[i][j] += w * xi * xj
        x = solve(m, v)
        if x is None:
            # Singular: drop a parameter no row reaches, else the last.
            unused = [k for k in active if all(f.get(k, 0.0) == 0.0 for f, _ in equations)]
            active.remove(unused[0] if unused else active[-1])
            continue
        values = {k: xi / scale[k] for k, xi in zip(active, x)}
        negative = [k for k in active if values[k] < 0.0]
        if not negative:
            return {k: values.get(k, 0.0) for k in names}
        active.remove(min(negative, key=lambda k: values[k] * scale[k]))
    return {k: 0.0 for k in names}


def model(params, f):
    return sum(params.get(k, 0.0) * x for k, x in f.items())


def main(paths):
    by_class = defaultdict(list)
    for path in paths:
        by_class[common.machine_class(path)].append(path)
    for cls, files in sorted(by_class.items()):
        groups = defaultdict(list)  # kind group → [(features, seconds, file, row)]
        for path in files:
            rows, diagonal, waves = read(path)
            p = degrees(rows)
            for r in rows:
                seconds = r["seconds"] - (r["barriers"] if r["kind"] == "M2L" else 0.0)
                if r["count"] <= 0 or seconds <= 0:
                    continue
                got = features(r, p, diagonal, waves)
                if got is None:
                    continue
                group, f = got
                groups[group].append((f, 1e9 * seconds, Path(path).name, r))
        params = {g: fit([(f, y) for f, y, _, _ in eqs]) for g, eqs in groups.items()}
        print(f"## Class {cls}: {', '.join(Path(f).name for f in files)}")
        print()
        print("Constants (ns):")
        for g in sorted(params):
            print(f"- {g}: " + ", ".join(f"{k} {v:.6g}" for k, v in sorted(params[g].items())))
        print()
        print("| file | level | p | ran | kind | count | measured s | modelled s | modelled / measured |")
        print("| --- | ---: | ---: | --- | --- | ---: | ---: | ---: | ---: |")
        spread = defaultdict(lambda: [0.0, 0.0])
        for g, eqs in sorted(groups.items()):
            for f, y, name, r in eqs:
                fitted = model(params[g], f)
                spread[r["kind"]][0] += y
                spread[r["kind"]][1] += abs(fitted - y)
                print(
                    f"| {name} | {r['level']} | {r['p']} | {r['ran']} | {r['kind']} | {r['count']:.0f} "
                    f"| {y / 1e9:.6f} | {fitted / 1e9:.6f} | {fitted / y:.3f} |"
                )
        print()
        print("| kind | measured s | Σ |modelled − measured| / Σ measured |")
        print("| --- | ---: | ---: |")
        for kind, (y, d) in sorted(spread.items()):
            print(f"| {kind} | {y / 1e9:.4f} | {d / y:.3f} |")
        print()


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    main(sys.argv[1:])
