#!/usr/bin/env python3
"""tools/helmholtz/ch5-1c1-tables.py: the tables of Helmholtz CH5.1c1's report (the damping factor's
fit per pair in the input-relative measure; docs/helmholtz/tasks/CH5.1c1.md) from the output of
`helmholtz_diagonal_pairs` (tools/helmholtz/ch5-1c1-runs.sh, stage `pairs`):

    python3 tools/helmholtz/ch5-1c1-tables.py check   <pairs.md>
    python3 tools/helmholtz/ch5-1c1-tables.py fit     <pairs.md>
    python3 tools/helmholtz/ch5-1c1-tables.py classes <pairs.md> [β_t,β_a …]
    python3 tools/helmholtz/ch5-1c1-tables.py worst   <pairs.md> [β_t,β_a …]

The bound of a row with the factor e^{Im(k)(β_t |t| + β_a 2a)} is E_d = τ e^{β_t x_t + β_a x_a} + C₀u (τ the
row's `term`, E′ − C₀u). S6's factor is (1, 1), E′ is (0, 0).

- `check`: the harness against CH4.3a: every row's per-pair error within 2E under S6's factor, in S6's
  range k a ≥ 2.8 (rows below it listed), per build; the rows read against the chain in double-double;
  non-finite rows.
- `fit`: per β_t on the grid 0, 0.1, …, 1 the least β_a with every row's input-relative error within 2 E_d,
  per build and over both, with the binding row; then the candidates (β_t, β_a rounded up to 0.05) and
  the classes each takes on the W1 set's origins (the interpolated build, the default), and the
  recommendation: the candidate that takes the most.
- `classes`: per W1 case (Re kD, Im kD) and ε, summed over its levels, the classes each form takes (S6's,
  E′ and the named candidates; default the recommendation) against the classes whose input-relative
  error is within ε at every placement, and the classes a form takes whose error is above ε.
- `worst`: per (η, k a) band the largest input-relative error over E under S6's factor, E′ and the named
  forms (CH4.3a's report §5 table, widened).
"""

import math
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common  # noqa: E402

THETA = 0.5
S6_MIN_KA = 2.8
GRID = [round(0.1 * i, 1) for i in range(11)]
STEP = 0.05


def load(path):
    """The units (index → dict) and the rows (list of dicts) of a `helmholtz_diagonal_pairs` output."""
    found = common.tables(path)
    units_table = common.find_table(found, heading="Units")
    rows_table = common.find_table(found, heading="Rows")
    units = {}
    for r in units_table.rows:
        origins = []
        for label in r["origins"].split():
            kind, rest = label.split(":", 1)
            if kind == "s6":
                eps, factor = rest.split("/")
                origins.append(("s6", float(eps), float(factor)))
            else:
                case, level, eps = rest.split("/")
                re_kd, im_kd = case.rstrip("i").split("+")
                origins.append(("w1", float(re_kd), float(im_kd), int(level[1:]), float(eps)))
        units[int(r["unit"])] = {
            "ka": float(r["k a"]),
            "eta": float(r["η"]),
            "p": int(r["p"]),
            "origins": origins,
        }
    rows = []
    for r in rows_table.rows:
        rows.append(
            {
                "unit": int(r["unit"]),
                "build": r["build"],
                "placement": r["placement"],
                "class": int(r["class"]),
                "t": float(r["t"]),
                "term": float(r["term"]),
                "floor": float(r["floor"]),
                "x_t": float(r["x_t"]),
                "x_a": float(r["x_a"]),
                "per_pair": float(r["per pair"]),
                "input": float(r["input"]),
                "extended": r["extended"] == "yes",
            }
        )
    return units, rows


def bound(row, beta_t, beta_a):
    x = beta_t * row["x_t"] + beta_a * row["x_a"]
    try:
        return row["term"] * math.exp(x) + row["floor"]
    except OverflowError:
        return math.inf


def least_beta_a(row, beta_t):
    """The least β_a with input ≤ 2 E_d (−inf: none needed)."""
    half = row["input"] / 2
    if half <= row["floor"]:
        return -math.inf
    need = math.log((half - row["floor"]) / row["term"]) - beta_t * row["x_t"]
    if row["x_a"] > 0:
        return need / row["x_a"]
    return -math.inf if need <= 0 else math.inf


def finite(row):
    return all(math.isfinite(row[k]) for k in ("term", "per_pair", "input"))


def describe(units, row):
    u = units[row["unit"]]
    return (
        f"unit {row['unit']} (k a {u['ka']:.2f}, η {u['eta']:g}, p {u['p']}), {row['build']}, "
        f"{row['placement']}, class {row['class']}"
    )


def check(path):
    units, rows = load(path)
    bad = [r for r in rows if not finite(r)]
    print(f"Rows: {len(rows)}; units: {len(units)}; non-finite rows: {len(bad)}.")
    for r in bad[:20]:
        print(f"- non-finite: {describe(units, r)}")
    print()
    print("| build | rows (k a ≥ 2.8) | largest per pair ÷ E | above 2E | rows below 2.8 above 2E | read in double-double |")
    print("| --- | ---: | ---: | ---: | ---: | ---: |")
    for build in sorted({r["build"] for r in rows}):
        sel = [r for r in rows if r["build"] == build and finite(r)]
        inside = [r for r in sel if units[r["unit"]]["ka"] >= S6_MIN_KA]
        below = [r for r in sel if units[r["unit"]]["ka"] < S6_MIN_KA]
        worst = max(r["per_pair"] / bound(r, 1, 1) for r in inside)
        above = [r for r in inside if r["per_pair"] > 2 * bound(r, 1, 1)]
        above_below = [r for r in below if r["per_pair"] > 2 * bound(r, 1, 1)]
        ext = sum(r["extended"] for r in sel)
        print(f"| {build} | {len(inside)} | {worst:.3f} | {len(above)} | {len(above_below)} | {ext} |")
        for r in above[:10] + above_below[:10]:
            print(f"  - {describe(units, r)}: {r['per_pair']:.3e} > 2E = {2 * bound(r, 1, 1):.3e}")


def fit_table(units, rows):
    """{build or 'both': [(β_t, β_a, binding row)]}."""
    out = {}
    builds = sorted({r["build"] for r in rows})
    for name in builds + ["both"]:
        sel = [r for r in rows if finite(r) and (name == "both" or r["build"] == name)]
        line = []
        for bt in GRID:
            best, arg = -math.inf, None
            for r in sel:
                y = least_beta_a(r, bt)
                if y > best:
                    best, arg = y, r
            line.append((bt, best, arg))
        out[name] = line
    return out


def round_up(y):
    if y == -math.inf:
        return 0.0
    return math.ceil(y / STEP - 1e-9) * STEP


def w1_origins(units):
    """[(unit, re, im, level, eps)] of every W1 origin."""
    out = []
    for i, u in units.items():
        for o in u["origins"]:
            if o[0] == "w1":
                out.append((i, o[1], o[2], o[3], o[4]))
    return out


def classes_taken(units, rows, forms, build="interpolated"):
    """Per form: (taken, taken above ε) summed over the W1 origins, and the classes within ε."""
    by_unit = defaultdict(lambda: defaultdict(list))
    for r in rows:
        if r["build"] == build and finite(r):
            by_unit[r["unit"]][r["class"]].append(r)
    taken = {f: 0 for f in forms}
    wrong = {f: 0 for f in forms}
    within = 0
    for i, _re, _im, _level, eps in w1_origins(units):
        for _c, rs in by_unit[i].items():
            ok = all(r["input"] <= eps for r in rs)
            within += ok
            for f in forms:
                if bound(rs[0], *f) <= THETA * eps:
                    taken[f] += 1
                    wrong[f] += not ok
    return taken, wrong, within


def candidates(table):
    return [(bt, round_up(y)) for bt, y, _ in table["both"] if math.isfinite(y) or y == -math.inf]


def recommend(units, rows):
    table = fit_table(units, rows)
    cands = candidates(table)
    taken, _, _ = classes_taken(units, rows, cands)
    return max(cands, key=lambda f: (taken[f], -f[0])), table, cands, taken


def fit(path):
    units, rows = load(path)
    best, table, cands, taken = recommend(units, rows)
    builds = [b for b in table if b != "both"]
    print("The least β_a per β_t with every row's input-relative error within 2 E_d (−∞: no factor needed):")
    print()
    print("| β_t | " + " | ".join(f"β_a, {b}" for b in builds) + " | β_a, both | binding row (both) |")
    print("| ---: | " + " | ".join("---:" for _ in builds) + " | ---: | --- |")
    for i, bt in enumerate(GRID):
        cells = [f"{table[b][i][1]:.3f}" for b in builds]
        bt_, y, arg = table["both"][i]
        bind = describe(units, arg) if arg else "–"
        print(f"| {bt:.1f} | " + " | ".join(cells) + f" | {y:.3f} | {bind} |")
    print()
    s6_taken, s6_wrong, within = classes_taken(units, rows, [(1.0, 1.0), (0.0, 0.0)])
    print(
        f"Classes on the W1 set's origins (interpolated): within ε {within}; S6's factor takes "
        f"{s6_taken[(1.0, 1.0)]} ({s6_wrong[(1.0, 1.0)]} above ε), E′ {s6_taken[(0.0, 0.0)]} "
        f"({s6_wrong[(0.0, 0.0)]} above ε)."
    )
    print()
    print("| candidate (β_t, β_a) | classes taken |")
    print("| --- | ---: |")
    for f in cands:
        mark = " **recommended**" if f == best else ""
        print(f"| ({f[0]:.1f}, {f[1]:.2f}){mark} | {taken[f]} |")


def parse_forms(args, units, rows):
    if args:
        return [tuple(float(v) for v in a.split(",")) for a in args]
    return [recommend(units, rows)[0]]


def classes(path, args):
    units, rows = load(path)
    forms = [(1.0, 1.0), (0.0, 0.0)] + parse_forms(args, units, rows)
    by_unit = defaultdict(lambda: defaultdict(list))
    for r in rows:
        if r["build"] == "interpolated" and finite(r):
            by_unit[r["unit"]][r["class"]].append(r)
    cases = defaultdict(lambda: {"within": 0, "levels": set(), **{f: [0, 0] for f in forms}})
    for i, re_kd, im_kd, level, eps in w1_origins(units):
        c = cases[(re_kd, im_kd, eps)]
        c["levels"].add(level)
        for _cls, rs in by_unit[i].items():
            ok = all(r["input"] <= eps for r in rs)
            c["within"] += ok
            for f in forms:
                if bound(rs[0], *f) <= THETA * eps:
                    c[f][0] += 1
                    c[f][1] += not ok
    names = ["S6", "E′"] + [f"({f[0]:g}, {f[1]:g})" for f in forms[2:]]
    print("Classes taken per W1 case and ε (interpolated build), summed over its kept levels; in brackets "
          "those above ε:")
    print()
    print("| Re kD | Im kD | ε | levels | within ε | " + " | ".join(names) + " |")
    print("| ---: | ---: | --- | --- | ---: | " + " | ".join("---:" for _ in names) + " |")
    for (re_kd, im_kd, eps), c in sorted(cases.items(), key=lambda kv: (kv[0][0], kv[0][1], -kv[0][2])):
        cells = [f"{c[f][0]}" + (f" ({c[f][1]})" if c[f][1] else "") for f in forms]
        levels = ",".join(str(level) for level in sorted(c["levels"]))
        print(f"| {re_kd:g} | {im_kd:g} | {eps:.0e} | {levels} | {c['within']} | " + " | ".join(cells) + " |")


def worst(path, args):
    units, rows = load(path)
    forms = [(1.0, 1.0), (0.0, 0.0)] + parse_forms(args, units, rows)
    names = ["S6", "E′"] + [f"({f[0]:g}, {f[1]:g})" for f in forms[2:]]
    bands = defaultdict(lambda: [0.0] * len(forms))
    counts = defaultdict(int)
    for r in rows:
        if not finite(r):
            continue
        u = units[r["unit"]]
        key = (u["eta"], round(u["ka"], 2))
        counts[key] += 1
        for j, f in enumerate(forms):
            bands[key][j] = max(bands[key][j], r["input"] / bound(r, *f))
    print("The largest input-relative error over E_d per (η, k a), both builds and placements, every degree:")
    print()
    print("| η | k a | rows | " + " | ".join(f"input ÷ E, {n}" for n in names) + " |")
    print("| ---: | ---: | ---: | " + " | ".join("---:" for _ in names) + " |")
    for key in sorted(bands, key=lambda k: (k[0], -k[1])):
        cells = [f"{v:.2e}" for v in bands[key]]
        print(f"| {key[0]:g} | {key[1]:.2f} | {counts[key]} | " + " | ".join(cells) + " |")


def main():
    if len(sys.argv) < 3:
        print(__doc__)
        sys.exit(2)
    mode, path, rest = sys.argv[1], sys.argv[2], sys.argv[3:]
    if mode == "check":
        check(path)
    elif mode == "fit":
        fit(path)
    elif mode == "classes":
        classes(path, rest)
    elif mode == "worst":
        worst(path, rest)
    else:
        print(__doc__)
        sys.exit(2)


if __name__ == "__main__":
    main()
