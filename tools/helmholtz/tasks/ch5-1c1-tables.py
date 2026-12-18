#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch5-1c1-tables.py: the tables of Helmholtz CH5.1c1's report (the damping factor's
fit per pair in the input-relative measure; docs/helmholtz/tasks/CH5.1c1.md) from the output of
`helmholtz_diagonal_pairs` (tools/helmholtz/tasks/ch5-1c1-runs.sh, stage `pairs`):

    python3 tools/helmholtz/tasks/ch5-1c1-tables.py check   <pairs.md>
    python3 tools/helmholtz/tasks/ch5-1c1-tables.py fit     <pairs.md>
    python3 tools/helmholtz/tasks/ch5-1c1-tables.py classes <pairs.md> [β_t,β_a …]
    python3 tools/helmholtz/tasks/ch5-1c1-tables.py worst   <pairs.md> [β_t,β_a …]

The bound of a row with the factor e^{Im(k)(β_t |t| + β_a 2a)} is E_d = τ e^{β_t x_t + β_a x_a} + C₀u (τ the
row's `term`, E′ − C₀u). S6's factor is (1, 1), E′ is (0, 0).

- `check`: the harness against CH4.3a: every row's per-pair error within 2E under S6's factor, in S6's
  range k a ≥ 2.8 (rows below it listed), per build; the rows read against the chain in double-double;
  non-finite rows.
- `fit`: first the undamped excess, per placement and build: the largest input-relative error over 2E′
  where S6's factor is at most e^{NEAR_REAL} (Im(k)(|t| + 2a) ≤ 0.5: rounding no damping factor answers
  for, C_T's and C₀'s), and the allowance c, the largest excess rounded up to 0.25 (at least 1); then per
  β_t on the grid 0, 0.1, …, 1 the least β_a with every row's input-relative error within 2 c E_d, per
  build and over both, with the binding row, at c = 1 and at the allowance; then the candidates (β_t, β_a
  rounded up to 0.05 at the allowance) and the model's form (0, 1) (module documentation of
  `helmholtz_diagonal_pairs`), the classes each takes on the W1 set's origins per build, the candidate
  that takes the most with the interpolated build (the default) marked.
- `classes`: per W1 case (Re kD, Im kD) and ε, summed over its levels, the classes each form takes (S6's,
  E′ and the named forms; default the model's (0, 1) and the candidate that takes the most) against the classes whose input-relative
  error is within ε at every placement, and the classes a form takes whose error is above ε.
- `worst`: per (η, k a) band the largest input-relative error over E under S6's factor, E′ and the named
  forms (CH4.3a's report §5 table, widened).
"""

import math
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

THETA = 0.5
S6_MIN_KA = 2.8
GRID = [round(0.1 * i, 1) for i in range(11)]
STEP = 0.05
NEAR_REAL = 0.5
MODEL = (0.0, 1.0)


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


def least_beta_a(row, beta_t, c=1.0):
    """The least β_a with input ≤ 2 c E_d (−inf: none needed)."""
    half = row["input"] / (2 * c)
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
    print("Per pair against RCR under S6's factor, in S6's range k a ≥ 2.8 (CH4.3a's check), per placement and "
          "build; the near-real rows (Im(k)(|t| + 2a) ≤ 0.5) apart; and the rows read in double-double:")
    print()
    print("| placement | build | rows | largest per pair ÷ E | above 2E | near-real: largest ÷ E | near-real above 2E "
          "| below 2.8 above 2E | read in double-double |")
    print("| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    worst_rows = []
    for pl in ("uniform", "far"):
        for build in sorted({r["build"] for r in rows}):
            sel = [r for r in rows if r["build"] == build and r["placement"] == pl and finite(r)]
            inside = [r for r in sel if units[r["unit"]]["ka"] >= S6_MIN_KA]
            below = [r for r in sel if units[r["unit"]]["ka"] < S6_MIN_KA]
            ratio = lambda r: r["per_pair"] / bound(r, 1, 1)  # noqa: E731
            top = max(inside, key=ratio)
            worst_rows.append(top)
            near = [r for r in inside if near_real(r)]
            near_top = max(ratio(r) for r in near)
            print(
                f"| {pl} | {build} | {len(inside)} | {ratio(top):.3g} | {sum(ratio(r) > 2 for r in inside)} "
                f"| {near_top:.3g} | {sum(ratio(r) > 2 for r in near)} | {sum(ratio(r) > 2 for r in below)} "
                f"| {sum(r['extended'] for r in sel)} |"
            )
    print()
    for r in worst_rows:
        print(f"- largest: {describe(units, r)}: per pair {r['per_pair']:.3e}, E {bound(r, 1, 1):.3e}, "
              f"input {r['input']:.3e}")


def near_real(row):
    return row["x_t"] + row["x_a"] <= NEAR_REAL


def excess(rows):
    """{(placement, build): (the largest input ÷ 2E′ over the near-real rows, its row)} and the allowance c."""
    out = {}
    for r in rows:
        if not (finite(r) and near_real(r)):
            continue
        key = (r["placement"], r["build"])
        v = r["input"] / (2 * bound(r, 0, 0))
        if key not in out or v > out[key][0]:
            out[key] = (v, r)
    largest = max(v for v, _ in out.values())
    return out, max(1.0, math.ceil(largest / 0.25 - 1e-9) * 0.25)


def fit_table(units, rows, c=1.0):
    """{build or 'both': [(β_t, β_a, binding row)]} with the allowance c."""
    out = {}
    builds = sorted({r["build"] for r in rows})
    for name in builds + ["both"]:
        sel = [r for r in rows if finite(r) and (name == "both" or r["build"] == name)]
        line = []
        for bt in GRID:
            best, arg = -math.inf, None
            for r in sel:
                y = least_beta_a(r, bt, c)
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
    out = [(bt, round_up(y)) for bt, y, _ in table["both"] if math.isfinite(y) or y == -math.inf]
    return out + ([MODEL] if MODEL not in out else [])


def recommend(units, rows):
    _, c = excess(rows)
    table = fit_table(units, rows, c)
    cands = candidates(table)
    taken, _, _ = classes_taken(units, rows, cands)
    return max(cands, key=lambda f: (taken[f], -f[0])), table, cands, taken


def fit(path):
    units, rows = load(path)
    found, c = excess(rows)
    print(f"The undamped excess (near-real rows, Im(k)(|t| + 2a) ≤ {NEAR_REAL}): the largest input-relative "
          f"error over 2E′; the allowance c = {c:g}.")
    print()
    print("| placement | build | near-real rows | input ÷ 2E′ | row |")
    print("| --- | --- | ---: | ---: | --- |")
    for (pl, b), (v, r) in sorted(found.items()):
        n = sum(1 for x in rows if x["placement"] == pl and x["build"] == b and near_real(x))
        print(f"| {pl} | {b} | {n} | {v:.3f} | {describe(units, r)} |")
    print()
    one = fit_table(units, rows, 1.0)
    best, table, cands, taken = recommend(units, rows)
    builds = [b for b in table if b != "both"]
    print(f"The least β_a per β_t with every row's input-relative error within 2 c E_d, at c = 1 and at c = {c:g} "
          "(−∞: no factor needed):")
    print()
    print("| β_t | β_a, c = 1 | " + " | ".join(f"β_a, {b}" for b in builds)
          + " | β_a, both | binding row (both) |")
    print("| ---: | ---: | " + " | ".join("---:" for _ in builds) + " | ---: | --- |")
    for i, bt in enumerate(GRID):
        cells = [f"{table[b][i][1]:.3f}" for b in builds]
        _, y, arg = table["both"][i]
        bind = describe(units, arg) if arg else "–"
        print(f"| {bt:.1f} | {one['both'][i][1]:.3f} | " + " | ".join(cells) + f" | {y:.3f} | {bind} |")
    print()
    forms = [(1.0, 1.0), (0.0, 0.0)] + cands
    print("Classes taken on the W1 set's origins (summed over every origin's kept levels; in brackets those "
          "whose input-relative error exceeds ε at some placement):")
    print()
    print("| form (β_t, β_a) | interpolated | direct |")
    print("| --- | ---: | ---: |")
    per = {b: classes_taken(units, rows, forms, b) for b in ("interpolated", "direct")}
    print(f"| within ε | {per['interpolated'][2]} | {per['direct'][2]} |")
    for f in forms:
        name = {(1.0, 1.0): "S6's factor (1, 1)", (0.0, 0.0): "E′ (0, 0)"}.get(f, f"({f[0]:.1f}, {f[1]:.2f})")
        if f == MODEL:
            name += ", the model"
        if f == best:
            name += ", most classes"
        cells = []
        for b in ("interpolated", "direct"):
            t_, w_, _ = per[b]
            cells.append(f"{t_[f]}" + (f" ({w_[f]})" if w_[f] else ""))
        print(f"| {name} | " + " | ".join(cells) + " |")


def parse_forms(args, units, rows):
    if args:
        return [tuple(float(v) for v in a.split(",")) for a in args]
    best = recommend(units, rows)[0]
    return [MODEL] + ([best] if best != MODEL else [])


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
