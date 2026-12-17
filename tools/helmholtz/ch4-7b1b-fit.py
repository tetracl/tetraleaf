#!/usr/bin/env python3
"""tools/helmholtz/ch4-7b1b-fit.py: the fit and checks of Helmholtz CH4.7b1b's `TableBuildCosts`
(docs/helmholtz/tasks/CH4.7b1b.md) from tools/helmholtz/ch4-7b1b-runs.sh's outputs:

    python3 tools/helmholtz/ch4-7b1b-fit.py fit <sweep-dir>      the constants of one class (Rust), the fit points
    python3 tools/helmholtz/ch4-7b1b-fit.py check <sweep-dir>    the held-out points against the fit, the reading
    python3 tools/helmholtz/ch4-7b1b-fit.py points <sweep-dir>   every point, the median of its launches
    python3 tools/helmholtz/ch4-7b1b-fit.py fmm <fmm-dir>…       the FMM's levels against "modelled s"
    python3 tools/helmholtz/ch4-7b1b-fit.py selftest

A sweep directory holds one row per launch (`helmholtz_table_build`, `<family>-<k̂>-<ε>[-p<p>]-<tag>-<round>.md`); a
point is the median of its rounds. The fit is CHA.7d2's non-negative least squares (`cha-7d2-fit.py`'s `fit`, weights
1 / seconds) per family on the points tagged `fit` above `FLOOR` seconds, in thread-ns:

- rcr: c₀ + c₂ q² + c₃ q³; batched: c₀ + c₄ q⁴ + c₅ q⁵; diagonal: c₀ + c₂ m q² + c₃ m q³ + d₃ q³ (m the classes);
- waves (the tables' seconds less the quadrature's), per iprec: c₀ + c₂ q² + c₃ q³ + c_κ |κ| q²;
- quadrature (its own timing), per iprec: a + b |κ|;

q = p + 1. The reading (the plan's, stated before the runs): over the held-out points above `FLOOR`, the median of
|modelled ÷ measured − 1| ≤ 0.25 and every ratio within [0.5, 2]; on the FMM's levels above `FMM_FLOOR` of the
family's thread-seconds summed over the ranks, the same, reported per class.
"""

import importlib.util
import statistics
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import common  # noqa: E402

_spec = importlib.util.spec_from_file_location("cha_7d2_fit", HERE / "cha-7d2-fit.py")
base = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(base)

FLOOR = 1e-4
# A variant reported beside the plan's fit, never adopted by itself (CH4.7b1b's report §3): KHAT_MAX=<k̂> leaves the
# points above k̂ out of both the fit and the held-out set, for the families named in KHAT_FAMILIES (default rcr).
KHAT_MAX = float(__import__("os").environ.get("KHAT_MAX", "inf"))
KHAT_FAMILIES = __import__("os").environ.get("KHAT_FAMILIES", "rcr").split(",")
FMM_FLOOR = 5e-4
MEDIAN_BOUND = 0.25
RATIO_BOUNDS = (0.5, 2.0)
COLUMNS = ["family", "k_hat", "kappa", "eps", "p", "iprec", "waves", "classes", "seconds", "wall", "quadrature", "mb"]
# Each family's terms: name → (exponent of q, factor).
TERMS = {
    "rcr": {"c0": lambda r: 1.0, "c2": lambda r: q(r) ** 2, "c3": lambda r: q(r) ** 3},
    "batched": {"c0": lambda r: 1.0, "c4": lambda r: q(r) ** 4, "c5": lambda r: q(r) ** 5},
    "diagonal": {
        "c0": lambda r: 1.0,
        "c2": lambda r: r["classes"] * q(r) ** 2,
        "c3": lambda r: r["classes"] * q(r) ** 3,
        "d3": lambda r: q(r) ** 3,
    },
    "waves": {
        "c0": lambda r: 1.0,
        "c2": lambda r: q(r) ** 2,
        "c3": lambda r: q(r) ** 3,
        "ck": lambda r: abs(r["kappa"]) * q(r) ** 2,
    },
    "quadrature": {"a": lambda r: 1.0, "b": lambda r: abs(r["kappa"])},
}
ORDER = {"rcr": ["c0", "c2", "c3"], "batched": ["c0", "c4", "c5"], "diagonal": ["c0", "c2", "c3", "d3"],
         "waves": ["c0", "c2", "c3", "ck"], "quadrature": ["a", "b"]}


def q(row):
    return row["p"] + 1.0


def parse_row(line):
    values = common.cells(line)
    if len(values) != len(COLUMNS):
        return None
    row = dict(zip(COLUMNS, values))
    if row["seconds"] == "none":
        return None
    out = {"family": row["family"], "k_hat": float(row["k_hat"]), "kappa": float(row["kappa"]),
           "eps": float(row["eps"]), "p": int(row["p"]), "classes": int(row["classes"]),
           "waves": int(row["waves"]), "seconds": float(row["seconds"])}
    out["iprec"] = int(row["iprec"]) if row["iprec"] not in ("–", "-") else None
    out["quadrature"] = float(row["quadrature"]) if row["quadrature"] not in ("–", "-") else None
    return out


def points(directory):
    """{(family, k̂, ε, p, tag): median row} over the rounds of each point."""
    launches = defaultdict(list)
    for path in sorted(Path(directory).glob("*.md")):
        stem = path.stem
        name, _, _ = stem.rpartition("-")  # drop the round
        tag = name.rpartition("-")[2]
        for line in path.read_text(encoding="utf-8").splitlines():
            if line.startswith("|") and not line.startswith("| family") and not line.startswith("| ---"):
                row = parse_row(line)
                if row is not None:
                    row["tag"] = tag
                    launches[(name, tag)].append(row)
    out = {}
    for key, rows in launches.items():
        row = dict(rows[0])
        if row["family"] in KHAT_FAMILIES and row["k_hat"] > KHAT_MAX:
            continue
        row["seconds"] = statistics.median(r["seconds"] for r in rows)
        if row["quadrature"] is not None:
            row["quadrature"] = statistics.median(r["quadrature"] for r in rows)
        row["launches"] = len(rows)
        row["spread"] = (max(r["seconds"] for r in rows) / min(r["seconds"] for r in rows) - 1.0
                         if min(r["seconds"] for r in rows) > 0 else 0.0)
        out[key] = row
    return out


def groups(rows):
    """[(group, row, y seconds)]: each point in its fit groups (waves split into tables and quadrature, per iprec)."""
    out = []
    for row in rows:
        family = row["family"]
        if family == "waves":
            if row["iprec"] is None or row["quadrature"] is None:
                continue
            out.append((f"waves{row['iprec']}", row, row["seconds"] - row["quadrature"]))
            out.append((f"quadrature{row['iprec']}", row, row["quadrature"]))
        else:
            out.append((family, row, row["seconds"]))
    return out


def terms_of(group):
    return TERMS[group.rstrip("123")]


def fit_all(rows):
    """{group: {term: ns}} on the rows above FLOOR."""
    by_group = defaultdict(list)
    for group, row, y in groups(rows):
        if y > FLOOR:
            by_group[group].append(({k: f(row) for k, f in terms_of(group).items()}, y * 1e9))
    return {g: base.fit(eq) for g, eq in by_group.items()}


def modelled(params, group, row):
    """The model's seconds of `row` in `group`, `params` every group's constants."""
    constants = params.get(group, {})
    return sum(constants.get(k, 0.0) * f(row) for k, f in terms_of(group).items()) * 1e-9


def reading(ratios):
    """(n, median |r − 1|, min, max, pass)."""
    if not ratios:
        return 0, float("nan"), float("nan"), float("nan"), False
    med = statistics.median(abs(r - 1.0) for r in ratios)
    lo, hi = min(ratios), max(ratios)
    ok = med <= MEDIAN_BOUND and RATIO_BOUNDS[0] <= lo and hi <= RATIO_BOUNDS[1]
    return len(ratios), med, lo, hi, ok


def rust(params):
    """The constants as `TableBuildCosts`' fields."""
    def values(group):
        return ", ".join(f"{params.get(group, {}).get(k, 0.0):.6g}" for k in ORDER[group.rstrip("123")])
    waves = ", ".join(f"[{values(f'waves{i}')}]" for i in (1, 2, 3))
    quad = ", ".join(f"[{values(f'quadrature{i}')}]" for i in (1, 2, 3))
    return (f"    rcr_m2l: [{values('rcr')}],\n    batched: [{values('batched')}],\n"
            f"    diagonal: [{values('diagonal')}],\n    plane_wave: [{waves}],\n    quadrature: [{quad}],")


def cmd_fit(directory):
    found = points(directory)
    fit_rows = [r for (name, tag), r in found.items() if tag == "fit"]
    params = fit_all(fit_rows)
    print(f"Fit on {len(fit_rows)} points of {directory} (above {FLOOR} s):\n")
    print("| group | points | constants (ns) | fit median |r−1| | fit min, max |")
    print("| --- | ---: | --- | ---: | --- |")
    for group in sorted(params):
        ratios = [modelled(params, g, r) / y for g, r, y in groups(fit_rows) if g == group and y > FLOOR]
        n, med, lo, hi, _ = reading(ratios)
        consts = ", ".join(f"{k} {v:.4g}" for k, v in params[group].items())
        print(f"| {group} | {n} | {consts} | {med:.3f} | {lo:.2f}, {hi:.2f} |")
    print("\n```rust")
    print(rust(params))
    print("```")
    return params


def cmd_check(directory):
    found = points(directory)
    fit_rows = [r for (name, tag), r in found.items() if tag == "fit"]
    held = [r for (name, tag), r in found.items() if tag == "held"]
    params = fit_all(fit_rows)
    print(f"Held out: {len(held)} points of {directory} (above {FLOOR} s), against the fit:\n")
    print("| group | points | median |r−1| | min | max | reading |")
    print("| --- | ---: | ---: | ---: | ---: | --- |")
    worst = defaultdict(list)
    for group in sorted(params):
        ratios = []
        for g, r, y in groups(held):
            if g == group and y > FLOOR:
                ratio = modelled(params, g, r) / y
                ratios.append(ratio)
                worst[group].append((abs(ratio - 1.0), ratio, r))
        n, med, lo, hi, ok = reading(ratios)
        print(f"| {group} | {n} | {med:.3f} | {lo:.2f} | {hi:.2f} | {'fits' if ok else '**misses**'} |")
    print("\nThe three worst held-out points per group:\n")
    print("| group | k̂ | ε | p | iprec | classes | measured s | modelled s | ratio |")
    print("| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for group in sorted(worst):
        for _, ratio, r in sorted(worst[group], key=lambda x: -x[0])[:3]:
            y = r["quadrature"] if group.startswith("quadrature") else (
                r["seconds"] - r["quadrature"] if group.startswith("waves") else r["seconds"])
            print(f"| {group} | {r['k_hat']} | {r['eps']:g} | {r['p']} | {r['iprec'] or '–'} | {r['classes']} "
                  f"| {y:.6f} | {modelled(params, group, r):.6f} | {ratio:.2f} |")


def cmd_points(directory):
    found = points(directory)
    print("| family | tag | k̂ | ε | p | iprec | waves | classes | seconds | quadrature s | launches | spread |")
    print("| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for (name, tag), r in sorted(found.items(), key=lambda kv: (kv[1]["family"], kv[1]["k_hat"], kv[1]["eps"],
                                                                 kv[1]["p"])):
        quad = f"{r['quadrature']:.6f}" if r["quadrature"] is not None else "–"
        print(f"| {r['family']} | {tag} | {r['k_hat']} | {r['eps']:g} | {r['p']} | {r['iprec'] or '–'} | {r['waves']} "
              f"| {r['classes']} | {r['seconds']:.6f} | {quad} | {r['launches']} | {100 * r['spread']:.0f} % |")


def fmm_levels(path):
    """[(case label, family, level, thread-s, modelled s)] of one helmholtz_accuracy output: one build's thread-seconds,
    the sum over the ranks for the families built once per node (the matrices by the leader, the diagonal form by the
    node's ranks a share each; the runs are one node), the largest rank's for the waves, which every rank builds."""
    table = common.find_table(common.tables(path), heading="M2L tables by level")
    if table is None:
        return []
    out = []
    for row in table.rows:
        model = row.get("modelled s", "–")
        if model in ("–", "-", ""):
            continue
        seconds = float(row["thread-s"] if row["family"] == "waves" else row["thread-s Σ"])
        out.append((f"{row['Workload']} {row['degrees']} {row['ranks × threads']}", row["family"], int(row["level"]),
                    seconds, float(model)))
    return out


def cmd_fmm(directories):
    by_level = defaultdict(list)
    for directory in directories:
        for path in sorted(Path(directory).rglob("*.md")):
            cls = common.cost_class(path)
            for case, family, level, seconds, model in fmm_levels(path):
                by_level[(cls, case, family, level)].append((seconds, model))
    print("| class | case | family | level | one build's thread-s (median) | modelled s | ratio |")
    print("| --- | --- | --- | ---: | ---: | ---: | ---: |")
    ratios = defaultdict(list)
    for (cls, case, family, level), values in sorted(by_level.items()):
        seconds = statistics.median(v[0] for v in values)
        model = values[0][1]
        ratio = model / seconds if seconds > 0 else float("nan")
        mark = "" if seconds >= FMM_FLOOR else " (below the floor)"
        print(f"| {cls} | {case} | {family} | {level} | {seconds:.6f} | {model:.6f} | {ratio:.2f}{mark} |")
        if seconds >= FMM_FLOOR:
            ratios[(cls, family)].append(ratio)
    print("\n| class | family | levels | median |r−1| | min | max | reading |")
    print("| --- | --- | ---: | ---: | ---: | ---: | --- |")
    for (cls, family), rs in sorted(ratios.items()):
        n, med, lo, hi, ok = reading(rs)
        print(f"| {cls} | {family} | {n} | {med:.3f} | {lo:.2f} | {hi:.2f} | {'fits' if ok else '**misses**'} |")


def selftest():
    rows = []
    truth = {"c0": 2e4, "c2": 50.0, "c3": 3.0}
    for p in range(5, 60, 5):
        r = {"family": "rcr", "k_hat": 1.0, "kappa": 2.0, "eps": 1e-6, "p": p, "classes": 0, "waves": 0,
             "iprec": None, "quadrature": None}
        r["seconds"] = sum(truth[k] * f(r) for k, f in TERMS["rcr"].items()) * 1e-9
        rows.append(r)
    params = fit_all(rows)["rcr"]
    for k, v in truth.items():
        assert abs(params[k] - v) <= 1e-6 * v, (k, params[k], v)
    assert reading([1.0, 1.1, 0.9])[4] and not reading([1.0, 2.5])[4]
    line = "| waves | 2 | 4 | 1e-6 | 15 | 2 | 1864 | 0 | 6.951168e-3 | 9.127875e-3 | 4.564125e-3 | 5.220 |"
    r = parse_row(line)
    assert r["iprec"] == 2 and r["quadrature"] == 4.564125e-3 and r["p"] == 15
    assert parse_row("| waves | 30 | 60 | 1e-8 | 74 | – | 0 | 0 | none | 1.886002e-1 | – | 0.000 |") is None
    assert "plane_wave: [[" in rust({"waves1": {"c0": 1.0}})
    print("selftest: passed")


def main(argv):
    if len(argv) < 2:
        print(__doc__)
        return 2
    command, args = argv[1], argv[2:]
    if command == "fit":
        cmd_fit(args[0])
    elif command == "check":
        cmd_check(args[0])
    elif command == "points":
        cmd_points(args[0])
    elif command == "fmm":
        cmd_fmm(args)
    elif command == "selftest":
        selftest()
    else:
        print(__doc__)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
