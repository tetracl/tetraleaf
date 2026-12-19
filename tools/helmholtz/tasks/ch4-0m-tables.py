#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch4-0m-tables.py: the tables of Helmholtz CH4.0m's Kathleen runs (docs/helmholtz/tasks/CH4.0m.md,
"Machine runs"; tools/helmholtz/tasks/ch4-0m-runs.sh), from <out-dir>:

    python3 tools/helmholtz/tasks/ch4-0m-tables.py <stage> <out-dir>      (stage: matrix, kinds, one, defaults)
    python3 tools/helmholtz/tasks/ch4-0m-tables.py selftest

matrix, kinds, one  per case, kD, ε: the levels whose M2L differs between A (`main`) and B (the branch) under `--m2l
          auto` (level:boxes:p A→B), the evaluation's median over the launches on A and on B, the per-level best (B's
          Rotation evaluation with each level's M2L the smaller of Rotation's and Batched's, medians), B ÷ best,
          A ÷ best, B ÷ A, and whether A's and B's checksums are equal (bit for bit) and their φ and ∇φ errors
          (sampled, against the direct sum). The acceptance reads B ÷ best ≤ 1.10 on W1 kD 30 and W3 kD 10 at 1e-3.
defaults  per case, kD, ε under `--settings defaults`: the levels whose M2L differs, A's and B's φ and ∇φ errors
          (sampled, against the direct sum), the checksums equal or not, and B's evaluation ÷ A's (one launch a side,
          reported only).

Medians: statistics.median over a setting's launches (REPEATS of the runs script, 3 by default).
"""
import importlib.util
import re
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

_spec = importlib.util.spec_from_file_location("group_f_tables", Path(__file__).resolve().parent / "group-f-tables.py")
group_f = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(group_f)
m2l_levels, median, fmt, ratio = group_f.m2l_levels, group_f.median, group_f.fmt, group_f.ratio


def summary(path):
    """{(kD, ε): run row} of a `helmholtz_accuracy` output's first table."""
    return {(r["kD"], r["ε"]): r for r in common.accuracy_rows(path)}


def launches(out, stage):
    """{(case, side): [path]} of a stage's launches named <case>-<side>-<r> or <case>-<side>."""
    runs = {}
    for path in sorted((out / stage).glob("*.md")):
        m = re.match(r"(.+)-([ABRC])(?:-\d+)?$", path.stem)
        if m:
            runs.setdefault((m.group(1), m.group(2)), []).append(path)
    return runs


def order(key):
    """Sorts (kD, ε) keys by kD's number (a complex or Yukawa label after), then ε."""
    value = common.number(key[0])
    return (value is None, value or 0.0, key[0], key[1] or "")


def moved(a_levels, b_levels):
    """The levels whose `ran` differs, as `level:boxes:p a→b`."""
    out = []
    for level in sorted(set(a_levels) | set(b_levels)):
        a, b = a_levels.get(level), b_levels.get(level)
        ran_a, ran_b = (a or {}).get("ran"), (b or {}).get("ran")
        if ran_a != ran_b:
            row = b or a
            out.append(f"{level}:{row['boxes']}:{row['p']} {ran_a}→{ran_b}")
    return ", ".join(out) or "–"


def compare(out, stage):
    runs = launches(out, stage)
    parsed = {key: [m2l_levels(p) for p in paths] for key, paths in runs.items()}
    sums = {key: [summary(p) for p in paths] for key, paths in runs.items()}
    lines = ["| case | kD | ε | levels moved (level:boxes:p A→B) | A s | B s | per-level best s | B ÷ best | A ÷ best | "
             "B ÷ A | checksums | φ A | φ B | ∇φ A | ∇φ B |",
             "| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |"]
    for case in sorted({c for c, _ in runs}):
        keys = sorted({k for p in parsed.get((case, "B"), []) for k in p}, key=order)
        for key in keys:
            def evaluate(side):
                return median([p[key][1] for p in parsed.get((case, side), []) if key in p])

            def level_seconds(side, level):
                return median([common.number(p[key][0][level]["M2L s"]) for p in parsed.get((case, side), [])
                               if key in p and level in p[key][0]])
            first = {side: next((p[key][0] for p in parsed.get((case, side), []) if key in p), {}) for side in "ABRC"}
            levels = sorted(set(first["R"]) | set(first["C"]))
            best = None
            if evaluate("R") is not None:
                best = evaluate("R")
                for level in levels:
                    rot, bat = level_seconds("R", level), level_seconds("C", level)
                    if rot is not None and bat is not None:
                        best -= max(0.0, rot - bat)
            a, b = evaluate("A"), evaluate("B")
            sa = [s[key] for s in sums.get((case, "A"), []) if key in s]
            sb = [s[key] for s in sums.get((case, "B"), []) if key in s]
            checks_a = {s["checksum"] for s in sa}
            checks_b = {s["checksum"] for s in sb}
            same = "equal" if checks_a == checks_b and len(checks_a) == 1 else (
                "differ" if len(checks_a) == 1 and len(checks_b) == 1 else f"A {len(checks_a)}, B {len(checks_b)}")
            lines.append(f"| {case} | {key[0]} | {key[1]} | {moved(first['A'], first['B'])} | {fmt(a)} | {fmt(b)} | "
                         f"{fmt(best)} | {fmt(ratio(b, best), 3)} | {fmt(ratio(a, best), 3)} | {fmt(ratio(b, a), 3)} | "
                         f"{same} | {sa[0]['φ'] if sa else '–'} | {sb[0]['φ'] if sb else '–'} | "
                         f"{sa[0]['∇φ'] if sa else '–'} | {sb[0]['∇φ'] if sb else '–'} |")
    return lines


def defaults(out):
    runs = launches(out, "defaults")
    lines = ["| case | kD | ε | levels moved (level:boxes:p A→B) | φ A | φ B | ∇φ A | ∇φ B | checksums | B ÷ A eval |",
             "| --- | --- | --- | --- | ---: | ---: | ---: | ---: | --- | ---: |"]
    for case in sorted({c for c, _ in runs}):
        a_path, b_path = runs.get((case, "A"), [None])[0], runs.get((case, "B"), [None])[0]
        if a_path is None or b_path is None:
            continue
        sa, sb = summary(a_path), summary(b_path)
        la, lb = m2l_levels(a_path), m2l_levels(b_path)
        for key in sorted(sb, key=order):
            ra, rb = sa.get(key), sb[key]
            if ra is None:
                continue
            same = "equal" if ra["checksum"] == rb["checksum"] else "differ"
            ea, eb = la.get(key, ({}, None)), lb.get(key, ({}, None))
            lines.append(f"| {case} | {key[0]} | {key[1]} | {moved(ea[0], eb[0])} | {ra['φ']} | {rb['φ']} | {ra['∇φ']} | "
                         f"{rb['∇φ']} | {same} | {fmt(ratio(eb[1], ea[1]), 3)} |")
    return lines


def selftest():
    assert moved({2: {"ran": "batched-fused", "boxes": "64", "p": "12"}},
                 {2: {"ran": "rotation", "boxes": "64", "p": "12"}}) == "2:64:12 batched-fused→rotation"
    assert moved({3: {"ran": "rotation"}}, {3: {"ran": "rotation"}}) == "–"
    m = re.match(r"(.+)-([ABRC])(?:-\d+)?$", "w4-cube-R-2")
    assert m and m.group(1) == "w4-cube" and m.group(2) == "R"
    m = re.match(r"(.+)-([ABRC])(?:-\d+)?$", "w4-clusters-B")
    assert m and m.group(1) == "w4-clusters" and m.group(2) == "B"
    print("selftest ok")


def main():
    if sys.argv[1:] == ["selftest"]:
        selftest()
        return
    stage, out = sys.argv[1], Path(sys.argv[2])
    lines = defaults(out) if stage == "defaults" else compare(out, stage)
    print("\n".join(lines))


if __name__ == "__main__":
    main()
