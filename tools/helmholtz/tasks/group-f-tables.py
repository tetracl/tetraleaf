#!/usr/bin/env python3
"""tools/helmholtz/tasks/group-f-tables.py: the tables of Helmholtz group F's campaign (docs/helmholtz/tasks/group-f.md,
"Machine runs"; tools/helmholtz/tasks/group-f-runs.sh), from one machine's <out-dir>:

    python3 tools/helmholtz/tasks/group-f-tables.py <stage> <out-dir>      (stage: rows, diagonal, kinds, d9)
    python3 tools/helmholtz/tasks/group-f-tables.py selftest

rows      CH4.0f: per case, kD, ε and level of Batched (the level's boxes, p), the medians over the launches of the
          level's M2L seconds under Rotation, Batched with the rows off and with them on (`auto`), the ratios
          auto ÷ off and auto ÷ Rotation (the acceptance: within 1.10 of Rotation's, or Rotation's, on the levels of
          64-5,000 boxes; flagged "*" above 1.10); then per case the evaluation's median under `--m2l auto` with the
          rows off and on, and the per-level best (the Rotation evaluation with each level's M2L the smaller of
          Rotation's and Batched-auto's) with auto-auto ÷ best (the acceptance: within 1.10).
diagonal  CH4.2d: per W1 case and level of the diagonal form, the medians over each side's launches of the level's
          thread-seconds of S -> F, the pairs and F -> R and the M2L seconds, B ÷ A (main A, branch B).
kinds     CH4.9c: per degree the medians of the P2M, L2P, P2P and M2L kinds (ms, the slowest rank's) and the evaluation
          (ms), each side, B ÷ A, and P2M + L2P's share of the evaluation on each side.
d9        D9: tools/helmholtz/tasks/group-a-tables.py on <out-dir>/d9 (main, branch).

Medians: statistics.median over the launches of a setting or side (REPEATS of the runs script, 3 by default).
"""
import re
import statistics
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

SETTINGS_ROWS = ("rotation", "batched-off", "batched-auto", "auto-off", "auto-auto")


def median(values):
    values = [v for v in values if v is not None]
    return statistics.median(values) if values else None


def fmt(value, digits=4):
    return "–" if value is None else f"{value:.{digits}f}"


def ratio(a, b):
    return None if a is None or b in (None, 0) else a / b


def evaluate_seconds(cell):
    """The evaluation's seconds in a Σ row's `ran` cell ("evaluate 0.0443 s (of 2; …)")."""
    m = re.search(r"evaluate ([0-9.]+) s", cell or "")
    return float(m.group(1)) if m else None


def m2l_levels(path):
    """{(kD, ε): ({level: row}, evaluate seconds)} of a `helmholtz_accuracy --levels` output."""
    t = common.find_table(common.tables(path), heading="M2L per level")
    out = {}
    for row in t.rows if t else []:
        key = (row["kD"], common.eps_token(row["degrees"]))
        levels, evaluate = out.get(key, ({}, None))
        if row["level"] == "Σ":
            evaluate = evaluate_seconds(row["ran"])
        else:
            levels[int(row["level"])] = row
        out[key] = (levels, evaluate)
    return out


def rows(out):
    runs = {}  # (case, setting) -> [parsed]
    for path in sorted((out / "rows").glob("*.md")):
        m = re.match(r"(.+)-(" + "|".join(SETTINGS_ROWS) + r")-(\d+)$", path.stem)
        if m:
            runs.setdefault((m.group(1), m.group(2)), []).append(m2l_levels(path))
    cases = sorted({case for case, _ in runs})
    lines = ["| case | kD | ε | level | boxes | p | Rotation s | Batched off s | Batched auto s | auto ÷ off | auto ÷ Rotation |",
             "| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"]
    evaluation = ["| case | kD | ε | auto, rows off s | auto, rows on s | on ÷ off | per-level best s | on ÷ best |",
                  "| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |"]
    for case in cases:
        keys = sorted({k for parsed in runs.get((case, "batched-auto"), []) for k in parsed},
                      key=lambda k: (float(k[0]), k[1] or ""))
        for key in keys:
            def level_seconds(setting, level):
                return median([common.number(p[key][0][level]["M2L s"]) for p in runs.get((case, setting), [])
                               if key in p and level in p[key][0]])
            levels = sorted({lv for p in runs[(case, "batched-auto")] if key in p for lv in p[key][0]})
            best_levels = 0.0
            for level in levels:
                row = next(p[key][0][level] for p in runs[(case, "batched-auto")] if key in p and level in p[key][0])
                rot, off, on = (level_seconds(s, level) for s in ("rotation", "batched-off", "batched-auto"))
                best_levels += min(v for v in (rot, on) if v is not None) if (rot or on) is not None else 0.0
                if row["ran"] != "batched":
                    continue
                boxes = int(row["boxes"]) if row["boxes"].isdigit() else None
                against = ratio(on, rot)
                flag = " *" if against is not None and against > 1.10 and boxes and 64 <= boxes <= 5000 else ""
                lines.append(f"| {case} | {key[0]} | {key[1]} | {level} | {row['boxes']} | {row['p']} | {fmt(rot, 6)} | "
                             f"{fmt(off, 6)} | {fmt(on, 6)} | {fmt(ratio(on, off), 3)} | {fmt(against, 3)}{flag} |")

            def evaluate(setting):
                return median([p[key][1] for p in runs.get((case, setting), []) if key in p])
            rotation_levels = sum(v for v in (level_seconds("rotation", lv) for lv in levels) if v is not None)
            best = None
            if evaluate("rotation") is not None:
                best = evaluate("rotation") - rotation_levels + best_levels
            off, on = evaluate("auto-off"), evaluate("auto-auto")
            evaluation.append(f"| {case} | {key[0]} | {key[1]} | {fmt(off)} | {fmt(on)} | {fmt(ratio(on, off), 3)} | "
                              f"{fmt(best)} | {fmt(ratio(on, best), 3)} |")
    return lines + [""] + evaluation


def diagonal(out):
    sides = {}  # (case, side) -> [rows by level]
    for path in sorted((out / "diagonal").glob("*.md")):
        m = re.match(r"(w1-\d+-[0-9e.-]+)-([AB])-\d+$", path.stem)
        if not m:
            continue
        t = common.find_table(common.tables(path), heading="Diagonal M2L")
        sides.setdefault((m.group(1), m.group(2)), []).append({int(r["level"]): r for r in (t.rows if t else [])
                                                                if r["level"].isdigit()})
    columns = ("S → F thread-s", "pairs thread-s", "F → R thread-s", "M2L s")
    lines = ["| case | level | p | " + " | ".join(f"{c} A | {c} B | B ÷ A" for c in columns) + " |",
             "| --- | ---: | ---: | " + " | ".join("---: | ---: | ---:" for _ in columns) + " |"]
    for case in sorted({c for c, _ in sides}):
        levels = sorted({lv for parsed in sides.get((case, "B"), []) for lv in parsed})
        for level in levels:
            p = next(parsed[level]["p"] for parsed in sides[(case, "B")] if level in parsed)
            cells = []
            for column in columns:
                a, b = (median([common.number(parsed[level][column]) for parsed in sides.get((case, s), [])
                                if level in parsed]) for s in ("A", "B"))
                cells.append(f"{fmt(a)} | {fmt(b)} | {fmt(ratio(b, a), 3)}")
            lines.append(f"| {case} | {level} | {p} | " + " | ".join(cells) + " |")
    return lines


KIND_TABLE = "kind, ms (median per rank; `KindTiming::Synchronous`)"


def kinds_of(path):
    """({kind: max ms}, evaluation ms) of a `scaling --kinds` output."""
    text = Path(path).read_text(errors="replace")
    t = common.find_table(common.tables_text(text), first=KIND_TABLE)
    kinds = {r[KIND_TABLE]: common.number(r["max"]) for r in (t.rows if t else [])}
    m = re.search(r"Evaluation wall time \([^)]*\): ([0-9.]+) ms", text)
    return kinds, float(m.group(1)) if m else None


def kinds(out):
    sides = {}
    for path in sorted((out / "kinds").glob("*.md")):
        m = re.match(r"p(\d+)-([AB])-\d+$", path.stem)
        if m:
            sides.setdefault((int(m.group(1)), m.group(2)), []).append(kinds_of(path))
    names = ("P2M", "L2P", "P2P", "M2L")
    lines = ["| p | " + " | ".join(f"{k} A | {k} B | B ÷ A" for k in names)
             + " | evaluation A ms | evaluation B ms | B ÷ A | P2M + L2P share A | share B |",
             "| ---: | " + " | ".join("---: | ---: | ---:" for _ in names) + " | ---: | ---: | ---: | ---: | ---: |"]
    for p in sorted({p for p, _ in sides}):
        cells, per_side = [], {}
        for side in ("A", "B"):
            runs = sides.get((p, side), [])
            per_side[side] = ({k: median([r[0].get(k) for r in runs]) for k in names}, median([r[1] for r in runs]))
        for k in names:
            a, b = per_side["A"][0][k], per_side["B"][0][k]
            cells.append(f"{fmt(a, 3)} | {fmt(b, 3)} | {fmt(ratio(b, a), 3)}")
        ea, eb = per_side["A"][1], per_side["B"][1]
        share = {s: ratio((per_side[s][0]["P2M"] or 0) + (per_side[s][0]["L2P"] or 0), per_side[s][1]) for s in "AB"}
        lines.append(f"| {p} | " + " | ".join(cells) + f" | {fmt(ea, 1)} | {fmt(eb, 1)} | {fmt(ratio(eb, ea), 3)} | "
                     f"{fmt(share['A'], 3)} | {fmt(share['B'], 3)} |")
    return lines


def d9(out):
    script = Path(__file__).resolve().parent / "group-a-tables.py"
    result = subprocess.run([sys.executable, str(script), str(out / "d9"), "main", "branch"],
                            capture_output=True, text=True)
    return result.stdout.rstrip("\n").split("\n") + ([result.stderr.rstrip()] if result.returncode else [])


def selftest():
    assert evaluate_seconds("evaluate 0.0443 s (of 2; first 0.0468 s)") == 0.0443
    assert evaluate_seconds("batched") is None
    assert fmt(None) == "–" and fmt(1.23456, 2) == "1.23"
    assert ratio(2.0, 0) is None and ratio(3.0, 2.0) == 1.5
    text = ("Evaluation wall time (median over evaluations of the max over ranks of the total): 17.761 ms\n\n"
            f"| {KIND_TABLE} | max | min | mean | max / mean |\n| --- | --- | --- | --- | --- |\n"
            "| P2M | 0.619 | 0.619 | 0.619 | 1.000 |\n")
    t = common.find_table(common.tables_text(text), first=KIND_TABLE)
    assert t and common.number(t.rows[0]["max"]) == 0.619, t
    print("selftest ok")


def main():
    if sys.argv[1:] == ["selftest"]:
        selftest()
        return
    stage, out = sys.argv[1], Path(sys.argv[2])
    print("\n".join({"rows": rows, "diagonal": diagonal, "kinds": kinds, "d9": d9}[stage](out)))


if __name__ == "__main__":
    main()
