#!/usr/bin/env python3
"""tools/helmholtz/tasks/group-a-tables.py: the tables of Helmholtz group A's anchor (CHA.6d; docs/helmholtz/tasks/group-a.md)
from tools/helmholtz/tasks/group-a-anchor.sh's reports.

    python3 tools/helmholtz/tasks/group-a-tables.py <out-dir> [A-name B-name]
    python3 tools/helmholtz/tasks/group-a-tables.py selftest

Each report `<run>-<side>-<part>[-r].md` is one run of tetraleaf-bench (nd-fmm-bench at the anchor; the same tables).
A repeated run (`-r`, the gate's repeat of a contended one) replaces its first, which is listed. Two tables:
- "Untimed" (`## Summary`, `median (ms)`, kind timings off): per (backend, precision, p, part) both sides' strategy, five
  run medians each, A's spread (max - min), the difference of the medians, and whether the ranges overlap ("apart" with
  the slower side named; review 2026-12-08, B31); the error columns equal over the ten runs or not.
- "Kinds timed" (`## Per operator kind`, a second build with kind timings `sync`): per row the medians over the runs of
  load, output, other and the evaluation, each side: the split that B42's "other" names.
The anchor is a record, not D9's pass or fail (the plan's decision rule): no verdict column. Python 3.9 standard
library only; on tools/helmholtz/common.py.
"""

import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402


def collect(out):
    """{key: {"A": {run: row}, "B": {...}}} for the summary and the kinds, and the replaced runs."""
    summary, kinds, replaced = {}, {}, []
    paths = sorted(out.glob("*-*-*.md"))
    repeats = {p.name.replace("-r.md", ".md") for p in paths if p.name.endswith("-r.md")}
    for path in paths:
        if path.name in repeats:
            replaced.append(path.name)
            continue
        stem = path.stem[:-2] if path.stem.endswith("-r") else path.stem
        run, side, part = stem.split("-", 2)
        if not run.isdigit() or side not in ("A", "B"):
            continue
        found = common.tables(path)
        for heading, first, store in (("Summary", "backend", summary), ("Per operator kind", "backend", kinds)):
            table = common.find_table(found, heading=heading, first=first)
            for row in table.rows if table else []:
                key = (row["backend"], row["precision"], int(row["p"]), part)
                store.setdefault(key, {"A": {}, "B": {}})[side][int(run)] = row
    return summary, kinds, replaced


def values(rows, column):
    """The column's numbers in run order (rows without one left out)."""
    found = [common.number(rows[r][column]) for r in sorted(rows)]
    return [v for v in found if v is not None]


def fmt(xs):
    return ", ".join(f"{x:.2f}" for x in xs)


def untimed(summary, names):
    lines = [
        f"| backend | precision | p | part | strategy {names[0]} | strategy {names[1]} | {names[0]} (ms) | "
        f"{names[1]} (ms) | spread {names[0]} (ms) | Δ median | ranges | errors equal |",
        "| --- | --- | ---: | --- | --- | --- | --- | --- | ---: | ---: | --- | --- |",
    ]
    for key in sorted(summary):
        a_rows, b_rows = summary[key]["A"], summary[key]["B"]
        a, b = values(a_rows, "median (ms)"), values(b_rows, "median (ms)")
        strategies = [
            "/".join(sorted({r["strategy"] for r in rows.values()})) or "–" for rows in (a_rows, b_rows)
        ]
        head = f"| {key[0]} | {key[1]} | {key[2]} | {key[3]} | {strategies[0]} | {strategies[1]}"
        if not a or not b:
            lines.append(f"{head} | {fmt(a)} | {fmt(b)} | | | missing | |")
            continue
        spread = max(a) - min(a)
        delta = statistics.median(b) - statistics.median(a)
        ranges = (
            f"apart, {names[1]} slower"
            if min(b) > max(a)
            else f"apart, {names[1]} faster"
            if max(b) < min(a)
            else "overlap"
        )
        errors = {(r["error φ"], r["error ∇φ"]) for r in list(a_rows.values()) + list(b_rows.values())}
        lines.append(
            f"{head} | {fmt(a)} | {fmt(b)} | {spread:.2f} | {delta:+.2f} ({delta / statistics.median(a):+.1%}) | "
            f"{ranges} | {'yes' if len(errors) == 1 else 'no'} |"
        )
    return lines


def timed(kinds, names):
    columns = ("load", "output", "other", "evaluation")
    header = " | ".join(f"{c} {n}" for c in columns for n in names)
    lines = [
        f"| backend | precision | p | part | {header} |",
        "| --- | --- | ---: | --- |" + " ---: |" * (2 * len(columns)),
    ]
    for key in sorted(kinds):
        cells = []
        for c in columns:
            for side in "AB":
                xs = values(kinds[key][side], c)
                cells.append(f"{statistics.median(xs):.2f}" if xs else "–")
        lines.append(f"| {key[0]} | {key[1]} | {key[2]} | {key[3]} | " + " | ".join(cells) + " |")
    return lines


def report(out, names=("anchor", "branch")):
    summary, kinds, replaced = collect(Path(out))
    lines = ["### Untimed (the summary's median of 10 evaluations)", ""] + untimed(summary, names)
    lines += ["", "### Kinds timed (`sync`: medians over the runs of the kind table's means)", ""]
    lines += timed(kinds, names)
    lines += [f"- replaced by its repeat: {name}" for name in replaced]
    return lines, bool(summary)


SAMPLE = """## Summary

| backend | precision | N | p | strategy | build (s) | min (ms) | median (ms) | mean (ms) | max (ms) | std (ms) | error φ | error ∇φ | bit-identical |
| --- | --- | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| cuda | f64 | 1000000 | 8 | {strategy} | 1.0 | 1.0 | {median} | 1.0 | 1.0 | 0.1 | 1e-7 | 2e-6 | yes |

## Per operator kind

| backend | precision | N | p | P2M | M2M | M2L | L2L | P2L | M2P | L2P | P2P | load | output | other | sum | evaluation | sum / mean |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| cuda | f64 | 1000000 | 8 | 1 | 1 | 1 | 1 | 0 | 0 | 1 | 1 | 1.25 | 3.31 | {other} | 9 | {median} | 1.0 |
"""


def selftest():
    import tempfile

    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp)
        for run, side in enumerate("ABBAABBAAB", 1):
            median = 26.0 + run * 0.1 if side == "A" else 55.0 + run * 0.1
            other = 0.03 if side == "A" else 31.0
            strategy = "Dense"
            (out / f"{run}-{side}-point.md").write_text(SAMPLE.format(strategy=strategy, median=median, other=other))
        # Run 3 contended and repeated: the repeat counts.
        (out / "3-B-point-r.md").write_text(SAMPLE.format(strategy="Dense", median=54.0, other=30.0))
        lines, ok = report(out, ("04850724", "8a225ef0"))
        text = "\n".join(lines)
        assert ok, text
        row = next(line for line in lines if line.startswith("| cuda | f64 | 8 | point | Dense"))
        assert "26.10, 26.40, 26.50, 26.80, 26.90" in row, row
        assert "55.20, 54.00, 55.60, 55.70, 56.00" in row, row
        assert "apart, 8a225ef0 slower" in row, row
        assert "| 0.03 | 31.00 |" in text, text
        assert "- replaced by its repeat: 3-B-point.md" in text, text
    print("selftest passed")


def main():
    if sys.argv[1:] == ["selftest"]:
        selftest()
        return
    names = tuple(sys.argv[2:4]) if len(sys.argv) >= 4 else ("anchor", "branch")
    lines, ok = report(sys.argv[1], names)
    print("\n".join(lines))
    if not ok:
        print("no rows", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
