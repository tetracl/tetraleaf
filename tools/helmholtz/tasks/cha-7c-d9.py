#!/usr/bin/env python3
"""tools/helmholtz/tasks/cha-7c-d9.py: D9's tables of Helmholtz CHA.7c from tools/helmholtz/tasks/cha-7c-d9.sh's
reports (docs/helmholtz/tasks/CHA.7c.md, "Machine runs").

    python3 tools/helmholtz/tasks/cha-7c-d9.py <out-dir>

tetraleaf-bench times its summary on a build with the kinds untimed (`KindTiming::Off`) and, unless
`--kinds off`, its kind table on a second build with the kinds timed (`sync`; tetraleaf-bench
`measure.rs`). So two tables:
- "Untimed" (`## Summary`, `median (ms)`): Laplace's default call path, every part;
- "Kinds timed" (`## Per operator kind`, `evaluation`, the mean ms of the timed build's
  evaluations): the per-kind timer's path, the parts run with `--kinds sync`.
Per row (precision, p, strategy or part): the five run values of each side, main's spread (max -
min of its five), the difference of the medians, within noise (the branch slower by at most the
spread; "faster beyond" if faster by more), whether the two sides' ranges overlap ("apart" with the
side that is slower when every run of one side is slower than every run of the other; review
2026-12-08, B31, added at Helmholtz CHA.6a), and for the summary whether the error columns (`error
φ`, `error ∇φ`) are the same in all ten runs. A refused or failed combination (no number) is listed
as such. Exits 1 if there is no row, or a row has fewer than five values a side. Python 3.9 standard
library only; on tools/helmholtz/common.py.
"""

import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

HEADER = (
    "| precision | p | {what} | main (ms) | branch (ms) | spread (ms) | Δ median | within noise "
    "| ranges | errors equal |"
)
RULE = "| --- | ---: | --- | --- | --- | ---: | ---: | --- | --- | --- |"


def collect(out):
    """Per table, {key: {"A": [(run, value, errors)], "B": [...]}}, and the rows without a
    number."""
    summary, kinds, refused = {}, {}, []
    for path in sorted(out.glob("*-*-*.md")):
        run, side, part = path.stem.split("-", 2)
        found = common.tables(path)
        table = common.find_table(found, heading="Summary", first="backend")
        for row in table.rows if table else []:
            if row["backend"] != "host":
                continue
            key = (row["precision"], int(row["p"]), f"{row['strategy']} ({part})")
            value = common.number(row["median (ms)"])
            if value is None:
                refused.append(f"{path.name}: {key}")
                continue
            errors = (row["error φ"], row["error ∇φ"])
            summary.setdefault(key, {"A": [], "B": []})[side].append((int(run), value, errors))
        table = common.find_table(found, heading="Per operator kind", first="backend")
        # `--kinds off` (the part `off`) times no kinds: its kind table has no number.
        for row in table.rows if table and part != "off" else []:
            if row["backend"] != "host":
                continue
            key = (row["precision"], int(row["p"]), part)
            value = common.number(row["evaluation"])
            if value is None:
                refused.append(f"{path.name}: kinds {key}")
                continue
            kinds.setdefault(key, {"A": [], "B": []})[side].append((int(run), value, None))
    return summary, kinds, refused


def table(rows, what):
    """Prints one D9 table; returns whether a row has fewer than five values a side."""
    print(HEADER.format(what=what))
    print(RULE)
    short = False
    for key in sorted(rows):
        a = [v for _, v, _ in sorted(rows[key]["A"])]
        b = [v for _, v, _ in sorted(rows[key]["B"])]
        short |= len(a) < 5 or len(b) < 5
        if not a or not b:
            print(f"| {key[0]} | {key[1]} | {key[2]} | {a} | {b} | | | missing | | |")
            continue
        errors = {e for _, _, e in rows[key]["A"] + rows[key]["B"]}
        spread = max(a) - min(a)
        delta = statistics.median(b) - statistics.median(a)
        verdict = "faster beyond" if -delta > spread else "yes" if delta <= spread else "**no**"
        ranges = (
            "apart, branch slower"
            if min(b) > max(a)
            else "apart, branch faster"
            if max(b) < min(a)
            else "overlap"
        )
        equal = "–" if errors == {None} else "yes" if len(errors) == 1 else "**no**"
        print(
            f"| {key[0]} | {key[1]} | {key[2]} | {', '.join(f'{x:.2f}' for x in a)} | "
            f"{', '.join(f'{x:.2f}' for x in b)} | {spread:.2f} | {delta:+.2f} "
            f"({delta / statistics.median(a):+.1%}) | {verdict} | {ranges} | {equal} |"
        )
    return short


def main():
    summary, kinds, refused = collect(Path(sys.argv[1]))
    print("### Untimed (the summary's median of 10 evaluations)\n")
    short = table(summary, "strategy (part)")
    print("\n### Kinds timed (`sync`: the kind table's mean evaluation)\n")
    short |= table(kinds, "part")
    for line in refused:
        print(f"- no number: {line}")
    if not summary or not kinds:
        print("no rows", file=sys.stderr)
        sys.exit(1)
    if short:
        print("fewer than five runs a side in some row", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
