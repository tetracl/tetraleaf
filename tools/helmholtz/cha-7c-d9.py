#!/usr/bin/env python3
"""tools/helmholtz/cha-7c-d9.py: D9's table of Helmholtz CHA.7c from tools/helmholtz/cha-7c-d9.sh's
reports (docs/helmholtz/tasks/CHA.7c.md, "Machine runs").

    python3 tools/helmholtz/cha-7c-d9.py <out-dir>

Per row (precision, p, strategy, part): the five run medians of each side (the summary table's
`median (ms)`), main's spread (max - min of its five), the difference of the medians of medians,
within noise (the branch slower by at most the spread; "faster beyond" if faster by more), and
whether the error columns (`error φ`, `error ∇φ`) are the same in all ten runs. Exits 1 if a row
has fewer than five runs a side. Python 3.9 standard library only; on tools/helmholtz/common.py.
"""

import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common  # noqa: E402


def main():
    out = Path(sys.argv[1])
    rows = {}
    for path in sorted(out.glob("*-*-*.md")):
        run, side, part = path.stem.split("-", 2)
        summary = common.find_table(common.tables(path), first="backend")
        if summary is None:
            continue
        for row in summary.rows:
            if row["backend"] != "host":
                continue
            key = (row["precision"], int(row["p"]), row["strategy"], part)
            rows.setdefault(key, {"A": [], "B": []})[side].append(
                (int(run), float(row["median (ms)"]), row["error φ"], row["error ∇φ"])
            )
    print(
        "| precision | p | strategy | part | main medians (ms) | branch medians (ms) | spread (ms) "
        "| Δ median of medians | within noise | errors equal |"
    )
    print("| --- | ---: | --- | --- | --- | --- | ---: | ---: | --- | --- |")
    short = False
    for key in sorted(rows):
        a = [m for _, m, _, _ in sorted(rows[key]["A"])]
        b = [m for _, m, _, _ in sorted(rows[key]["B"])]
        short |= len(a) < 5 or len(b) < 5
        errors = {(p, g) for _, _, p, g in rows[key]["A"] + rows[key]["B"]}
        spread = max(a) - min(a)
        delta = statistics.median(b) - statistics.median(a)
        verdict = "faster beyond" if -delta > spread else "yes" if delta <= spread else "**no**"
        print(
            f"| {key[0]} | {key[1]} | {key[2]} | {key[3]} | {', '.join(f'{x:.2f}' for x in a)} | "
            f"{', '.join(f'{x:.2f}' for x in b)} | {spread:.2f} | {delta:+.2f} "
            f"({delta / statistics.median(a):+.1%}) | {verdict} | "
            f"{'yes' if len(errors) == 1 else '**no**'} |"
        )
    if short:
        print("fewer than five runs a side in some row", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
