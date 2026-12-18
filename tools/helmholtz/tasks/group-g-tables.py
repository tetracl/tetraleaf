#!/usr/bin/env python3
"""tools/helmholtz/tasks/group-g-tables.py: the report's tables of Helmholtz group G from the launches of
tools/helmholtz/tasks/group-g-runs.sh (docs/helmholtz/tasks/group-g.md).

    group-g-tables.py map   <dir>               CHA.14: Octree::new and the neighbour map's first build, per launch
    group-g-tables.py build <dir> [names…]      CH4.0k: W1 at kD = 500's build by part, median over the rounds,
                                                per tree (t1, t2, … in TREES' order, named by `names`), ε and split,
                                                "÷ one core" against the same tree's 1 x 1 build
    group-g-tables.py d9build <dir>             D9's build column (tetraleaf-bench's "build (s)" per row, from
                                                tools/helmholtz/tasks/cha-7c-d9.sh's reports <run>-<A|B>-<part>.md):
                                                A's and B's medians over the five runs a side, A's spread (max -
                                                min), and D9's reading (B slower than A by more than A's spread
                                                fails); the evaluation's D9 is cha-7c-d9.py's
    group-g-tables.py empty <dir>               CH4.0g: scaling's evaluation (wall_ms) and build (build_ms) with the
                                                empty-box rule off and on, medians over the rounds, the spread
                                                (max - min) of each, and the entries left out

Times are medians over the launches of the rounds a, b, c (three launches each, decision 4 and 2 of the plan);
a checksum that differs between the launches of one row is printed as "CHECKSUM DIFFERS".
"""

import re
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

PARTS = ["domain", "octree", "routes", "counts", "plan", "shapes", "operator", "replan", "evaluator", "cut", "pool"]


def table_map(out: Path):
    print("| launch | N | distribution | ranks | run | held keys (max) | new (s) | map (s) | map / new | map MB (max) | map MB (sum) |")
    print("| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for path in sorted(out.glob("map-*.md")):
        t = common.find_table(common.tables(path))
        for r in t.rows if t else []:
            print(f"| {path.stem} | {r['N']} | {r['distribution']} | {r['ranks']} | {r['run']} | "
                  f"{r['held keys (max)']} | {r['new (s)']} | {r['map (s)']} | {r['map / new']} | "
                  f"{r['map MB (max)']} | {r['map MB (sum)']} |")


def table_build(out: Path, names):
    runs = {}
    pattern = re.compile(r"build-t(\d+)-(1e-\d)-(\d+x\d+)-([abc])\.md$")
    for path in sorted(out.glob("build-*.md")):
        m = pattern.search(path.name)
        if not m:
            continue
        tree, eps, split, _ = m.groups()
        rows = common.build_rows(path)
        if rows:
            runs.setdefault((int(tree), eps, split), []).append(rows[0])
    print("| tree | ε | split | launches | build s (median) | ÷ one core | " + " | ".join(f"{p} s" for p in PARTS) + " | checksum |")
    print("| --- | --- | --- | ---: | ---: | ---: | " + "---: | " * len(PARTS) + "--- |")
    for (tree, eps, split), rows in sorted(runs.items(), key=lambda kv: (kv[0][0], kv[0][1], int(kv[0][2].split("x")[0]) * 100 + int(kv[0][2].split("x")[1]))):
        build = statistics.median(common.number(r["build s"]) for r in rows)
        one = runs.get((tree, eps, "1x1"))
        ratio = build / statistics.median(common.number(r["build s"]) for r in one) if one else float("nan")
        parts = [statistics.median(common.number(r.get(f"{p} s"), 0.0) for r in rows) for p in PARTS]
        sums = {r["checksum"] for r in rows}
        name = names[tree - 1] if tree - 1 < len(names) else f"t{tree}"
        print(f"| {name} | {eps} | {split} | {len(rows)} | {build:.3f} | {ratio:.2f} | "
              + " | ".join(f"{v:.3f}" for v in parts)
              + f" | {'same' if len(sums) == 1 else 'CHECKSUM DIFFERS'} |")


def summary(path: Path):
    for line in path.read_text().splitlines():
        if line.startswith("summary: "):
            return dict(kv.split("=", 1) for kv in line[len("summary: "):].split() if "=" in kv)
    return None


def table_empty(out: Path):
    runs = {}
    pattern = re.compile(r"empty-(\w+)-p(\d+)-(off|on)-([abc])\.md$")
    for path in sorted(out.glob("empty-*.md")):
        m = pattern.search(path.name)
        s = summary(path) if m else None
        if s:
            runs.setdefault((m[1], int(m[2]), m[3]), []).append(s)
    print("| distribution | p | eval off ms (spread) | eval on ms (spread) | on ÷ off | build off ms | build on ms | "
          "build on ÷ off | left out V, W, X, M2M |")
    print("| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |")
    for (dist, p) in sorted({(d, p) for d, p, _ in runs}):
        off, on = runs.get((dist, p, "off"), []), runs.get((dist, p, "on"), [])
        if not off or not on:
            continue
        ev = [[float(s["wall_ms"]) for s in x] for x in (off, on)]
        bd = [[float(s["build_ms"]) for s in x] for x in (off, on)]
        med = [statistics.median(v) for v in ev]
        bmed = [statistics.median(v) for v in bd]
        print(f"| {dist} | {p} | {med[0]:.1f} ({max(ev[0]) - min(ev[0]):.1f}) | {med[1]:.1f} ({max(ev[1]) - min(ev[1]):.1f}) | "
              f"{med[1] / med[0]:.3f} | {bmed[0]:.1f} | {bmed[1]:.1f} | {bmed[1] / bmed[0]:.3f} | "
              f"{on[0].get('empty_left_out', '–')} |")


def table_d9build(out: Path):
    values = {}
    pattern = re.compile(r"(\d+)-([AB])-(\w+)\.md$")
    for path in sorted(out.glob("*-*-*.md")):
        m = pattern.search(path.name)
        if not m:
            continue
        t = common.find_table(common.tables(path), heading="Summary")
        for r in t.rows if t else []:
            key = (m[3], r["precision"], r["p"], r["strategy"])
            values.setdefault(key, {}).setdefault(m[2], []).append(common.number(r["build (s)"]))
    print("| part | precision | p | strategy | A median s | A spread s | B median s | B − A s | D9 |")
    print("| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | --- |")
    for key in sorted(values):
        a, b = values[key].get("A", []), values[key].get("B", [])
        if not a or not b:
            continue
        ma, mb, spread = statistics.median(a), statistics.median(b), max(a) - min(a)
        verdict = "passes" if mb - ma <= spread else "FAILS"
        print(f"| {key[0]} | {key[1]} | {key[2]} | {key[3]} | {ma:.3f} | {spread:.3f} | {mb:.3f} | {mb - ma:+.3f} | {verdict} |")


def main(argv):
    if len(argv) < 3:
        sys.exit(__doc__)
    out = Path(argv[2])
    {"map": lambda: table_map(out), "build": lambda: table_build(out, argv[3:]),
     "empty": lambda: table_empty(out), "d9build": lambda: table_d9build(out)}[argv[1]]()


if __name__ == "__main__":
    main(sys.argv)
