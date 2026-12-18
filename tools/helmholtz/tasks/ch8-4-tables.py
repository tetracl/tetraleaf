#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch8-4-tables.py: the tables of Helmholtz CH8.4's report (docs/helmholtz/tasks/CH8.4.md) from
the outputs of `tools/helmholtz/tasks/ch8-4-runs.sh`.

    python3 tools/helmholtz/tasks/ch8-4-tables.py <out-dir> [smoke]

Reads every `<setting>.<pass>.md` of <out-dir> (`smoke-<setting>.md` with `smoke`) and prints:
- "Parts": per setting and kD (the first pass: the counts are deterministic) the diagonal form's and the RCR
  tables' parts built and reused summed over the ranks and levels (the tables "M2L tables by level", family
  `diagonal`, and "RCR tables by level", columns "built Σ", "reused Σ") and their thread-seconds summed over the
  ranks ("thread-s Σ");
- "Times": per setting and kD the build's "diagonal tables" and "RCR tables" seconds (table "Build", the slowest
  rank's) and their sum, the build's and the evaluation's seconds: the median over the passes and the spread
  (max − min), with the number of passes;
- the reading fixed in the plan: per kD after the first, node-store-b's median of the two parts' sum against
  node-store-a's, and whether it is below by more than the larger spread; and per kD whether every run of every
  setting gives one checksum. Exits 1 if the checksums differ or a launch has no row.
Python 3.9 standard library only; on `tools/helmholtz/common.py` (CHA.10a).
"""

import statistics
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

SETTINGS = ["rank-store", "rank-cold", "node-store-a", "node-store-b", "node-cold"]


def parts(path):
    """Per kD and family (`diagonal`, `RCR`) the summed (built Σ, reused Σ, thread-s Σ) over the levels."""
    found = defaultdict(lambda: [0, 0, 0.0])
    tables = common.tables(path)
    rcr = common.find_table(tables, heading="RCR tables by level", first="Workload")
    m2l = common.find_table(tables, heading="M2L tables by level", first="Workload")
    for family, table in (("RCR", rcr), ("diagonal", m2l)):
        for row in table.rows if table else []:
            if family == "diagonal" and row.get("family") != "diagonal":
                continue
            total = found[(row["kD"], family)]
            total[0] += int(row["built Σ"])
            total[1] += int(row["reused Σ"])
            total[2] += common.number(row["thread-s Σ"], 0.0)
    return found


def spread(values):
    return max(values) - min(values) if values else 0.0


def launches(out, smoke):
    """(setting, pass, path) of every launch."""
    found = []
    for path in sorted(Path(out).glob("*.md")):
        stem = path.stem
        if smoke:
            if stem.startswith("smoke-"):
                found.append((stem[len("smoke-"):], 1, path))
        elif not stem.startswith("smoke-") and "." in stem:
            setting, number = stem.rsplit(".", 1)
            found.append((setting, int(number), path))
    return found


def main(out, smoke):
    ok = True
    counts = {}
    times = defaultdict(list)
    sums = defaultdict(set)
    kds = set()
    for setting, number, path in launches(out, smoke):
        rows = common.accuracy_rows(path)
        build = {r["kD"]: r for r in common.build_rows(path)}
        if not rows:
            print(f"- {path.name}: no row (a failed launch?)")
            ok = False
            continue
        found = parts(path)
        for r in rows:
            kd = r["kD"]
            kds.add(kd)
            sums[kd].add(r["checksum"])
            b = build.get(kd, {})
            diagonal = common.number(b.get("diagonal tables s"), 0.0)
            rcr = common.number(b.get("RCR tables s"), 0.0)
            times[(setting, kd)].append(
                (diagonal, rcr, diagonal + rcr, common.number(r["build s"]), common.number(r["evaluate s"]))
            )
            if number == 1:
                counts[(setting, kd)] = (found[(kd, "diagonal")], found[(kd, "RCR")])
    order = sorted(kds, key=float)
    print("## Parts (the first pass; summed over the ranks and levels)")
    print()
    print(
        "| setting | kD | diagonal built Σ | diagonal reused Σ | diagonal thread-s Σ | RCR built Σ | RCR reused Σ "
        "| RCR thread-s Σ |"
    )
    print("| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for setting in SETTINGS:
        for kd in order:
            if (setting, kd) not in counts:
                continue
            d, r = counts[(setting, kd)]
            print(f"| {setting} | {kd} | {d[0]} | {d[1]} | {d[2]:.3f} | {r[0]} | {r[1]} | {r[2]:.3f} |")
    print()
    print("## Times (median over the passes, spread max − min; the slowest rank's)")
    print()
    print(
        "| setting | kD | diagonal tables s | RCR tables s | both s (spread) | build s | evaluate s (spread) "
        "| passes |"
    )
    print("| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    medians = {}
    for setting in SETTINGS:
        for kd in order:
            v = times.get((setting, kd))
            if not v:
                continue
            col = list(zip(*v))
            med = [statistics.median(c) for c in col]
            medians[(setting, kd)] = (med[2], spread(col[2]))
            print(
                f"| {setting} | {kd} | {med[0]:.3f} | {med[1]:.3f} | {med[2]:.3f} ({spread(col[2]):.3f}) "
                f"| {med[3]:.2f} | {med[4]:.2f} ({spread(col[4]):.2f}) | {len(v)} |"
            )
    print()
    adopt = False
    for kd in order[1:]:
        a, b = medians.get(("node-store-a", kd)), medians.get(("node-store-b", kd))
        if a and b:
            margin = max(a[1], b[1])
            below = a[0] - b[0] > margin
            adopt |= below
            print(
                f"- kD {kd}: node-store-b {b[0]:.3f} s against node-store-a {a[0]:.3f} s (B − A {b[0] - a[0]:+.3f} s, "
                f"larger spread {margin:.3f} s): {'below by more than the spread' if below else 'not below by more than the spread'}"
            )
    for kd in order:
        same = len(sums[kd]) == 1
        ok &= same
        print(f"- kD {kd}: checksums {'agree' if same else 'DIFFER: ' + ', '.join(sorted(sums[kd]))}")
    print(f"- the plan's reading: {'adopt the assignment' if adopt else 'not worth one'} (checksums {'agree' if ok else 'differ'})")
    return 0 if ok else 1


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print(__doc__, file=sys.stderr)
        sys.exit(2)
    sys.exit(main(sys.argv[1], len(sys.argv) > 2 and sys.argv[2] == "smoke"))
