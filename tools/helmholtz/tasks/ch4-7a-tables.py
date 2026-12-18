#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch4-7a-tables.py: the tables of Helmholtz CH4.7a's report from the outputs of
tools/helmholtz/ch4-7a-runs.sh (docs/helmholtz/tasks/CH4.7a.md, "Machine runs").

    python3 tools/helmholtz/tasks/ch4-7a-tables.py parts <stage-dir>…     the build by part, per case
    python3 tools/helmholtz/tasks/ch4-7a-tables.py ab <ab-dir>…           main (base) against the branch (after)
    python3 tools/helmholtz/tasks/ch4-7a-tables.py threads <threads-dir>… the times per thread count, G's reading
    python3 tools/helmholtz/tasks/ch4-7a-tables.py cap <cap-dir>…         the cap against no cap, one binary ("base" off)
    python3 tools/helmholtz/tasks/ch4-7a-tables.py large <large-dir>…     the cap on CH4.5's large cases
    python3 tools/helmholtz/tasks/ch4-7a-tables.py selftest

Every launch is one `helmholtz_accuracy` output (`<case>-<ε>-<split>-<tag>.md`); its "Build" table's
one row gives the build, its parts, the evaluation, the checksum and (on the branch) the pool's
threads. A time is the median over a setting's launches (three per setting), the slowest rank's
each; "spread" is (largest − smallest) / median. Nothing here is asserted but equal checksums where
the outputs must be the same bits (`ab`, `large`, `threads`).

G's reading (`threads`, stated in the plan before the runs): for G in {256, 512, 1024, 2048}, each
case's thread count by the rule, t = min(T, ⌈n / G⌉) with T the split's threads and n the most
points one rank passes (2 ⌈N / ranks⌉: sources and targets coincide), and its time, build plus one
evaluation, interpolated in log₂ t between the measured counts (1, 2, 4, 8, 16, T) where t was not
measured; the ratio to the case's best measured count; per machine class the geometric mean of the
ratios. The smallest mean wins; a tie within 2 % goes to the larger G.
"""

import math
import re
import statistics
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

GRID = [256, 512, 1024, 2048]
TIE = 0.02
_NAME = re.compile(r"^(?P<case>.+?)-(?P<eps>\d+e-\d+)-(?P<split>\d+x\d+)-(?P<tag>.+)\.md$")


def launch(path):
    """(case, ε, split, tag, row) of one output, row the "Build" table's one row; None where the
    launch failed or printed no row."""
    m = _NAME.match(Path(path).name)
    if not m:
        return None
    rows = common.build_rows(path)
    if not rows:
        return None
    return m["case"], m["eps"], m["split"], m["tag"], rows[0], path


def value(row, key):
    return common.number(row.get(key))


def total(row):
    return value(row, "build s") + value(row, "evaluate s")


def median(values):
    return statistics.median(values) if values else float("nan")


def spread(values):
    m = median(values)
    return (max(values) - min(values)) / m if values and m > 0 else float("nan")


def outputs(dirs):
    found = []
    for d in dirs:
        for path in sorted(Path(d).glob("*.md")):
            got = launch(path)
            if got:
                found.append(got)
    return found


def setting(tag):
    """A launch's setting: its tag less the launch's count (`base-1`, `t8-r2`, `on`)."""
    return re.sub(r"-(\d+|r\d+)$", "", tag)


PARTS = ["settings s", "pool s", "octree s", "counts s", "plan s", "operator s", "RCR tables s",
         "matrices s", "plane-wave tables s", "diagonal tables s", "scratch s", "replan s",
         "evaluator s"]


def parts(dirs):
    groups = defaultdict(list)
    for case, eps, split, tag, row, _ in outputs(dirs):
        groups[(case, eps, split, setting(tag))].append(row)
    header = ["case", "ε", "split", "setting", "launches", "build s", *PARTS, "evaluate s", "pool threads"]
    print("| " + " | ".join(header) + " |")
    print("| --- | --- | --- | --- |" + " ---: |" * (len(header) - 4))
    for (case, eps, split, tag), rows in sorted(groups.items()):
        cells = [case, eps, split, tag, str(len(rows))]
        for key in ["build s", *PARTS, "evaluate s"]:
            got = [value(r, key) for r in rows if value(r, key) is not None]
            cells.append(f"{median(got):.4f}" if got else "–")
        cells.append(rows[0].get("pool threads", "–"))
        print("| " + " | ".join(cells) + " |")


def checksums_agree(rows):
    return len({r.get("checksum") for r in rows}) == 1


def ab(dirs, names=("base", "after")):
    groups = defaultdict(lambda: defaultdict(list))
    for case, eps, split, tag, row, _ in outputs(dirs):
        groups[(case, eps, split)][setting(tag)].append(row)
    first, second = names
    print("| case | ε | split | base build s | after build s | base evaluate s | after evaluate s | "
          "base sum s | after sum s | after ÷ base | spread base, after | pool threads | checksums |")
    print("| --- | --- | --- |" + " ---: |" * 8 + " --- | --- |")
    ratios = []
    for (case, eps, split), by in sorted(groups.items()):
        base, after = by.get(first, []), by.get(second, [])
        if not base or not after:
            continue
        b, a = [total(r) for r in base], [total(r) for r in after]
        ratio = median(a) / median(b)
        ratios.append(ratio)
        same = "same" if checksums_agree(base + after) else "**differ**"
        print(f"| {case} | {eps} | {split} | {median([value(r, 'build s') for r in base]):.4f} | "
              f"{median([value(r, 'build s') for r in after]):.4f} | "
              f"{median([value(r, 'evaluate s') for r in base]):.4f} | "
              f"{median([value(r, 'evaluate s') for r in after]):.4f} | {median(b):.4f} | "
              f"{median(a):.4f} | {ratio:.2f} | {spread(b):.0%}, {spread(a):.0%} | "
              f"{after[0].get('pool threads', '–')} | {same} |")
    if ratios:
        print(f"\nGeometric mean of after ÷ base: {common.gmean(ratios):.3f} over {len(ratios)} cases.")


def interpolated(times, t):
    """The time at t threads from the measured {count: time}, linear in log₂ t between the nearest
    measured counts (the nearest end outside them)."""
    if t in times:
        return times[t]
    counts = sorted(times)
    below = [c for c in counts if c < t]
    above = [c for c in counts if c > t]
    if not below:
        return times[above[0]]
    if not above:
        return times[below[-1]]
    lo, hi = below[-1], above[0]
    w = (math.log2(t) - math.log2(lo)) / (math.log2(hi) - math.log2(lo))
    return times[lo] + w * (times[hi] - times[lo])


def rule(threads, points, per_thread):
    return max(1, min(threads, -(-points // per_thread)))


def threads(dirs):
    groups = defaultdict(lambda: defaultdict(list))
    meta = {}
    for case, eps, split, tag, row, path in outputs(dirs):
        m = re.match(r"t(\d+)-r\d+$", tag)
        if not m:
            continue
        groups[(case, eps, split)][int(m[1])].append(row)
        meta[(case, eps, split)] = (common.number(row.get("N")), common.machine_class(path))
    print("| case | ε | split | N | n per rank | " + " | ".join(f"t = {c}" for c in (1, 2, 4, 8, 16)) +
          " | t = T | best t | " + " | ".join(f"G = {g}: t, ÷ best" for g in GRID) + " | checksums |")
    print("| --- | --- | --- |" + " ---: |" * (9 + len(GRID)) + " --- |")
    by_class = defaultdict(lambda: defaultdict(list))
    for key, by in sorted(groups.items()):
        case, eps, split = key
        ranks, full = (int(x) for x in split.split("x"))
        n_total, cls = meta[key]
        n = 2 * -(-int(n_total or 0) // ranks) if n_total else 0
        times = {t: median([total(r) for r in rows]) for t, rows in by.items()}
        best_t = min(times, key=times.get)
        cells = [f"{times[c]:.4f}" if c in times else "–" for c in (1, 2, 4, 8, 16)]
        cells.append(f"{times.get(full, float('nan')):.4f}")
        cells.append(str(best_t))
        for g in GRID:
            t = rule(full, n, g)
            r = interpolated(times, t) / times[best_t]
            by_class[cls][g].append(r)
            cells.append(f"{t}, {r:.2f}")
        rows = [r for rs in by.values() for r in rs]
        same = "same" if checksums_agree(rows) else "**differ**"
        print(f"| {case} | {eps} | {split} | {n_total:.0f} | {n} | " + " | ".join(cells) + f" | {same} |")
    print("\n| class | " + " | ".join(f"G = {g}" for g in GRID) + " | chosen |")
    print("| --- |" + " ---: |" * len(GRID) + " --- |")
    for cls, by in sorted(by_class.items()):
        means = {g: common.gmean(by[g]) for g in GRID if by[g]}
        best = min(means.values())
        chosen = max(g for g, m in means.items() if m <= best * (1 + TIE))
        print(f"| {cls} | " + " | ".join(f"{means[g]:.3f}" for g in GRID if g in means) + f" | {chosen} |")


def large(dirs):
    groups = defaultdict(dict)
    for case, eps, split, tag, row, _ in outputs(dirs):
        groups[(case, eps, split)][tag] = row
    print("| case | ε | split | pool threads, cap on | pool threads, off | build s on, off | evaluate s on, off | checksums |")
    print("| --- | --- | --- | --- | --- | --- | --- | --- |")
    for (case, eps, split), by in sorted(groups.items()):
        on, off = by.get("on"), by.get("off")
        if not on or not off:
            continue
        same = "same" if on.get("checksum") == off.get("checksum") else "**differ**"
        print(f"| {case} | {eps} | {split} | {on.get('pool threads', '–')} | {off.get('pool threads', '–')} | "
              f"{value(on, 'build s'):.3f}, {value(off, 'build s'):.3f} | "
              f"{value(on, 'evaluate s'):.3f}, {value(off, 'evaluate s'):.3f} | {same} |")


def selftest():
    assert rule(72, 2552, 1024) == 3 and rule(40, 0, 256) == 1 and rule(10, 10**6, 256) == 10
    times = {1: 4.0, 2: 2.0, 4: 1.0}
    assert interpolated(times, 2) == 2.0 and abs(interpolated(times, 3) - 1.415) < 0.01
    assert interpolated(times, 8) == 1.0 and interpolated({2: 3.0}, 1) == 3.0
    assert setting("base-1") == "base" and setting("t8-r2") == "t8" and setting("on") == "on"
    m = _NAME.match("w4-sphere-10-1e-3-4x10-after-3.md")
    assert m and m["case"] == "w4-sphere-10" and m["split"] == "4x10" and m["tag"] == "after-3"
    assert median([1.0, 3.0, 2.0]) == 2.0 and abs(spread([1.0, 2.0, 3.0]) - 1.0) < 1e-12
    print("selftest passed")


def main(argv):
    if len(argv) < 2:
        print(__doc__)
        return 2
    command, rest = argv[1], argv[2:]
    {"parts": parts, "ab": ab, "threads": threads, "large": large,
     "cap": lambda d: ab(d, ("off", "cap"))}.get(
        command, lambda _: selftest())(rest)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
