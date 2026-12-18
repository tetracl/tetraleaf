#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch4-7b2d1-tables.py: the tables of Helmholtz CH4.7b2d1's report from the outputs of
tools/helmholtz/tasks/ch4-7b2d1-runs.sh (docs/helmholtz/tasks/CH4.7b2d1.md, "Machine runs").

    python3 tools/helmholtz/tasks/ch4-7b2d1-tables.py threads <threads-dir>… the times per thread count, W, w's reading
    python3 tools/helmholtz/tasks/ch4-7b2d1-tables.py cap <cap-dir>…         the work cap against the points cap, adoption
    python3 tools/helmholtz/tasks/ch4-7b2d1-tables.py ab <ab-dir>…           main (base) against the branch (after)
    python3 tools/helmholtz/tasks/ch4-7b2d1-tables.py large <large-dir>…     the two caps on CH4.5's large cases
    python3 tools/helmholtz/tasks/ch4-7b2d1-tables.py parts <stage-dir>…     the build by part, per case and setting
    python3 tools/helmholtz/tasks/ch4-7b2d1-tables.py selftest

Every launch is one `helmholtz_accuracy` output (`<case>-<ε>-<split>[-<density>]-<tag>.md`); its "Build" table's one
row gives the build, its parts, the evaluation, the checksum, the pool's threads and the planned work W ("pool work s",
modelled seconds at one thread; `–` without a work cap). A time is build plus one evaluation, the median over a
setting's launches (three per setting), the slowest rank's each; "spread" is (largest − smallest) / median. Nothing
here is asserted but equal checksums where the outputs must be the same bits.

w's reading (`threads`, the fit cases only, stated in the plan before the runs): for w in {0.25, 0.5, 1, 2, 4, 8} ms,
each case's count by the rule, t = min(T, ⌈W / w⌉) with T the split's threads, and its time, interpolated in log₂ t
between the measured counts (1, 2, 4, 8, 16, T) where t was not measured; the ratio to the case's best measured
count; per class (`common.cost_class`: AVX2 its own) the geometric mean. The smallest mean wins; a tie within 2 % goes
to the larger w. The held-out cases are tabled beside, read at the chosen w, and enter no mean.

The adoption reading (`cap`, fit and held-out cases): per class the work cap becomes the default if the geometric mean
of work ÷ points is at most 0.97 and no case's ratio exceeds 1.05 by more than the larger of its two settings' spreads.
"""

import math
import re
import statistics
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

GRID = [0.25e-3, 0.5e-3, 1e-3, 2e-3, 4e-3, 8e-3]
TIE = 0.02
ADOPT_MEAN = 0.97
ADOPT_CASE = 1.05
FIT = {
    "x86": {"w1-10-1e-3-2x20", "w2-10-1e-3-4x10", "w3-10-1e-3-1x40", "w3-10-1e-8-4x10", "w4-sphere-10-1e-3-4x10"},
    "neon": {"w2-10-1e-6-1x72", "w2-10-1e-3-1x72", "w2-10-1e-8-1x72", "w3-10-1e-3-1x72", "w3-10-1e-6-1x72",
             "w4-cube-10-1e-3-4x18"},
}
FIT["avx2"] = FIT["x86"]
_NAME = re.compile(r"^(?P<case>.+?)-(?P<eps>\d+e-\d+)-(?P<split>\d+x\d+)(?:-(?P<density>random|constant))?"
                   r"-(?P<tag>.+)\.md$")


def launch(path):
    """(key, tag, row, path) of one output, key = (case, ε, split, density, class) with the class
    `common.cost_class`'s (AVX2 apart from AVX-512: their outputs share names), row the "Build" table's one row;
    None where the launch failed or printed no row."""
    m = _NAME.match(Path(path).name)
    if not m:
        return None
    rows = common.build_rows(path)
    if not rows:
        return None
    key = (m["case"], m["eps"], m["split"], m["density"] or "", common.cost_class(path))
    return key, m["tag"], rows[0], path


def name(key):
    """The case's name, without its class."""
    case, eps, split, density = key[:4]
    return f"{case}-{eps}-{split}" + (f"-{density}" if density else "")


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
    """A launch's setting: its tag less the launch's count (`base-1`, `t8-r2`, `work`)."""
    return re.sub(r"-(\d+|r\d+)$", "", tag)


def checksums_agree(rows):
    return len({r.get("checksum") for r in rows}) == 1


def interpolated(times, t):
    """The time at t threads from the measured {count: time}, linear in log₂ t between the nearest measured counts
    (the nearest end outside them)."""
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


def rule(threads, work, per_thread):
    """`work_capped_threads`: min(T, ⌈W / w⌉), at least one."""
    wanted = math.ceil(work / per_thread)
    return threads if wanted >= threads else max(1, wanted)


def threads(dirs):
    groups = defaultdict(lambda: defaultdict(list))
    meta = {}
    for key, tag, row, path in outputs(dirs):
        m = re.match(r"t(\d+)-r\d+$", tag)
        if not m:
            continue
        groups[key][int(m[1])].append(row)
        meta[key] = (value(row, "pool work s"), key[4])
    print("| case | W s | " + " | ".join(f"t = {c}" for c in (1, 2, 4, 8, 16)) + " | t = T | best t | " +
          " | ".join(f"w = {g * 1e3:g} ms: t, ÷ best" for g in GRID) + " | fit | checksums |")
    print("| --- |" + " ---: |" * (8 + len(GRID)) + " --- | --- |")
    by_class = defaultdict(lambda: defaultdict(list))
    for key, by in sorted(groups.items()):
        full = int(key[2].split("x")[1])
        work, cls = meta[key]
        times = {t: median([total(r) for r in rows]) for t, rows in by.items()}
        best_t = min(times, key=times.get)
        fit = name(key) in FIT.get(cls, set())
        cells = [f"{times[c]:.4f}" if c in times else "–" for c in (1, 2, 4, 8, 16)]
        cells += [f"{times.get(full, float('nan')):.4f}", str(best_t)]
        for g in GRID:
            t = rule(full, work or 0.0, g)
            r = interpolated(times, t) / times[best_t]
            if fit:
                by_class[cls][g].append(r)
            cells.append(f"{t}, {r:.2f}")
        rows = [r for rs in by.values() for r in rs]
        same = "same" if checksums_agree(rows) else "**differ**"
        print(f"| {name(key)} ({cls}) | {work:.3e} | " + " | ".join(cells) + f" | {'fit' if fit else 'held out'} "
              f"| {same} |")
    print("\n| class | " + " | ".join(f"w = {g * 1e3:g} ms" for g in GRID) + " | chosen |")
    print("| --- |" + " ---: |" * len(GRID) + " --- |")
    for cls, by in sorted(by_class.items()):
        means = {g: common.gmean(by[g]) for g in GRID if by[g]}
        best = min(means.values())
        chosen = max(g for g, m in means.items() if m <= best * (1 + TIE))
        print(f"| {cls} | " + " | ".join(f"{means[g]:.3f}" for g in GRID if g in means) +
              f" | {chosen * 1e3:g} ms |")


def ab(dirs, names=("base", "after"), adopt=False):
    groups = defaultdict(lambda: defaultdict(list))
    classes = {}
    for key, tag, row, path in outputs(dirs):
        groups[key][setting(tag)].append(row)
        classes[key] = key[4]
    first, second = names
    print(f"| case | class | {first} build s | {second} build s | {first} evaluate s | {second} evaluate s | "
          f"{first} sum s | {second} sum s | {second} ÷ {first} | spread {first}, {second} | pool threads | "
          "pool work s | checksums |")
    print("| --- | --- |" + " ---: |" * 7 + " --- | --- | ---: | --- |")
    by_class = defaultdict(list)
    for key, by in sorted(groups.items()):
        base, after = by.get(first, []), by.get(second, [])
        if not base or not after:
            continue
        b, a = [total(r) for r in base], [total(r) for r in after]
        ratio = median(a) / median(b)
        by_class[classes[key]].append((ratio, max(spread(a), spread(b))))
        same = "same" if checksums_agree(base + after) else "**differ**"
        print(f"| {name(key)} | {classes[key]} | {median([value(r, 'build s') for r in base]):.4f} | "
              f"{median([value(r, 'build s') for r in after]):.4f} | "
              f"{median([value(r, 'evaluate s') for r in base]):.4f} | "
              f"{median([value(r, 'evaluate s') for r in after]):.4f} | {median(b):.4f} | "
              f"{median(a):.4f} | {ratio:.2f} | {spread(b):.0%}, {spread(a):.0%} | "
              f"{after[0].get('pool threads', '–')} | {after[0].get('pool work s', '–')} | {same} |")
    for cls, got in sorted(by_class.items()):
        mean = common.gmean([r for r, _ in got])
        line = f"\n{cls}: geometric mean of {second} ÷ {first} {mean:.3f} over {len(got)} cases"
        if adopt:
            worst = max(r - s for r, s in got)
            passes = mean <= ADOPT_MEAN and worst <= ADOPT_CASE
            line += (f"; the largest ratio less its spread {worst:.3f}; adoption ({ADOPT_MEAN}, {ADOPT_CASE}): "
                     f"{'passes' if passes else 'fails'}")
        print(line + ".")


def large(dirs):
    groups = defaultdict(dict)
    for key, tag, row, _ in outputs(dirs):
        groups[key][tag] = row
    print("| case | pool threads, work cap | pool threads, points cap | pool work s | build s work, points | "
          "evaluate s work, points | checksums |")
    print("| --- | --- | --- | ---: | --- | --- | --- |")
    for key, by in sorted(groups.items()):
        on, off = by.get("work"), by.get("points")
        if not on or not off:
            continue
        same = "same" if on.get("checksum") == off.get("checksum") else "**differ**"
        print(f"| {name(key)} ({key[4]}) | {on.get('pool threads', '–')} | {off.get('pool threads', '–')} | "
              f"{on.get('pool work s', '–')} | {value(on, 'build s'):.3f}, {value(off, 'build s'):.3f} | "
              f"{value(on, 'evaluate s'):.3f}, {value(off, 'evaluate s'):.3f} | {same} |")


PARTS = ["settings s", "pool s", "octree s", "counts s", "plan s", "operator s", "RCR tables s",
         "matrices s", "plane-wave tables s", "diagonal tables s", "scratch s", "replan s",
         "evaluator s"]


def parts(dirs):
    groups = defaultdict(list)
    for key, tag, row, _ in outputs(dirs):
        groups[(key, setting(tag))].append(row)
    header = ["case", "setting", "launches", "build s", *PARTS, "evaluate s", "pool threads"]
    print("| " + " | ".join(header) + " |")
    print("| --- | --- |" + " ---: |" * (len(header) - 2))
    for (key, tag), rows in sorted(groups.items()):
        cells = [f"{name(key)} ({key[4]})", tag, str(len(rows))]
        for k in ["build s", *PARTS, "evaluate s"]:
            got = [value(r, k) for r in rows if value(r, k) is not None]
            cells.append(f"{median(got):.4f}" if got else "–")
        cells.append(rows[0].get("pool threads", "–"))
        print("| " + " | ".join(cells) + " |")


def selftest():
    assert rule(40, 0.0125, 0.004) == 4 and rule(40, 0.0, 0.004) == 1 and rule(40, 10.0, 0.004) == 40
    assert rule(1, 10.0, 0.004) == 1 and rule(72, 0.012, 0.004) == 3
    times = {1: 4.0, 2: 2.0, 4: 1.0}
    assert interpolated(times, 2) == 2.0 and abs(interpolated(times, 3) - 1.415) < 0.01
    assert interpolated(times, 8) == 1.0 and interpolated({2: 3.0}, 1) == 3.0
    assert setting("base-1") == "base" and setting("t8-r2") == "t8" and setting("work") == "work"
    m = _NAME.match("w4-sphere-10-1e-3-4x10-after-3.md")
    assert m and m["case"] == "w4-sphere-10" and m["split"] == "4x10" and m["density"] is None
    assert m["tag"] == "after-3"
    m = _NAME.match("w1-30-1e-3-4x10-constant-work-2.md")
    assert m and m["case"] == "w1-30" and m["density"] == "constant" and m["tag"] == "work-2"
    assert name(("w1-30", "1e-3", "4x10", "constant", "x86")) == "w1-30-1e-3-4x10-constant"
    assert name(("w3-10", "1e-8", "4x10", "", "avx2")) in FIT["avx2"]
    assert median([1.0, 3.0, 2.0]) == 2.0 and abs(spread([1.0, 2.0, 3.0]) - 1.0) < 1e-12
    print("selftest passed")


def main(argv):
    if len(argv) < 2:
        print(__doc__)
        return 2
    command, rest = argv[1], argv[2:]
    {"parts": parts, "ab": ab, "threads": threads, "large": large,
     "cap": lambda d: ab(d, ("points", "work"), adopt=True)}.get(command, lambda _: selftest())(rest)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
