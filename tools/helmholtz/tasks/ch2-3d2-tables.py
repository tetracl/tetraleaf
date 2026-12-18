#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch2-3d2-tables.py: the tables of Helmholtz CH2.3d2's report
(tetraleaf-validate/results/helmholtz-ch2-3d2.md), Yukawa's degrees on the worst cases and the
default, from the outputs of tools/helmholtz/tasks/ch2-3d2-runs.sh:

    python3 tools/helmholtz/tasks/ch2-3d2-tables.py verify <verify-dir>
    python3 tools/helmholtz/tasks/ch2-3d2-tables.py boxes <boxes-dir> [boxes|domain]
    python3 tools/helmholtz/tasks/ch2-3d2-tables.py scans <scans-dir>
    python3 tools/helmholtz/tasks/ch2-3d2-tables.py measured <scans-dir>…
    python3 tools/helmholtz/tasks/ch2-3d2-tables.py wide <verify-dir> [lo,hi]
    python3 tools/helmholtz/tasks/ch2-3d2-tables.py cost <dir>…
    python3 tools/helmholtz/tasks/ch2-3d2-tables.py time <time-dir>
    python3 tools/helmholtz/tasks/ch2-3d2-tables.py selftest

- `verify`: `helmholtz_accuracy` under each rule (`calibrated`, the default since CH2.3d2;
  `ch4-8b`, the plateau): per tree, κD, density and rule the largest error over ε (φ or ∇φ) over
  the six ε, the cases above ε, and the rules side by side.
- `boxes`: `helmholtz_boxes` (the files `boxes-*` or, with `domain`, `domain-*`): per tree, κD,
  density and rule the worst box over ε (φ, ∇φ; the largest over the six ε, and its ε) beside
  the largest §9.1 ℓ2 error over ε; the cases above 100 ε at κD ≤ 500 (§9.1's bound) and above
  it beyond; per rule a summary.
- `scans`: the level scans (`point: yukawa`): per tree, density, κD and level, κ a, κ a₀ and at
  each decade of ε the measured degree's excess over the plateau and the default's margin over it
  (the default's degree less the measured); every point the default misses.
- `measured`: the scans' points above the plateau where c κ a₀ > 1, (κ a, κ a₀, ε, the largest p at
  ε/2 over the trees and densities), as Rust tuples for `tetraleaf-exec`'s
  `tests/helmholtz/degree.rs` (`MEASURED_YUKAWA_REFINED`; `ch2-3d1-tables.py fit`'s format).
- `wide`: the levels with V pairs at κ a in [lo, hi] (default 16, 32) that the default leaves
  unpruned, from `verify`'s "M2L per level" tables (κ a = κ √3 / 2^(l+1) on the points' bounding
  cube, about the unit cube): the pairs' rise of CH2.3d1 against the FMM's levels there.
- `cost`: build s + evaluate s of each run row under `calibrated` over the same row under
  `ch4-8b` (one launch each: indicative), per κD the geometric mean and the largest, over the
  densities, from `verify-*`, `boxes-*` or `domain-*` files of the directories.
- `time`: the stage `time` (one setting per launch, two launches each): per tree, κD and ε the
  build plus the last evaluation, the mean of each rule's two launches, the ratio and each pair's
  spread.

Python 3.9 standard library only; on tools/helmholtz/common.py.
"""

import math
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

DECADES = [1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8]
RULES = ["calibrated", "ch4-8b"]
BOX_BOUND = 100.0
BOX_KD = 500.0

_NAME = re.compile(
    r"(?P<stage>verify|boxes|domain)-(?P<tree>.+)-(?P<kappa>[0-9.]+)-(?P<density>random|constant)"
    r"-(?P<rule>[a-z0-9-]+)\.md$")
_TIME = re.compile(
    r"time-(?P<tree>.+)-(?P<kappa>[0-9.]+)-(?P<eps>[0-9.e-]+)-(?P<rule>calibrated|ch4-8b)"
    r"-(?P<launch>[ab])\.md$")


def decade_of(epsilon):
    """The decade index (0 for 10⁻³ … 5 for 10⁻⁸) of a decade ε."""
    return min(range(6), key=lambda j: abs(math.log10(DECADES[j]) - math.log10(epsilon)))


def runs(directory, stage):
    """{(tree, κD, density, rule): path} of a stage's files."""
    out = {}
    for path in sorted(Path(directory).glob(f"{stage}-*.md")):
        m = _NAME.search(path.name)
        if m and m["stage"] == stage:
            out[(m["tree"], float(m["kappa"]), m["density"], m["rule"])] = path
    return out


def ordered(keys):
    rules = sorted({k[3] for k in keys}, key=lambda r: (r not in RULES, RULES.index(r) if r in RULES else 0, r))
    cases = sorted({k[:3] for k in keys}, key=lambda k: (k[0], k[2], k[1]))
    return rules, cases


def print_verify(directory):
    results = {k: common.accuracy_worst(p) for k, p in runs(directory, "verify").items()}
    results = {k: v for k, v in results.items() if v}
    rules, cases = ordered(results)
    print("| tree | κD | density | " + " | ".join(f"{r}: max error / ε (at ε)" for r in rules) + " |")
    print("| --- | ---: | --- |" + " --- |" * len(rules))
    for c in cases:
        row = []
        for r in rules:
            w = results.get(c + (r,))
            row.append("–" if w is None else common.bold(f"{w[0]:.3f} ({w[1]})", w[0] > 1.0))
        print(f"| {c[0]} | {c[1]:g} | {c[2]} | " + " | ".join(row) + " |")
    print()
    for r in rules:
        n = [k for k in results if k[3] == r]
        above = sorted(k for k in n if results[k][0] > 1.0)
        largest = max(n, key=lambda k: results[k][0], default=None)
        where = f" ({largest[0]}, κD = {largest[1]:g}, {largest[2]}, {results[largest][1]})" if largest else ""
        print(f"- {r}: {len(n)} cases, {len(above)} above ε, largest "
              f"{results[largest][0] if largest else 0.0:.3f} ε{where}")
        for k in above:
            print(f"  - above: {k[0]}, κD = {k[1]:g}, {k[2]}: {results[k][0]:.3f} ε at {results[k][1]}")


def box_worst(path):
    """(worst box over ε, its ε, which (φ or ∇φ), the largest §9.1 ℓ2 over ε, its ε) over a
    `helmholtz_boxes` file's runs, or None."""
    best, l2 = None, None
    for run in common.boxes_runs(path):
        eps = common.number(run.eps)
        for name, w in zip(("φ", "∇φ"), run.worst):
            if best is None or w > best[0]:
                best = (w, run.eps, name)
        e = max(run.s91) / eps
        if l2 is None or e > l2[0]:
            l2 = (e, run.eps)
    return None if best is None else best + l2


def print_boxes(directory, stage):
    results = {k: box_worst(p) for k, p in runs(directory, stage).items()}
    results = {k: v for k, v in results.items() if v}
    rules, cases = ordered(results)
    print("| tree | κD | density | " + " | ".join(f"{r}: worst box / ε (at ε), ℓ2 / ε" for r in rules) + " |")
    print("| --- | ---: | --- |" + " --- |" * len(rules))
    for c in cases:
        row = []
        for r in rules:
            w = results.get(c + (r,))
            if w is None:
                row.append("–")
                continue
            over = w[0] > BOX_BOUND and c[1] <= BOX_KD
            row.append(common.bold(f"{w[0]:.1f} ({w[1]}, {w[2]})", over) + ", "
                       + common.bold(f"{w[3]:.3f}", w[3] > 1.0))
        print(f"| {c[0]} | {c[1]:g} | {c[2]} | " + " | ".join(row) + " |")
    print()
    for r in rules:
        n = [k for k in results if k[3] == r]
        inside = [k for k in n if k[1] <= BOX_KD]
        beyond = [k for k in n if k[1] > BOX_KD]
        above = sorted(k for k in inside if results[k][0] > BOX_BOUND)
        l2 = sorted(k for k in n if results[k][3] > 1.0)
        top = max(inside, key=lambda k: results[k][0], default=None)
        top_beyond = max(beyond, key=lambda k: results[k][0], default=None)
        line = f"- {r}: {len(n)} cases; κD ≤ {BOX_KD:g}: {len(above)} worst boxes above {BOX_BOUND:g} ε"
        if top:
            line += f", the largest {results[top][0]:.1f} ε ({top[0]}, κD = {top[1]:g}, {top[2]}, {results[top][1]})"
        if top_beyond:
            line += (f"; beyond: the largest {results[top_beyond][0]:.1f} ε ({top_beyond[0]}, "
                     f"κD = {top_beyond[1]:g}, {top_beyond[2]})")
        line += f"; ℓ2 above ε: {len(l2)}"
        print(line)
        for k in sorted(set(above) | set(l2)):
            print(f"  - {k[0]}, κD = {k[1]:g}, {k[2]}: worst box {results[k][0]:.1f} ε, ℓ2 {results[k][3]:.3f} ε")


def kappa_of(kd):
    """κ of a `point:` line's kD field (`0+100i`)."""
    return float(kd.split("+")[1].rstrip("i"))


# The default's Yukawa term since CH2.3d2 (`CH2_3D2_YUKAWA`): CH2.3d1's c = 0.5 with c₂ lowered
# from 0.15 to 0.10.
DEFAULT_C2 = 0.10


def print_scans(directory):
    pts = common.yukawa_points(sorted(Path(directory).glob("scans-*.md")))
    print(f"{len(pts)} points from {directory}")
    print()
    rows = {}
    for p in pts:
        key = (p["workload"], p["density"], kappa_of(p["kd"]), p["level"])
        rows.setdefault(key, {})[decade_of(p["eps"])] = p
    print("The measured degree's excess over the plateau / the default's margin over the measured, "
          "by decade of ε:")
    print()
    print("| tree | density | κD | level | κ a | κ a₀ | " + " | ".join(f"{e:g}" for e in DECADES) + " |")
    print("| --- | --- | ---: | ---: | ---: | ---: |" + " --- |" * 6)
    misses = []
    misses_d1 = []
    for key, by in sorted(rows.items()):
        p0 = next(iter(by.values()))
        cells = []
        for j in range(6):
            if j not in by:
                cells.append("–")
                continue
            p = by[j]
            rule = common.yukawa_degree(p["ka"], p["ka0"], DECADES[j], c2=DEFAULT_C2)
            if common.yukawa_degree(p["ka"], p["ka0"], DECADES[j]) < p["half"]:
                misses_d1.append((key, DECADES[j], p["half"]))
            margin = rule - p["half"]
            if margin < 0:
                misses.append((key, DECADES[j], p["half"], rule))
            cells.append(common.bold(f"{p['half'] - common.plateau(DECADES[j]):+d} / {margin:+d}", margin < 0))
        print(f"| {key[0]} | {key[1]} | {key[2]:g} | {key[3]} | {p0['ka']:.3g} | {p0['ka0']:.3g} | "
              + " | ".join(cells) + " |")
    print()
    print(f"{len(misses_d1)} points above CH2.3d1's term's degree (c₂ = 0.15)")
    print(f"{len(misses)} points above the default's degree (c₂ = {DEFAULT_C2}):")
    for (tree, density, kappa, level), eps, measured, rule in misses:
        print(f"- {tree}, {density}, κD = {kappa:g}, level {level}, ε = {eps:g}: {measured} > {rule}")


def wide_levels(directory, lo, hi):
    """[(tree, κD, density, ε, level, κ a, p, V pairs)] of the default's `verify` runs: the levels
    with V pairs at κ a in [lo, hi]."""
    out = []
    for (tree, kappa, density, rule), path in runs(directory, "verify").items():
        if rule != "calibrated":
            continue
        t = common.find_table(common.tables(path), heading="M2L per level")
        for r in t.rows if t else []:
            level = common.number(r.get("level"))
            pairs = common.number(r.get("V pairs"))
            if level is None or not pairs:
                continue
            ka = kappa * math.sqrt(3.0) / 2 ** (int(level) + 1)
            if lo <= ka <= hi:
                out.append((tree, kappa, density, common.eps_token(r.get("degrees")), int(level), ka,
                            r.get("p"), int(pairs)))
    return sorted(out)


def print_wide(directory, lo, hi):
    rows = wide_levels(directory, lo, hi)
    print(f"Levels with V pairs at κ a in [{lo:g}, {hi:g}] under the default (pruning at the default):")
    print()
    if not rows:
        print("none")
        return
    print("| tree | κD | density | ε | level | κ a | p | V pairs |")
    print("| --- | ---: | --- | --- | ---: | ---: | ---: | ---: |")
    for tree, kappa, density, eps, level, ka, p, pairs in rows:
        print(f"| {tree} | {kappa:g} | {density} | {eps} | {level} | {ka:.1f} | {p} | {pairs} |")


def cost_ratios(directories):
    """{(κD, density): [ratios]}: build s + evaluate s of each run row (tree, κD, density, ε),
    `calibrated` over `ch4-8b`, from the accuracy and boxes files of the directories."""
    seconds = {}
    for directory in directories:
        for stage in ("verify", "boxes", "domain"):
            for (tree, kappa, density, rule), path in runs(directory, stage).items():
                if stage == "verify":
                    rows = [(r["ε"], common.number(r["build s"]), common.number(r["evaluate s"]))
                            for r in common.accuracy_rows(path)]
                else:
                    rows = [(b.eps, b.build, b.evaluate) for b in common.boxes_runs(path)]
                for eps, b, e in rows:
                    if eps is not None and b is not None and e is not None:
                        seconds[(stage, tree, kappa, density, eps, rule)] = b + e
    out = {}
    for (stage, tree, kappa, density, eps, rule), t in seconds.items():
        base = seconds.get((stage, tree, kappa, density, eps, "ch4-8b"))
        if rule == "calibrated" and base:
            out.setdefault((kappa, density), []).append(t / base)
    return out


def print_cost(directories):
    ratios = cost_ratios(directories)
    kappas = sorted({k for k, _ in ratios})
    print("| | " + " | ".join(f"κD = {k:g}" for k in kappas) + " |")
    print("| --- |" + " ---: |" * len(kappas))
    for label, densities in (("both", ("random", "constant")), ("random", ("random",)),
                             ("constant", ("constant",))):
        cells = [sum((ratios.get((k, d), []) for d in densities), []) for k in kappas]
        print(f"| {label}: geometric mean | " + " | ".join(f"{common.gmean(v):.2f}" if v else "–" for v in cells) + " |")
        print(f"| {label}: largest | " + " | ".join(f"{max(v):.2f}" if v else "–" for v in cells) + " |")
    print()
    print(f"{sum(len(v) for v in ratios.values())} run rows under both rules")


def time_rows(directory):
    """{(tree, κD, ε, rule, launch): build s + evaluate s (the last evaluation)}."""
    out = {}
    for path in sorted(Path(directory).glob("time-*.md")):
        m = _TIME.search(path.name)
        if not m:
            continue
        rows = common.accuracy_rows(path)
        if not rows:
            continue
        b, e = common.number(rows[-1]["build s"]), common.number(rows[-1]["evaluate s"])
        if b is not None and e is not None:
            out[(m["tree"], float(m["kappa"]), m["eps"], m["rule"], m["launch"])] = (b, e)
    return out


def print_time(directory):
    rows = time_rows(directory)
    cases = sorted({k[:3] for k in rows}, key=lambda k: (k[0], k[1], -float(k[2])))
    print("| tree | κD | ε | default s (a, b) | ch4-8b s (a, b) | ratio | build ratio | evaluate ratio |")
    print("| --- | ---: | --- | --- | --- | ---: | ---: | ---: |")
    ratios = {}
    for c in cases:
        got = {(r, j): rows.get(c + (r, j)) for r in RULES for j in "ab"}
        if any(v is None for v in got.values()):
            print(f"| {c[0]} | {c[1]:g} | {c[2]} | incomplete | | | | |")
            continue
        total = {r: [sum(got[(r, j)]) for j in "ab"] for r in RULES}
        mean = {r: sum(total[r]) / 2 for r in RULES}
        build = {r: sum(got[(r, j)][0] for j in "ab") / 2 for r in RULES}
        evaluate = {r: sum(got[(r, j)][1] for j in "ab") / 2 for r in RULES}
        ratio = mean["calibrated"] / mean["ch4-8b"]
        ratios.setdefault((c[0], c[1]), []).append(ratio)
        print(f"| {c[0]} | {c[1]:g} | {c[2]} | {total['calibrated'][0]:.2f}, {total['calibrated'][1]:.2f} | "
              f"{total['ch4-8b'][0]:.2f}, {total['ch4-8b'][1]:.2f} | {ratio:.2f} | "
              f"{build['calibrated'] / build['ch4-8b']:.2f} | {evaluate['calibrated'] / evaluate['ch4-8b']:.2f} |")
    print()
    print("Per tree and κD, the geometric mean of the ratio over ε:")
    for (tree, kappa), v in sorted(ratios.items()):
        print(f"- {tree}, κD = {kappa:g}: {common.gmean(v):.2f} (largest {max(v):.2f})")
    flat = [x for v in ratios.values() for x in v]
    if flat:
        print(f"- all: geometric mean {common.gmean(flat):.2f}, largest {max(flat):.2f}, smallest {min(flat):.2f}")


def selftest():
    import tempfile

    assert decade_of(1e-6) == 3 and decade_of(1e-3) == 0
    m = _NAME.search("verify-w2-100000x100-1000-constant-calibrated.md")
    assert (m["stage"], m["tree"], m["kappa"], m["density"], m["rule"]) == (
        "verify", "w2-100000x100", "1000", "constant", "calibrated")
    m = _NAME.search("boxes-w1-100000-n16-0.01-random-ch4-8b.md")
    assert (m["tree"], m["kappa"], m["rule"]) == ("w1-100000-n16", "0.01", "ch4-8b")
    m = _TIME.search("time-w1-1000000-300-1e-8-ch4-8b-b.md")
    assert (m["tree"], m["kappa"], m["eps"], m["rule"], m["launch"]) == ("w1-1000000", "300", "1e-8", "ch4-8b", "b")
    assert kappa_of("0+100i") == 100.0
    with tempfile.TemporaryDirectory() as d:
        row = "| ε = {e}, defaults, pruning default (2 pruned) | 0×2, 16 | 10 | {p}, {g} | 1e-9, 1e-9 | {w}, {v} | 1, 1 | 0, 0 of 9 | {b}, {t} |\n"
        head = ("| run | p by level | leaves | §9.1 φ, ∇φ | all φ, ∇φ | worst box / ε | worst / ℓ2 | boxes > ε φ, ∇φ | build, evaluate s |\n"
                "| --- | --- | ---: | --- | --- | --- | --- | --- | --- |\n")
        a = Path(d) / "boxes-w2-100000-300-constant-calibrated.md"
        a.write_text(head + row.format(e="1e-3", p="1e-5", g="2e-4", w="0.5", v="120.0", b="1.0", t="2.0")
                     + row.format(e="1e-6", p="1e-8", g="3e-7", w="1.0", v="80.0", b="1.0", t="4.0"), encoding="utf-8")
        b = Path(d) / "boxes-w2-100000-300-constant-ch4-8b.md"
        b.write_text(head + row.format(e="1e-3", p="1e-5", g="2e-4", w="0.5", v="20.0", b="1.0", t="1.0")
                     + row.format(e="1e-6", p="1e-8", g="1e-6", w="1.0", v="10.0", b="1.0", t="2.0"), encoding="utf-8")
        w = box_worst(a)
        assert w[:3] == (120.0, "1e-3", "∇φ") and abs(w[3] - 0.3) < 1e-12 and w[4] == "1e-6", w
        assert abs(box_worst(b)[3] - 1.0) < 1e-12
        r = cost_ratios([d])
        assert sorted(r) == [(300.0, "constant")] and sorted(round(x, 6) for x in r[(300.0, "constant")]) == [1.5, round(5 / 3, 6)], r
    print("selftest passed")


def print_measured(directories):
    paths = sorted(p for d in directories for p in Path(d).glob("scans-*.md"))
    best = {}
    for p in common.yukawa_points(paths):
        if p["half"] > common.plateau(p["eps"]) and 0.5 * p["ka0"] > 1.0:
            key = (round(p["ka"], 4), round(p["ka0"], 3), p["eps"])
            best[key] = max(best.get(key, 0), p["half"])
    print(f"// {len(best)} points: (κ a, κ a₀, ε, the largest p at ε/2) above the plateau, c κ a₀ > 1")
    for (ka, ka0, eps), half in sorted(best.items()):
        print(f"    ({ka}, {ka0}, {eps:.0e}, {half}),")


def main(argv):
    if not argv:
        print(__doc__)
        return 2
    cmd = argv[0]
    if cmd == "verify":
        print_verify(argv[1])
    elif cmd == "boxes":
        print_boxes(argv[1], argv[2] if len(argv) > 2 else "boxes")
    elif cmd == "scans":
        print_scans(argv[1])
    elif cmd == "measured":
        print_measured(argv[1:])
    elif cmd == "wide":
        lo, hi = (float(x) for x in (argv[2] if len(argv) > 2 else "16,32").split(","))
        print_wide(argv[1], lo, hi)
    elif cmd == "cost":
        print_cost(argv[1:])
    elif cmd == "time":
        print_time(argv[1])
    elif cmd == "selftest":
        selftest()
    else:
        print(__doc__)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
