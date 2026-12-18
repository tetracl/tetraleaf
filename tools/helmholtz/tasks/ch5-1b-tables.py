#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch5-1b-tables.py: the tables of Helmholtz CH5.1b's report
(tetraleaf-validate/results/helmholtz-ch5-1b.md) from the outputs of tools/helmholtz/tasks/ch5-1b-runs.sh.

    python3 tools/helmholtz/tasks/ch5-1b-tables.py summary <dir…>  # per class and rule: misses, worst ℓ2, box
    python3 tools/helmholtz/tasks/ch5-1b-tables.py grid <dir…>     # per case: each rule's worst, per class
    python3 tools/helmholtz/tasks/ch5-1b-tables.py misses <dir…>   # every run outside ε or the 100 ε box
    python3 tools/helmholtz/tasks/ch5-1b-tables.py degrees <dir>   # the degrees of each rule per case, at 10⁻⁶
    python3 tools/helmholtz/tasks/ch5-1b-tables.py factor <dir>    # per case and ε: the tightening it needs
    python3 tools/helmholtz/tasks/ch5-1b-tables.py cost <base> <rule> <dir…>  # build + evaluate, rule / base
    python3 tools/helmholtz/tasks/ch5-1b-tables.py scans <rule> <dir…>  # the scans' needed degrees per level

Each <dir> holds one machine class's outputs and is named after it (`avx512`, `avx2`, `neon`: the
root's `runs/ch5-1b/<class>` and its archive copy). Launches `grid-<tree>-<re>-<im>-<rule>-<class>` (the stage `grid`) and
`w1-<re>-<im>-<density>-<rule>-<class>` (the stage `w1`) are read; ℓ2 is §9.1's relative ℓ2 at the
samples over ε, the box the worst box of the deepest level over ε (`helmholtz_boxes`). Within target:
ℓ2 ≤ 1 and box ≤ 100 (proposal §9.1, D1's range). Python 3.9 standard library only.
"""

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

_GRID = re.compile(r"^grid-(w1-100000-n16|w2-100000x100|w2-100000)-([0-9.]+)-([0-9.]+)-(real|larger|tightened|scaled_[0-9._]+)-(.+)$")
_FACTOR = re.compile(r"^factor-(w1-100000-n16|w1)-([0-9.]+)-([0-9.]+)-f([0-9]+)-(.+)$")
_W1 = re.compile(r"^w1-([0-9.]+)-([0-9.]+)-(random|constant)-(real|larger|tightened|scaled_[0-9._]+)-(.+)$")
TREES = {"w1": "W1", "w1-100000-n16": "W1@16", "w2-100000": "W2", "w2-100000x100": "W2x100"}
RULES = ["real", "larger", "tightened"]
EPS = ["1e-3", "1e-4", "1e-5", "1e-6", "1e-7", "1e-8"]


def class_of(d):
    """The class of a directory, from its name (`runs/ch5-1b/<class>`: `avx512`, `avx2`, `neon`)."""
    return {"avx512": "AVX-512", "avx2": "AVX2", "neon": "NEON"}.get(Path(d).name, Path(d).name)


def launches(dirs):
    """[(class, tree, density, re, im, rule, path)]."""
    out = []
    for d in dirs:
        cls = class_of(d)
        for f in sorted(Path(d).glob("*.md")):
            m = _GRID.match(f.stem)
            if m:
                out.append((cls, TREES[m.group(1)], "constant", float(m.group(2)), float(m.group(3)),
                            m.group(4), f))
                continue
            m = _W1.match(f.stem)
            if m:
                out.append((cls, "W1", m.group(3), float(m.group(1)), float(m.group(2)), m.group(4), f))
    order = {r: i for i, r in enumerate(RULES)}
    return sorted(out, key=lambda c: (c[0], c[1], c[2], c[3], c[4], order.get(c[5], 9), c[5]))


def runs(path):
    """{ε: (ℓ2 φ / ε, ℓ2 ∇φ / ε, box φ / ε, box ∇φ / ε, degrees, regimes)} of one launch."""
    regimes = common.boxes_regimes(path)
    out = {}
    for r in common.boxes_runs(path):
        e = float(r.eps)
        key = re.sub(r" \(\d+ pruned\)", "", r.label)
        out[r.eps] = (r.s91[0] / e, r.s91[1] / e, r.worst[0], r.worst[1], r.p, regimes.get(key, "?"))
    return out


def worst(rs):
    """(ℓ2, box, the ε of the largest of ℓ2 and box / 100) over a launch's runs, or None."""
    if not rs:
        return None
    l2 = max(max(v[0], v[1]) for v in rs.values())
    bx = max(max(v[2], v[3]) for v in rs.values())
    at = max(rs, key=lambda e: max(rs[e][0], rs[e][1], rs[e][2] / 100, rs[e][3] / 100))
    return l2, bx, at


def cell(w):
    if w is None:
        return "–"
    l2, bx, at = w
    return f"{common.bold(f'{l2:.3g}', l2 > 1)}, {common.bold(f'{bx:.3g}', bx > 100)} ({at})"


def summary(dirs):
    print("| class | tree | density | rule | launches | runs | runs outside | worst ℓ2 / ε | worst box / ε |")
    print("| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: |")
    groups = {}
    for cls, tree, density, re_, im, rule, f in launches(dirs):
        g = groups.setdefault((cls, tree, density, rule), [0, 0, 0, 0.0, 0.0])
        rs = runs(f)
        g[0] += 1
        g[1] += len(rs)
        for v in rs.values():
            g[2] += max(v[0], v[1]) > 1 or max(v[2], v[3]) > 100
            g[3] = max(g[3], v[0], v[1])
            g[4] = max(g[4], v[2], v[3])
    for (cls, tree, density, rule), g in groups.items():
        print(f"| {cls} | {tree} | {density} | {rule} | {g[0]} | {g[1]} | {g[2]} | "
              f"{common.bold(f'{g[3]:.3g}', g[3] > 1)} | {common.bold(f'{g[4]:.3g}', g[4] > 100)} |")


def grid(dirs):
    cases = {}
    rules = []
    for cls, tree, density, re_, im, rule, f in launches(dirs):
        cases.setdefault((cls, tree, density, re_, im), {})[rule] = worst(runs(f))
        if rule not in rules:
            rules.append(rule)
    print("| class | tree | density | Re kD | Im kD | " + " | ".join(f"{r}: ℓ2, box / ε (at ε)" for r in rules) + " |")
    print("| --- | --- | --- | ---: | ---: | " + " | ".join("---" for _ in rules) + " |")
    for (cls, tree, density, re_, im), by in cases.items():
        print(f"| {cls} | {tree} | {density} | {re_:g} | {im:g} | "
              + " | ".join(cell(by.get(r)) for r in rules) + " |")


def misses(dirs):
    print("| class | tree | density | Re kD | Im kD | rule | ε | degrees | regimes | ℓ2 / ε φ, ∇φ | box / ε φ, ∇φ |")
    print("| --- | --- | --- | ---: | ---: | --- | --- | --- | --- | --- | --- |")
    for cls, tree, density, re_, im, rule, f in launches(dirs):
        for e, v in sorted(runs(f).items(), key=lambda x: -float(x[0])):
            if max(v[0], v[1]) > 1 or max(v[2], v[3]) > 100:
                print(f"| {cls} | {tree} | {density} | {re_:g} | {im:g} | {rule} | {e} | {v[4]} | {v[5]} "
                      f"| {v[0]:.3g}, {v[1]:.3g} | {v[2]:.3g}, {v[3]:.3g} |")


def degrees(dirs):
    cases = {}
    rules = []
    for cls, tree, density, re_, im, rule, f in launches(dirs):
        rs = runs(f)
        if "1e-6" in rs:
            cases.setdefault((tree, density, re_, im), {})[rule] = rs["1e-6"][4]
        if rule not in rules:
            rules.append(rule)
    print("| tree | density | Re kD | Im kD | " + " | ".join(rules) + " |")
    print("| --- | --- | ---: | ---: | " + " | ".join("---" for _ in rules) + " |")
    for (tree, density, re_, im), by in cases.items():
        print(f"| {tree} | {density} | {re_:g} | {im:g} | " + " | ".join(by.get(r, "–") for r in rules) + " |")


def factor(dirs):
    """Per case and ε: ∇φ's ℓ2 / ε and box / ε at f = 1 (W1@16: the grid's `real` launch in the same
    directory; W1: none, "–") and each f of the stage, and the least f within target."""
    cases = {}
    for d in dirs:
        for f in sorted(Path(d).glob("*.md")):
            m = _FACTOR.match(f.stem)
            g = _GRID.match(f.stem)
            if m:
                key, fac = (TREES[m.group(1)], float(m.group(2)), float(m.group(3))), int(m.group(4))
            elif g and g.group(4) == "real" and g.group(1) == "w1-100000-n16":
                key, fac = (TREES[g.group(1)], float(g.group(2)), float(g.group(3))), 1
            else:
                continue
            for e, v in runs(f).items():
                cases.setdefault(key, {}).setdefault(e, {})[fac] = v
    facs = sorted({fac for c in cases.values() for by in c.values() for fac in by})
    print("| tree | Re kD | Im kD | ε | " + " | ".join(f"f = {x}: ∇φ ℓ2, box / ε" for x in facs)
          + " | least f within |")
    print("| --- | ---: | ---: | --- | " + " | ".join("---" for _ in facs) + " | ---: |")
    for (tree, re_, im), by_eps in sorted(cases.items()):
        for e in EPS:
            by = by_eps.get(e)
            if not by:
                continue
            ok = [x for x in facs if x in by and max(by[x][:2]) <= 1 and max(by[x][2:4]) <= 100]
            row = []
            for x in facs:
                v = by.get(x)
                row.append("–" if v is None else
                           f"{common.bold(f'{max(v[0], v[1]):.3g}', max(v[0], v[1]) > 1)}, "
                           f"{common.bold(f'{max(v[2], v[3]):.3g}', max(v[2], v[3]) > 100)}")
            print(f"| {tree} | {re_:g} | {im:g} | {e} | " + " | ".join(row)
                  + f" | {ok[0] if ok else '> ' + str(facs[-1])} |")


def cost(args):
    """Per class and tree: the build plus one evaluation under <rule> over <base> (launch-name rule
    parts, e.g. `real` and `scaled_12_0.1_100`), per (case, ε) present under both: the geometric
    mean and the largest ratio, the Im kD = 1 cases apart. Wall times of accuracy launches (one
    rank, every core), reported, never a decision's."""
    base, rule, dirs = args[0], args[1], args[2:]
    times = {}
    for d in dirs:
        cls = class_of(d)
        for f in sorted(Path(d).glob("*.md")):
            m = _GRID.match(f.stem) or _W1.match(f.stem)
            if not m:
                continue
            if m.re is _GRID:
                tree, re_, im, r, density = TREES[m.group(1)], m.group(2), m.group(3), m.group(4), "constant"
            else:
                tree, re_, im, density, r = "W1", m.group(1), m.group(2), m.group(3), m.group(4)
            if r not in (base, rule):
                continue
            for run in common.boxes_runs(f):
                times.setdefault((cls, tree, density, re_, im, run.eps), {})[r] = run.build + run.evaluate
    groups = {}
    for (cls, tree, density, re_, im, e), by in times.items():
        if base in by and rule in by and by[base] > 0:
            key = (cls, tree, density, "Im kD = 1" if float(im) == 1 else "Im kD ≥ 3")
            groups.setdefault(key, []).append(by[rule] / by[base])
    print(f"| class | tree | density | cases | runs | {rule} / {base}: geometric mean | largest |")
    print("| --- | --- | --- | --- | ---: | ---: | ---: |")
    for (cls, tree, density, which), ratios in sorted(groups.items()):
        print(f"| {cls} | {tree} | {density} | {which} | {len(ratios)} | {common.gmean(ratios):.2f} | "
              f"{max(ratios):.2f} |")


def _expand(cells):
    """`0×2, 35, 22` → [0, 0, 35, 22] (the column "p by level")."""
    out = []
    for t in cells.split(","):
        m = re.match(r"\s*(\d+)×(\d+)\s*$", t)
        out += [int(m.group(1))] * int(m.group(2)) if m else [int(t)]
    return out


def _levels(path):
    """{ε: [p of level 0, 1, …]} of one `helmholtz_boxes` launch."""
    out = {}
    for line in open(path):
        m = re.match(r"\| ε = (1e-\d)[^|]*\| ([^|]+) \|", line)
        if m:
            out[m.group(1)] = _expand(m.group(2))
    return out


def scans(args):
    """The stage `scans` (`helmholtz_calibrate --scan levels`, W1@16): per case and level the least
    degree within ε against the default's (`real`) and <rule>'s degree on that level, from the grid
    launch of the same case (the last of the directories holding it), as needed − the rule's, worst over
    the six ε (positive: the rule is short), then the counts short at ε and at ε/2."""
    rule, dirs = args[0], args[1:]
    grids = {}
    for d in dirs:
        for f in sorted(Path(d).glob("grid-w1-100000-n16-*.md")):
            m = _GRID.match(f.stem)
            if m:
                grids[(m.group(2), m.group(3), m.group(4))] = f
    rows, short = {}, {"real": [0, 0], rule: [0, 0]}
    total = 0
    for d in dirs:
        for f in sorted(Path(d).glob("scans-w1-100000-n16-*.md")):
            re_, im = re.match(r"scans-w1-100000-n16-([0-9.]+)-([0-9.]+)-", f.name).groups()
            by = {r: _levels(grids[(re_, im, r)]) for r in ("real", rule) if (re_, im, r) in grids}
            for line in open(f):
                if not line.startswith("point:"):
                    continue
                p = line.split()
                level, x, e, at_half, at_eps = int(p[4]), float(p[5]), p[6], int(p[7]), int(p[8])
                total += 1
                for r, levels in by.items():
                    q = levels[e][level]
                    short[r][0] += q < at_eps
                    short[r][1] += q < at_half
                    key = (float(re_), float(im), level)
                    row = rows.setdefault(key, {"x": x})
                    row[r] = max(row.get(r, -99), at_eps - q)
    print(f"| Re kD | Im kD | level | k a | real: needed − p | {rule}: needed − p |")
    print("| ---: | ---: | ---: | ---: | ---: | ---: |")
    for (re_, im, level), row in sorted(rows.items(), key=lambda c: (-c[0][0], c[0][1], c[0][2])):
        cells = [common.bold(f"{row[r]:+d}", row[r] > 0) if r in row else "–" for r in ("real", rule)]
        print(f"| {re_:g} | {im:g} | {level} | {row['x']:.3g} | " + " | ".join(cells) + " |")
    print()
    for r, (at_eps, at_half) in short.items():
        print(f"- {r}: short at ε on {at_eps} of {total} (level, ε) points, at ε/2 on {at_half}")


if __name__ == "__main__":
    modes = {"scans": scans, "cost": cost, "factor": factor, "summary": summary, "grid": grid, "misses": misses, "degrees": degrees}
    if len(sys.argv) < 3 or sys.argv[1] not in modes:
        sys.exit(__doc__)
    modes[sys.argv[1]](sys.argv[2:])
