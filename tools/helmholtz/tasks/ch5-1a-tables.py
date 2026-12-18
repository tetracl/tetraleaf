#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch5-1a-tables.py: the tables of Helmholtz CH5.1a's report
(tetraleaf-validate/results/helmholtz-ch5-1a.md) from the outputs of tools/helmholtz/tasks/ch5-1a-runs.sh.

    python3 tools/helmholtz/tasks/ch5-1a-tables.py grid <dir>     # the grid and W2, per case
    python3 tools/helmholtz/tasks/ch5-1a-tables.py misses <dir>   # every run outside ε or the 100 ε box
    python3 tools/helmholtz/tasks/ch5-1a-tables.py pruning <dir>  # pruning on against off

Each launch ran every ε with the library's pruning (label `… pruning default (n pruned)`) and then
with pruning off (`… defaults`); the regimes come from the `- regimes, …` lines. ℓ2 is §9.1's
relative ℓ2 at the samples, the box the worst box of the deepest level over ε (`helmholtz_boxes`).
Python 3.9 standard library only.
"""

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

_NAME = re.compile(r"^(grid-w1|w2)-([0-9.]+)-([0-9.]+)-(random|constant)-(.+)$")
_PRUNED = re.compile(r"\((\d+) pruned\)")
EPS = ["1e-3", "1e-4", "1e-5", "1e-6", "1e-7", "1e-8"]


def launches(d):
    """[(tree, re, im, density, class, path)] in the grid's order."""
    out = []
    for f in Path(d).glob("*.md"):
        m = _NAME.match(f.stem)
        if m:
            tree = "W1" if m.group(1) == "grid-w1" else "W2"
            out.append((tree, float(m.group(2)), float(m.group(3)), m.group(4), m.group(5), f))
    return sorted(out, key=lambda c: (c[0], c[3], c[1], c[2]))


def pairs(path):
    """{ε: (on, off, n pruned, regimes on, regimes off)} of one launch."""
    regimes = common.boxes_regimes(path)
    on, off = {}, {}
    for r in common.boxes_runs(path):
        m = _PRUNED.search(r.label)
        if m:
            key = r.label[: m.start()].strip()
            on[r.eps] = (r, int(m.group(1)), regimes.get(key, "?"))
        else:
            off[r.eps] = (r, regimes.get(r.label, "?"))
    return {e: (on[e][0], off[e][0], on[e][1], on[e][2], off[e][1]) for e in on if e in off}


def worst(r):
    """(ℓ2 φ, ℓ2 ∇φ, box φ, box ∇φ), the ℓ2 over ε."""
    e = float(r.eps)
    return (r.s91[0] / e, r.s91[1] / e, r.worst[0], r.worst[1])


def grid(d):
    print("| tree | density | Re kD | Im kD | pruned levels (10⁻³ … 10⁻⁸) | regimes at 10⁻³, 10⁻⁶, 10⁻⁸ "
          "| worst ℓ2 / ε φ, ∇φ | worst box / ε φ, ∇φ | at ε |")
    print("| --- | --- | ---: | ---: | --- | --- | --- | --- | --- |")
    for tree, re_, im, density, _, f in launches(d):
        p = pairs(f)
        if not p:
            print(f"| {tree} | {density} | {re_:g} | {im:g} | – | – | – | – | no output |")
            continue
        pruned = ", ".join(str(p[e][2]) if e in p else "–" for e in EPS)
        regimes = ", ".join(p[e][3] if e in p else "–" for e in ["1e-3", "1e-6", "1e-8"])
        w = {e: worst(v[0]) for e, v in p.items()}
        l2 = max(w.values(), key=lambda x: max(x[0], x[1]))
        bx = max(w.values(), key=lambda x: max(x[2], x[3]))
        at = max(w, key=lambda e: max(w[e][1], w[e][0], w[e][3] / 100, w[e][2] / 100))
        cell_l2 = common.bold(f"{l2[0]:.3g}, {l2[1]:.3g}", max(l2[0], l2[1]) > 1)
        cell_bx = common.bold(f"{bx[2]:.3g}, {bx[3]:.3g}", max(bx[2], bx[3]) > 100)
        print(f"| {tree} | {density} | {re_:g} | {im:g} | {pruned} | {regimes} | {cell_l2} | {cell_bx} "
              f"| {at} |")


def misses(d):
    print("| tree | density | Re kD | Im kD | ε | degrees | regimes | ℓ2 / ε φ, ∇φ (pruned) | off "
          "| box / ε φ, ∇φ (pruned) | off |")
    print("| --- | --- | ---: | ---: | --- | --- | --- | --- | --- | --- | --- |")
    for tree, re_, im, density, _, f in launches(d):
        for e, (on, off, _, reg, _) in sorted(pairs(f).items(), key=lambda x: -float(x[0])):
            a, b = worst(on), worst(off)
            if max(a[0], a[1]) > 1 or max(a[2], a[3]) > 100:
                print(f"| {tree} | {density} | {re_:g} | {im:g} | {e} | {on.p} | {reg} | {a[0]:.3g}, {a[1]:.3g} "
                      f"| {b[0]:.3g}, {b[1]:.3g} | {a[2]:.3g}, {a[3]:.3g} | {b[2]:.3g}, {b[3]:.3g} |")


def pruning(d):
    runs = vpruned = same = 0
    ratio = [1.0, 1.0]
    worst_pruned = (0.0, None)
    for tree, re_, im, density, _, f in launches(d):
        for e, (on, off, n, reg, reg_off) in pairs(f).items():
            runs += 1
            a, b = worst(on), worst(off)
            same += a == b
            if n >= 3:  # a level with V pairs (level 2 or finer) pruned
                vpruned += 1
                m = max(a[0], a[1], a[2] / 100, a[3] / 100)
                if m > worst_pruned[0]:
                    worst_pruned = (m, f"{tree} {density} {re_:g} + {im:g}i at {e}")
            for i, (x, y) in enumerate([(max(a[0], a[1]), max(b[0], b[1])), (max(a[2], a[3]), max(b[2], b[3]))]):
                if y > 0:
                    ratio[i] = max(ratio[i], x / y)
            assert "D" not in reg_off, (f, e, reg_off)
            assert reg.count("D") == n, (f, e, reg, n)
    print(f"- runs (case × ε): {runs}; the four printed errors the same with pruning on and off: {same}")
    print(f"- runs with a level holding V pairs pruned (n ≥ 3): {vpruned}; the largest of their ℓ2 / ε and "
          f"box / (100 ε): {worst_pruned[0]:.3g} ({worst_pruned[1]})")
    print(f"- the largest ratio on / off: ℓ2 {ratio[0]:.4f}, worst box {ratio[1]:.4f}")
    print("- every pruned run's regimes D on exactly its pruned levels; no D with pruning off")


if __name__ == "__main__":
    if len(sys.argv) != 3 or sys.argv[1] not in ("grid", "misses", "pruning"):
        sys.exit(__doc__)
    {"grid": grid, "misses": misses, "pruning": pruning}[sys.argv[1]](sys.argv[2])
