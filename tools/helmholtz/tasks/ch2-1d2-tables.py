#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch2-1d2-tables.py: the report tables of Helmholtz CH2.1d2, Yukawa's exponential
M2L (docs/helmholtz/tasks/CH2.1d2.md), from the outputs of `tools/helmholtz/tasks/ch2-1d2-runs.sh`.

    python3 tools/helmholtz/tasks/ch2-1d2-tables.py accuracy <dir>   # the 114 cases, PlaneWave ÷ Rotation
    python3 tools/helmholtz/tasks/ch2-1d2-tables.py summary <dir>    # the ratios' counts and the misses
    python3 tools/helmholtz/tasks/ch2-1d2-tables.py worst <dir>      # the worst cases' errors and box bound
    python3 tools/helmholtz/tasks/ch2-1d2-tables.py compare <before> <after>   # CH2.1d2b: the ratios before and after
    python3 tools/helmholtz/tasks/ch2-1d2-tables.py selftest

`accuracy` and `summary` read the `acc-*.md` launches (`helmholtz_accuracy --m2l rotation,planewave`:
each ε a Rotation row, then a PlaneWave row); `worst` the `worst-*.md` launches (`helmholtz_boxes
--m2l defaults,planewave`). Python 3.9 standard library only; on `common.py` (Helmholtz CHA.10a).
"""

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

# The PlaneWave ratio of CH6.1's acceptance.
RATIO = 1.1
# The worst box's bound of §9.1, in units of ε.
BOX_BOUND = 100.0

_WAVES = re.compile(r"planewave ([0-9]+:i[0-9](?:,[0-9]+:i[0-9])*)")


def waves(m2l):
    """The levels with waves of a PlaneWave row's M2L cell (`2:i2,3:i2`), or `–`."""
    m = _WAVES.search(m2l or "")
    return m.group(1) if m else "–"


def pairs(path):
    """(Rotation row, PlaneWave row) per ε of one `helmholtz_accuracy` launch, in order: the
    example prints each ε's Rotation run, then its PlaneWave run (whose M2L cell reads `rotation`
    where no level lies in the tables, so the rows pair by position)."""
    rows = common.accuracy_rows(path)
    assert len(rows) % 2 == 0, f"{path}: {len(rows)} rows"
    out = []
    for rot, pw in zip(rows[::2], rows[1::2]):
        assert rot["ε"] == pw["ε"] and rot["M2L"].startswith("rotation"), path
        out.append((rot, pw))
    return out


def cases(directory):
    """Every case: (launch, ε, workload, kD, waves, Rotation [φ, ∇φ], PlaneWave [φ, ∇φ], ratio [φ,
    ∇φ]); a ratio None where Rotation's error is 0 (no gradients)."""
    out = []
    for path in sorted(Path(directory).glob("acc-*.md")):
        for rot, pw in pairs(path):
            a = [common.number(rot["φ"]), common.number(rot["∇φ"])]
            b = [common.number(pw["φ"]), common.number(pw["∇φ"])]
            ratio = [y / x if x else None for x, y in zip(a, b)]
            out.append((path.stem, pw["ε"], pw["Workload"], pw["kD"], waves(pw["M2L"]), a, b, ratio))
    return out


def fmt(x, spec=".2e"):
    return "–" if x is None else format(x, spec)


def accuracy(directory):
    print("| launch | workload | κD | ε | levels with waves | Rotation φ, ∇φ | PlaneWave φ, ∇φ | ÷ Rotation |")
    print("| --- | --- | --- | --- | --- | --- | --- | --- |")
    for launch, eps, workload, kd, w, a, b, ratio in cases(directory):
        r = "/".join(common.bold(fmt(x, ".3f"), x is not None and x > RATIO) for x in ratio)
        print(f"| {launch} | {workload} | {kd} | {eps} | {w} | {fmt(a[0])}, {fmt(a[1])} | "
              f"{fmt(b[0])}, {fmt(b[1])} | {r} |")


def summary(directory):
    found = cases(directory)
    with_waves = [c for c in found if c[4] != "–"]
    ratios = [max(x for x in c[7] if x is not None) for c in with_waves]
    over = [c for c, r in zip(with_waves, ratios) if r > RATIO]
    within = [c for c in found if all(x is None or x <= float(c[1]) for x in c[6])]
    print(f"cases {len(found)}, with waves {len(with_waves)}, PlaneWave within ε {len(within)}")
    if ratios:
        print(f"÷ Rotation: largest {max(ratios):.3f}, geometric mean {common.gmean(ratios):.3f}, "
              f"above {RATIO} {len(over)}")
    for c in over:
        eps = float(c[1])
        print(f"  {c[0]} ε = {c[1]}: waves {c[4]}, PlaneWave φ {fmt(c[6][0])} ({c[6][0] / eps:.1e} ε), "
              f"∇φ {fmt(c[6][1])}; Rotation {fmt(c[5][0])}, {fmt(c[5][1])}; ratio "
              f"{'/'.join(fmt(x, '.3f') for x in c[7])}")


def worst(directory):
    print("| launch | ε | defaults: §9.1 φ, ∇φ | worst box / ε | PlaneWave: §9.1 φ, ∇φ | worst box / ε "
          "| ÷ defaults |")
    print("| --- | --- | --- | --- | --- | --- | --- |")
    for path in sorted(Path(directory).glob("worst-*.md")):
        runs = common.boxes_runs(path)
        by = {}
        for r in runs:
            setting = r.label.split(",")[1].strip() if "," in r.label else r.label
            by.setdefault(r.eps, {}).setdefault(setting, r)
        for eps, s in by.items():
            d, p = s.get("defaults"), s.get("PlaneWave")
            if d is None or p is None:
                continue
            # `helmholtz_boxes` prints the worst box over ε already.
            wd, wp = max(d.worst), max(p.worst)
            ratio = [y / x if x else None for x, y in zip(d.s91, p.s91)]
            r = "/".join(common.bold(fmt(x, ".3f"), x is not None and x > RATIO) for x in ratio)
            print(f"| {path.stem} | {eps} | {fmt(d.s91[0])}, {fmt(d.s91[1])} | {wd:.1f} | "
                  f"{fmt(p.s91[0])}, {fmt(p.s91[1])} | {common.bold(f'{wp:.1f}', wp > BOX_BOUND)} | {r} |")


def ratios(directory):
    """{(launch, ε): (waves, ratio [φ, ∇φ])} of the cases with waves."""
    return {(c[0], c[1]): (c[4], c[7]) for c in cases(directory) if c[4] != "–"}


def compare(before, after):
    """Helmholtz CH2.1d2b: each case above RATIO before or after, its levels with waves and ratio
    in each (the same launches of `accuracy`, before and after a change)."""
    a, b = ratios(before), ratios(after)
    print("| launch | ε | before: levels with waves | ÷ Rotation | after: levels with waves | ÷ Rotation |")
    print("| --- | --- | --- | --- | --- | --- |")
    worst = lambda r: max(x for x in r if x is not None)
    for key in sorted(set(a) | set(b)):
        ra, rb = a.get(key), b.get(key)
        if not any(r is not None and worst(r[1]) > RATIO for r in (ra, rb)):
            continue
        cell = lambda r: ("–", "–") if r is None else (r[0], "/".join(
            common.bold(fmt(x, ".3f"), x is not None and x > RATIO) for x in r[1]))
        (wa, xa), (wb, xb) = cell(ra), cell(rb)
        print(f"| {key[0]} | {key[1]} | {wa} | {xa} | {wb} | {xb} |")


def selftest():
    assert waves("planewave 2:i2,3:i2 (126 MB; …)/vcost") == "2:i2,3:i2"
    assert waves("rotation/vcost") == "–"
    assert fmt(None) == "–" and fmt(1.5, ".3f") == "1.500"
    print("selftest passed")


def main():
    if len(sys.argv) == 2 and sys.argv[1] == "selftest":
        selftest()
        return
    if len(sys.argv) == 4 and sys.argv[1] == "compare":
        compare(sys.argv[2], sys.argv[3])
        return
    if len(sys.argv) != 3 or sys.argv[1] not in ("accuracy", "summary", "worst"):
        sys.exit(__doc__)
    {"accuracy": accuracy, "summary": summary, "worst": worst}[sys.argv[1]](sys.argv[2])


if __name__ == "__main__":
    main()
