#!/usr/bin/env python3
"""tools/helmholtz/tasks/group-d-fit.py: Helmholtz group D's CHA.7d4 (Yukawa's cost model per class, docs/helmholtz/tasks/group-d.md,
D-6): CHA.7d3's fit (`cha-7d3-fit.py`: its rows, terms and selection) on the `fit-*` outputs of `group-d-runs.sh fit`, then on
the held-out `ver-*` outputs the measure Σ |modelled − measured| / Σ measured per part and over all parts, for the refitted
constants and for the constants the runs were made with (the harness's own "modelled s" column of "Work per level and kind":
the complex path's `HelmholtzCosts`, which Yukawa took before CHA.7d4).

    python3 tools/helmholtz/tasks/group-d-fit.py <dir>…

Each directory holds one class's `fit-*.md` and `ver-*.md` (`common.cost_class`: x86 and NEON; AVX2's `*-avx2-*` files are
P2P's alone, evaluated with x86's constants and its own P2P). The waves' rows are left out of the fit and of both measures:
their terms stay the complex path's (the record's deviation), and two such rows against three wave terms make the solve
singular, whose fallback in `cha-7d3-fit.py` then drops the last-named term, Rotation's (NEON, 2026-12-18). Python 3.9 standard
library only.
"""

import importlib.util
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))
import common  # noqa: E402

_spec = importlib.util.spec_from_file_location("cha_7d3_fit", HERE / "cha-7d3-fit.py")
fit = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(fit)
# The translations' candidates are the forms `HelmholtzCosts::translation` expresses (CHA.7d3's hinges): NEON's fit
# otherwise adopts the regular step at Q ≥ 20 (M2M 0.070 → 0.049, L2L 0.057 → 0.040), a term the model has not.
for _kind in ("M2M", "L2L"):
    fit.SLOTS[_kind] = {"regular": ("hinge",), "top": ("top_hinge",)}


def harness_modelled(path):
    """{(level, kind): (modelled s, measured s)} of an output's "Work per level and kind" (the run's constants)."""
    t = common.find_table(common.tables(path), heading="Work per level and kind")
    out = {}
    for r in t.rows if t else []:
        if r.get("ran", "").startswith("planewave"):
            continue
        m, s = common.number(r.get("modelled s")), common.number(r.get("seconds"))
        if m is None or s is None:
            continue
        key = (r["level"], r["kind"])
        a, b = out.get(key, (0.0, 0.0))
        out[key] = (a + m, b + s)
    return out


def waveless(rows):
    """The rows but the waves' (their terms the complex path's; see the module's docs)."""
    return [r for r in rows if r.part() != "M2L waves"]


def main(dirs):
    for d in dirs:
        fits = sorted(str(p) for p in Path(d).glob("fit-*.md") if "-avx2-" not in p.name)
        vers = sorted(str(p) for p in Path(d).glob("ver-*.md") if "-avx2-" not in p.name)
        if not fits or not vers:
            continue
        cls = common.cost_class(fits[0])
        rows = waveless(fit.rows_of(fits))
        groups = sorted({r.group for r in rows})
        results = {g: fit.select([r for r in rows if r.group == g], g) for g in groups}
        held = waveless(fit.rows_of(vers))
        print(f"## {cls}: refitted on {len(fits)} outputs, held out {len(vers)}")
        print()
        print("| part | measured s | the runs' constants | refitted |")
        print("| --- | ---: | ---: | ---: |")
        total = [0.0, 0.0, 0.0]
        # The runs' constants per part, from the harness's columns, summed over the held-out files' rows of that part.
        runs = defaultdict(lambda: [0.0, 0.0])
        for path in vers:
            for (_level, kind), (m, s) in harness_modelled(path).items():
                runs[kind][0] += abs(m - s)
                runs[kind][1] += s
        for g in groups:
            if g not in results:
                continue
            terms, params = results[g][0], results[g][1]
            hg = [r for r in held if r.group == g]
            if not hg:
                continue
            y = sum(r.y for r in hg)
            d = sum(abs(fit.base.model(params, r.features(terms)) - r.y) for r in hg)
            kind = g.split()[0]
            rd, ry = runs.get(kind, [0.0, 0.0])
            old = rd / ry if ry else float("nan")
            print(f"| {g} | {y / 1e9:.4f} | {old:.3f} | {d / y:.3f} |")
            total[0] += y
            total[1] += d
        rd = sum(v[0] for v in runs.values())
        ry = sum(v[1] for v in runs.values())
        print(f"| **all** | {total[0] / 1e9:.4f} | {rd / ry:.3f} | {total[1] / total[0]:.3f} |")
        print()


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    main(sys.argv[1:])
