#!/usr/bin/env python3
"""tools/helmholtz/cha-7d3-fit.py: the refit of Helmholtz CHA.7d3's cost model per level and kind
(docs/helmholtz/tasks/CHA.7d3.md, "Changes" and "Machine runs"; `tetraleaf_exec::cost::helmholtz::HelmholtzCosts`).

    python3 tools/helmholtz/cha-7d3-fit.py <helmholtz_accuracy --work --levels output>…

CHA.7d2's fit (`cha-7d2-fit.py`: its parser, its features, its weighted non-negative least squares, weights 1 /
seconds) with candidate terms per kind, each adopted by the plan's rule: per class and kind, on the fit set, the
measure Σ |modelled − measured| / Σ measured over the kind's rows, and for M2L over each family's rows apart (the
families share only RCR's constant; a time-weighted M2L measure is the matrix families' alone wherever they run); a
term is adopted when it lowers that measure by at least a quarter of
CHA.7d2's form's value on the same fit set (`ADOPT`), greedily, the best candidate first; a threshold K takes the
grid point of least error (the grid: the distinct degrees the fit set measured for that term, but the smallest).

The candidate terms (q = p + 1; Q the larger of a translation's two levels' q):
- M2M, L2L: `step` count Q³ [Q ≥ K] and `hinge` count max(0, Q³ − K³) on the regular translations (one of the two),
  `top_step` and `top_hinge` on the translations out of or into levels 0 and 1 (one of the two);
- M2L: `diagonal_step` d q² [q ≥ K] on a diagonal level's d diagonal pairs; `diagonal_cache` d q² [S ≥ K], S the
  level's signatures per node in units of q² values (its boxes with a V row times q²; added after the fit set's
  NEON outputs refuted the q step as the cause, before any verification run: the record); on a Batched level
  `batched_call` calls q⁴ (calls: one per rank with a V row on the level, here min(ranks, boxes with a V row): every
  rank holds boxes of the matrix levels of the fit set), `batched_box` boxes q⁴ and `batched_step` pairs q⁴ [q ≥ K];
  `dense_call`, `dense_box`, `dense_step` the same on Dense (and Classes). Each is a slot of its own.

The files are grouped by `common.cost_class` (`x86`, `neon`, `avx2`). AVX2 is x86's constants with its own P2P, and its
own P2M and L2P where x86's constants' measure on AVX2's rows exceeds 0.10 (the plan): fitted on its files alone, with
CHA.7d2's forms.

Prints per class the adopted terms with their K, the constants, per kind the measure under CHA.7d2's form and the
refitted one, per file the modelled over the measured seconds (summed over its rows; a file name read twice, two
launches, sums both), and (with ROWS=1) the rows' modelled over measured seconds. Python 3.9 standard library only.
"""

import importlib.util
import os
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import common  # noqa: E402

_spec = importlib.util.spec_from_file_location("cha_7d2_fit", HERE / "cha-7d2-fit.py")
base = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(base)

# A term is adopted when it lowers its kind's measure by this share of CHA.7d2's form's measure.
ADOPT = 0.25
# CASES=1: each case alike in the fit's weights and the measure, a comparison the record reports; the
# default is the plan's rule, time-weighted as CHA.7d2's.
CASES = os.environ.get("CASES", "0") != "0"
# AVX2 takes its own P2M or L2P when x86's measure on AVX2's rows exceeds this.
AVX2_OWN = 0.10
# The slots of candidate terms per part (a kind, or an M2L family): each slot adopts at most one of its variants.
SLOTS = {
    "M2M": {"regular": ("step", "hinge"), "top": ("top_step", "top_hinge")},
    "L2L": {"regular": ("step", "hinge"), "top": ("top_step", "top_hinge")},
    "M2L diagonal": {"diagonal_step": ("diagonal_step",), "diagonal_cache": ("diagonal_cache",)},
    "M2L batched": {"call": ("batched_call",), "box": ("batched_box",), "step": ("batched_step",)},
    "M2L dense": {"call": ("dense_call",), "box": ("dense_box",), "step": ("dense_step",)},
}
# The variants whose threshold K is fitted.
THRESHOLD = {"step", "hinge", "top_step", "top_hinge", "diagonal_step", "diagonal_cache", "batched_step", "dense_step"}


def ranks_of(path):
    """The ranks of an output (its first table row's `ranks × threads`, the ranks part)."""
    for table in common.tables(path):
        if "ranks × threads" in table.header and table.rows:
            return int(table.rows[0]["ranks × threads"].split("×")[0])
    raise SystemExit(f"{path}: no `ranks × threads` column")


class Row:
    """One (file, level, kind) row of the fit: its group, CHA.7d2's features, and what the candidates read."""

    def __init__(self, path, r, p, diagonal, waves, ranks):
        self.name = Path(path).name
        self.r = r
        got = base.features(r, p, diagonal, waves)
        self.group, self.base = got if got else (None, None)
        self.y = 1e9 * (r["seconds"] - (r["barriers"] if r["kind"] == "M2L" else 0.0))
        kind, level, count = r["kind"], r["level"], r["count"]
        self.kind = kind
        self.q = p[level] + 1
        self.top = False
        self.big = 0
        if kind in base.TRANSLATIONS:
            other = p.get(level + 1 if kind == "M2M" else level - 1, 0)
            self.big = max(p[level], other) + 1
            self.top = min(p[level], other) == 0 and self.big > 1
        self.count = count
        self.family = base.family(r["ran"]) if kind == "M2L" else None
        self.diagonal_pairs = 0.0
        if self.family == "diagonal":
            d, rcr = diagonal.get(level, (count, 0.0))
            total = d + rcr
            self.diagonal_pairs = count * (d / total if total else 1.0)
        self.calls = min(float(ranks), r["boxes"]) if r["boxes"] else float(ranks)

    def part(self):
        """The row's part: its kind, or for M2L `M2L <family>` (Classes with Dense)."""
        if self.kind != "M2L":
            return self.kind
        return "M2L " + ("dense" if self.family == "classes" else self.family)

    def signatures(self):
        """A diagonal level's signatures per node in units of q² values: its boxes with a V row (summed over the
        ranks; one node in the fit set) times q²."""
        return self.r["boxes"] * self.q**2

    def term(self, variant, k):
        """The candidate term's feature on this row (0 where it does not apply)."""
        big3 = self.big**3
        q4 = self.q**4
        if variant == "step":
            return self.count * big3 if not self.top and self.big > 1 and self.big >= k else 0.0
        if variant == "hinge":
            return self.count * max(0.0, big3 - k**3) if not self.top and self.big > 1 else 0.0
        if variant == "top_step":
            return self.count * big3 if self.top and self.big >= k else 0.0
        if variant == "top_hinge":
            return self.count * max(0.0, big3 - k**3) if self.top else 0.0
        if variant == "diagonal_step":
            return self.diagonal_pairs * self.q**2 if self.q >= k else 0.0
        if variant == "diagonal_cache":
            return self.diagonal_pairs * self.q**2 if self.family == "diagonal" and self.signatures() >= k else 0.0
        if variant == "batched_step":
            return self.count * q4 if self.family == "batched" and self.q >= k else 0.0
        if variant == "dense_step":
            return self.count * q4 if self.family in ("dense", "classes") and self.q >= k else 0.0
        if variant == "batched_call":
            return self.calls * q4 if self.family == "batched" else 0.0
        if variant == "batched_box":
            return self.r["boxes"] * q4 if self.family == "batched" else 0.0
        if variant == "dense_call":
            return self.calls * q4 if self.family in ("dense", "classes") else 0.0
        if variant == "dense_box":
            return self.r["boxes"] * q4 if self.family in ("dense", "classes") else 0.0
        raise ValueError(variant)

    def features(self, terms):
        """CHA.7d2's features plus the adopted terms', each keyed `<variant>` (K in `terms`)."""
        f = dict(self.base)
        for variant, k in terms:
            x = self.term(variant, k)
            if x:
                f[variant] = x
        return f


def rows_of(paths):
    out = []
    for path in paths:
        rows, diagonal, waves = base.read(path)
        p = base.degrees(rows)
        ranks = ranks_of(path)
        mine = []
        for r in rows:
            row = Row(path, r, p, diagonal, waves, ranks)
            if r["count"] <= 0 or row.y <= 0 or row.group is None:
                continue
            mine.append(row)
        totals = defaultdict(float)
        for row in mine:
            totals[row.part()] += row.y
        for row in mine:
            row.file_total = totals[row.part()]
        out.extend(mine)
    return out


def measure(rows, params, terms):
    """Σ |modelled − measured| / Σ measured over `rows` together (time-weighted, CHA.7d2's and the plan's); under
    CASES per file, then the mean over the files (each case alike)."""
    if not CASES:
        y = sum(r.y for r in rows)
        d = sum(abs(base.model(params, r.features(terms)) - r.y) for r in rows)
        return d / y if y else 0.0
    by_file = defaultdict(lambda: [0.0, 0.0])
    for r in rows:
        by_file[r.name][0] += r.y
        by_file[r.name][1] += abs(base.model(params, r.features(terms)) - r.y)
    values = [d / y for y, d in by_file.values() if y]
    return sum(values) / len(values) if values else 0.0


def weighted_fit(rows, terms):
    """CHA.7d2's non-negative weighted least squares, weights 1 / seconds, and under CASES also 1 / the row's part's
    seconds in its file (each case alike)."""
    equations = [(r.features(terms), r.y, 1.0 / r.y / (r.file_total if CASES else 1.0)) for r in rows]
    names = sorted({k for f, _, _ in equations for k in f})
    active = list(names)
    while active:
        scale = {k: max((abs(f.get(k, 0.0)) for f, _, _ in equations), default=1.0) or 1.0 for k in active}
        m = [[0.0] * len(active) for _ in active]
        v = [0.0] * len(active)
        for f, y, w in equations:
            row = [f.get(k, 0.0) / scale[k] for k in active]
            for i, xi in enumerate(row):
                v[i] += w * xi * y
                for j, xj in enumerate(row):
                    m[i][j] += w * xi * xj
        x = base.solve(m, v)
        if x is None:
            unused = [k for k in active if all(f.get(k, 0.0) == 0.0 for f, _, _ in equations)]
            active.remove(unused[0] if unused else active[-1])
            continue
        values = {k: xi / scale[k] for k, xi in zip(active, x)}
        negative = [k for k in active if values[k] < 0.0]
        if not negative:
            return {k: values.get(k, 0.0) for k in names}
        active.remove(min(negative, key=lambda k: values[k] * scale[k]))
    return {k: 0.0 for k in names}


def fit_terms(rows, terms):
    params = weighted_fit(rows, terms)
    return params, measure(rows, params, terms)


def grid(rows, variant):
    """The thresholds a variant tries: the distinct degrees its rows measured, but the smallest."""
    if variant not in THRESHOLD:
        return [0]
    if variant == "diagonal_step":
        values = sorted({r.q for r in rows if r.family == "diagonal"})
    elif variant == "diagonal_cache":
        values = sorted({r.signatures() for r in rows if r.family == "diagonal"})
    elif variant == "batched_step":
        values = sorted({r.q for r in rows if r.family == "batched"})
    elif variant == "dense_step":
        values = sorted({r.q for r in rows if r.family in ("dense", "classes")})
    elif variant.startswith("top"):
        values = sorted({r.big for r in rows if r.top})
    else:
        values = sorted({r.big for r in rows if r.kind in base.TRANSLATIONS and not r.top and r.big > 1})
    return values[1:]


def select(rows, group):
    """Greedy adoption by the rule, per part of the group (the M2L families apart: their rows share only RCR's
    constant), the constants fitted jointly on the group's rows; returns (terms, params, [(part, measured s, measure
    under CHA.7d2's form, refitted measure, adopted, log)])."""
    terms, parts = [], []
    for part in sorted({r.part() for r in rows}):
        mine = [r for r in rows if r.part() == part]
        _, first = fit_terms_on(rows, mine, terms)
        current, adopted, log = first, [], []
        slots = dict(SLOTS.get(part, {}))
        while slots:
            best = None
            for slot, variants in slots.items():
                for variant in variants:
                    for k in grid(mine, variant):
                        _, m = fit_terms_on(rows, mine, terms + [(variant, k)])
                        if best is None or m < best[0]:
                            best = (m, slot, variant, k)
            if best is None:
                break
            m, slot, variant, k = best
            ok = current - m >= ADOPT * first
            log.append(f"{variant}@{k}: {current:.4f} → {m:.4f} ({'adopted' if ok else 'not adopted'})")
            if not ok:
                break
            terms.append((variant, k))
            adopted.append((variant, k))
            current = m
            del slots[slot]
        parts.append([part, sum(r.y for r in mine) / 1e9, first, current, adopted, log])
    params, _ = fit_terms(rows, terms)
    for entry in parts:
        entry[3] = measure([r for r in rows if r.part() == entry[0]], params, terms)
    return terms, params, parts


def fit_terms_on(rows, mine, terms):
    """The constants fitted on `rows` with `terms`, and the measure on `mine`."""
    params = weighted_fit(rows, terms)
    return params, measure(mine, params, terms)


def report(cls, rows, results):
    print(f"## Class {cls}: {', '.join(sorted({r.name for r in rows}))}")
    print()
    print("| part | measured s | CHA.7d2's form | refitted | terms adopted | the candidates' steps |")
    print("| --- | ---: | ---: | ---: | --- | --- |")
    for group, (terms, params, parts) in sorted(results.items()):
        for part, y, first, current, adopted, log in parts:
            names = ", ".join(f"{v} K = {k}" if v in THRESHOLD else v for v, k in adopted) or "–"
            print(f"| {part} | {y:.4f} | {first:.3f} | {current:.3f} | {names} | {'; '.join(log) or '–'} |")
    print()
    print("Constants (ns):")
    for group, (terms, params, _parts) in sorted(results.items()):
        print(f"- {group}: " + ", ".join(f"{k} {v:.6g}" for k, v in sorted(params.items())))
    print()
    print("| file | modelled / measured, Σ | M2L modelled / measured | translations modelled / measured |")
    print("| --- | ---: | ---: | ---: |")
    sums = defaultdict(lambda: [0.0] * 6)
    for r in rows:
        terms, params, _parts = results[r.group]
        fitted = base.model(params, r.features(terms))
        entry = sums[r.name]
        entry[0] += r.y
        entry[1] += fitted
        if r.kind == "M2L":
            entry[2] += r.y
            entry[3] += fitted
        if r.kind in base.TRANSLATIONS:
            entry[4] += r.y
            entry[5] += fitted
    for name, (y, f, my, mf, ty, tf) in sorted(sums.items()):
        m = f"{mf / my:.3f}" if my else "–"
        t = f"{tf / ty:.3f}" if ty else "–"
        print(f"| {name} | {f / y:.3f} | {m} | {t} |")
    print()
    if os.environ.get("ROWS"):
        print("| file | level | p | ran | kind | count | measured s | modelled s | modelled / measured |")
        print("| --- | ---: | ---: | --- | --- | ---: | ---: | ---: | ---: |")
        for r in rows:
            terms, params, _parts = results[r.group]
            fitted = base.model(params, r.features(terms))
            print(
                f"| {r.name} | {r.r['level']} | {r.r['p']} | {r.r['ran']} | {r.kind} | {r.count:.0f} "
                f"| {r.y / 1e9:.6f} | {fitted / 1e9:.6f} | {fitted / r.y:.3f} |"
            )
        print()


def main(paths):
    by_class = defaultdict(list)
    for path in paths:
        by_class[common.cost_class(path)].append(path)
    fitted = {}
    for cls in ("x86", "neon"):
        if not by_class.get(cls):
            continue
        rows = rows_of(by_class[cls])
        groups = sorted({r.group for r in rows})
        results = {g: select([r for r in rows if r.group == g], g) for g in groups}
        fitted[cls] = results
        report(cls, rows, results)
    if by_class.get("avx2"):
        rows = rows_of(by_class["avx2"])
        print(f"## Class avx2: {', '.join(sorted({r.name for r in rows}))}")
        print()
        print("x86's constants but P2P, and P2M and L2P where x86's measure on these rows exceeds "
              f"{AVX2_OWN} (CHA.7d2's forms, fitted on these rows alone):")
        print()
        print("| kind | measured s | x86's constants | own constants | taken | own constants (ns) |")
        print("| --- | ---: | ---: | ---: | --- | --- |")
        x86 = fitted.get("x86", {})
        for group in ("P2P", "P2M", "L2P"):
            g = [r for r in rows if r.group == group]
            if not g:
                continue
            own, own_m = fit_terms(g, [])
            x = x86.get(group)
            x86_m = measure(g, x[1], x[0]) if x else float("nan")
            taken = "own" if group == "P2P" or not x or x86_m > AVX2_OWN else "x86's"
            values = ", ".join(f"{k} {v:.6g}" for k, v in sorted(own.items()))
            y = sum(r.y for r in g) / 1e9
            print(f"| {group} | {y:.4f} | {x86_m:.3f} | {own_m:.3f} | {taken} | {values} |")
        print()


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    main(sys.argv[1:])
