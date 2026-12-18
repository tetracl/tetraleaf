#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch2-1d3c1-tables.py: the tables of Helmholtz CH2.1d3c1's report (Yukawa's near-rule
constants; docs/helmholtz/tasks/CH2.1d3c1.md), from the outputs of `ch2-1d3c1-runs.sh` (one
`helmholtz_accuracy` launch per file, its `--levels` tables).

    python3 tools/helmholtz/tasks/ch2-1d3c1-tables.py fit <dir>
    python3 tools/helmholtz/tasks/ch2-1d3c1-tables.py potential <dir>
    python3 tools/helmholtz/tasks/ch2-1d3c1-tables.py time <dir>
    python3 tools/helmholtz/tasks/ch2-1d3c1-tables.py accuracy <dir>
    python3 tools/helmholtz/tasks/ch2-1d3c1-tables.py worst <before-dir> <dir>

- `fit` (the `calibrate` stage): CH4.0d2's and CH4.0d3's methods on Yukawa (the W and X constants from
  the Rotation and Batched launches alone: a raised wave level runs its leaf operators below its p_w). Per (tree, κD, ε, M2L,
  order), the launch with every V pair between leaves converted (`inf`) against the rule off (`off`),
  level by level ("Near pairs"): the M2L's thread time saved per V pair removed and the P2P's thread time
  per near interaction added (seconds × threads over the counts), the medians over the levels with at
  least `MIN_PAIRS` pairs removed per (M2L, degree as run); the waves' per-pair figure from the levels
  whose pairs all converted (the level's waves go too). Fits: Rotation a + b (p + 1)³ and Batched
  b (p + 1)⁴ by least squares relative to the medians, the waves b (p_w + 1)² likewise, the P2P the
  median over every row with at least `MIN_INTERACTIONS` interactions added. Then from "Leaf operators"
  (the W and X rule off in every launch) the thread-ns per P2L and M2P interaction per level with at least
  `MIN_INTERACTIONS` of the kind, medians per degree, a + b (p + 1)² fitted alike; the P2P per
  interaction of the off launches beside. `YukawaM2lCosts`' per-pair parts (a mirror, `M2L_COSTS`) and
  the complex path's constants (`COMPLEX`) are printed beside.
- `potential` (the `potential` stage and `calibrate`'s matching launches): the P2P's thread-ns per
  interaction without gradients over with them, per case.
- `time`: per case, the defaults with Yukawa's constants (`machine`) over the complex path's (`complex`):
  the evaluation and the build plus one evaluation, each the mean of the a and b launches; geometric
  means by ε and in all, and apart where the pairs converted differ and where they are the same (whose
  spread is the launches' noise); the largest; the cases above `TIME_NAMED` in bold, with the near pairs
  converted under each; then the errors under Yukawa's constants over the complex path's.
- `accuracy`: CH2.1b's 114 cases, the near rules of the cost model (`/vcost/wxcost`) against the rules
  off: within ε, the ratio of the errors (φ and ∇φ), above `NEAR_ERROR_BOUND` named.
- `worst`: `helmholtz_boxes --m2l defaults` before (an earlier task's `worst`) and after: the errors over
  ε and the worst box.

On `tools/helmholtz/common.py`; Python 3.9 standard library only.
"""

import math
import re
import statistics
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

LAUNCH = re.compile(
    r"(?P<stage>cal|pot|time|large)-(?P<tree>.+)-(?P<kappa>[0-9.]+)-(?P<eps>1e-\d+)-"
    r"(?P<setting>rotation-off|rotation-inf|batched-fused-off|batched-fused-inf|planewave-off|"
    r"planewave-inf|machine|complex)-(?P<order>[ab])\.md"
)

MIN_PAIRS = 100
MIN_INTERACTIONS = 1e5
TIME_NAMED = 1.05
NEAR_ERROR_BOUND = 1.1

# The complex path's constants (tetraleaf_exec::helmholtz::{V_COSTS_*, WX_COSTS_*}): P2P ns, Rotation
# [a, b], Batched b, waves b; M2P [a, b], P2L [a, b].
COMPLEX = {
    "x86": (6.5, (800.0, 6.0), 0.25, 30.0, (274.0, 26.4), (339.0, 7.85)),
    "neon": (14.0, (600.0, 2.5), 0.07, 6.0, (0.0, 20.2), (129.0, 5.67)),
}

# Mirror of tetraleaf_exec::helmholtz::YUKAWA_M2L_COSTS_* (CH2.1d3b): Rotation [a, b, c] of
# t a q² + P (b + c q³) and Batched [a, b, c, d] of q⁴ (P (a + b / max(m̂, ½)) + c t + 316 d), in
# thread-ns; their per-pair parts b + c q³ and q⁴ (a + b / m̂).
M2L_COSTS = {
    "avx512": ((426.9, 1257.0, 4.391), (0.1277, 0.7409, 1.885, 1.439)),
    "neon": ((276.4, 266.1, 1.401), (0.07909, 0.264, 3.354, 1.056)),
}


def launches(directory, stages):
    """Every launch of `stages` in `directory`: (match dict, path)."""
    out = []
    for path in sorted(Path(directory).glob("*.md")):
        m = LAUNCH.fullmatch(path.name)
        if m and m["stage"] in stages:
            out.append((m.groupdict(), path))
    return out


def level_rows(found, heading):
    """A table's per-level rows (not Σ) by level."""
    t = common.find_table(found, heading=heading)
    return {r["level"]: r for r in (t.rows if t else []) if r.get("level") not in (None, "Σ")}


def sum_row(found, heading):
    t = common.find_table(found, heading=heading)
    for r in t.rows if t else []:
        if r.get("level") == "Σ":
            return r
    return None


def mean(values):
    values = [v for v in values if v is not None]
    return sum(values) / len(values) if values else None


def fit_linear(points, power):
    """a + b x^power by least squares relative to y over `points` [(p, y)], x = p + 1."""
    s11 = s12 = s22 = r1 = r2 = 0.0
    for p, y in points:
        u, v = 1.0 / y, (p + 1) ** power / y
        s11, s12, s22, r1, r2 = s11 + u * u, s12 + u * v, s22 + v * v, r1 + u, r2 + v
    det = s11 * s22 - s12 * s12
    if not points or abs(det) < 1e-300:
        return None
    return ((r1 * s22 - r2 * s12) / det, (s11 * r2 - s12 * r1) / det)


def fit_scale(points, power):
    """b x^power by least squares relative to y, x = p + 1."""
    num = sum((p + 1) ** power / y for p, y in points)
    den = sum(((p + 1) ** power / y) ** 2 for p, y in points)
    return num / den if den else None


def show(values):
    return "–" if not values else f"{statistics.median(values):.2f} ({min(values):.2f}–{max(values):.2f})"


def fit(directory):
    """`fit`: the V and the W and X constants of one machine's `calibrate` launches."""
    pairs = defaultdict(dict)  # (tree, kappa, eps, m2l, order) -> {"off": path, "inf": path}
    klass = None
    for m, path in launches(directory, {"cal"}):
        m2l, near = m["setting"].rsplit("-", 1)
        pairs[(m["tree"], m["kappa"], m["eps"], m2l, m["order"])][near] = path
        klass = klass or common.machine_class(path)
    saved = defaultdict(list)  # (m2l, p) -> µs saved per pair removed
    whole = defaultdict(list)  # waves: levels whose pairs all converted
    p2p_added = []
    rows = 0
    for (tree, kappa, eps, m2l, order), runs in sorted(pairs.items()):
        if "off" not in runs or "inf" not in runs:
            continue
        off, on = common.tables(runs["off"]), common.tables(runs["inf"])
        near_off, near_on = level_rows(off, "Near pairs"), level_rows(on, "Near pairs")
        m2l_on = level_rows(on, "M2L per level")
        for level, a in near_off.items():
            b = near_on.get(level)
            if b is None:
                continue
            t = common.rank_threads(a)
            removed = common.number(a["V pairs"], 0) - common.number(b["V pairs"], 0)
            added = common.number(b["near interactions"], 0) - common.number(a["near interactions"], 0)
            if added >= MIN_INTERACTIONS:
                p2p = (common.number(b["P2P s"], 0) - common.number(a["P2P s"], 0)) * t / added * 1e9
                p2p_added.append(p2p)
            if removed < MIN_PAIRS:
                continue
            m2l_saved = (common.number(a["M2L s"], 0) - common.number(b["M2L s"], 0)) * t
            per_pair = m2l_saved / removed * 1e6
            p = int(common.number((m2l_on.get(level) or level_rows(off, "M2L per level")[level])["p"]))
            saved[(m2l, p)].append(per_pair)
            rows += 1
            if m2l == "planewave" and common.number(b["V pairs"], 0) == 0:
                whole[p].append(per_pair)
    print(f"### The V rule's constants ({klass}; {rows} levels with at least {MIN_PAIRS} pairs removed)")
    print()
    print("| M2L that ran | p | levels | M2L µs saved per pair removed (median, range) |")
    print("| --- | ---: | ---: | --- |")
    for (m2l, p), values in sorted(saved.items()):
        print(f"| {m2l} | {p} | {len(values)} | {show(values)} |")
    print()
    if whole:
        print("The waves' levels whose pairs all converted:", ", ".join(
            f"p_w = {p}: {show(v)} µs ({len(v)})" for p, v in sorted(whole.items())))
        print()
    medians = lambda m2l: [(p, statistics.median(v) * 1e3) for (k, p), v in saved.items()  # noqa: E731
                           if k == m2l and statistics.median(v) > 0]
    rotation = fit_linear(medians("rotation"), 3)
    batched = fit_scale(medians("batched-fused"), 4)
    waves_points = [(p, statistics.median(v) * 1e3) for p, v in whole.items() if statistics.median(v) > 0]
    waves = fit_scale(waves_points or medians("planewave"), 2)
    p2p = statistics.median(p2p_added) if p2p_added else None
    # The W and X rule's constants from "Leaf operators" (every launch: the W and X rule off).
    # Not the waves' launches: a raised level reports p_w while its M2P and P2L run on the first p_l
    # degrees (`PlaneWaveRaise::Rule`), so its rows would be keyed by the wrong degree.
    per = {"P2L": defaultdict(list), "M2P": defaultdict(list), "P2P": defaultdict(list)}
    for (_, _, _, m2l, _), runs in pairs.items():
        if m2l == "planewave":
            continue
        for path in runs.values():
            for r in level_rows(common.tables(path), "Leaf operators").values():
                p = common.number(r.get("p"))
                if p is None:
                    continue
                for kind, count, ns in (("P2L", "X interactions", "ns per X"),
                                        ("M2P", "W interactions", "ns per W"),
                                        ("P2P", "near interactions", "ns per interaction")):
                    if common.number(r.get(count), 0) >= MIN_INTERACTIONS and common.number(r.get(ns)):
                        per[kind][int(p)].append(common.number(r[ns]))
    print(f"### The W and X rule's constants ({klass}; levels with at least {MIN_INTERACTIONS:.0e} of the kind)")
    print()
    print("| p | P2P ns (levels) | P2L ns (levels) | M2P ns (levels) |")
    print("| ---: | --- | --- | --- |")
    for p in sorted({p for v in per.values() for p, x in v.items() if x}):
        cell = lambda kind: (f"{statistics.median(per[kind][p]):.1f} ({len(per[kind][p])})"  # noqa: E731
                             if per[kind][p] else "–")
        print(f"| {p} | {cell('P2P')} | {cell('P2L')} | {cell('M2P')} |")
    print()
    leaf = lambda kind: [(p, statistics.median(v)) for p, v in per[kind].items() if v]  # noqa: E731
    p2l, m2p = fit_linear(leaf("P2L"), 2), fit_linear(leaf("M2P"), 2)
    p2p_levels = [x for v in per["P2P"].values() for x in v]
    print("### Fitted (thread-ns)")
    print()
    print("| | P2P per interaction | Rotation per pair | Batched per pair | waves per pair | P2L a + b (p+1)² | M2P a + b (p+1)² |")
    print("| --- | ---: | --- | --- | --- | --- | --- |")
    fmt2 = lambda c: "–" if c is None else f"{c[0]:.0f} + {c[1]:.3g} (p+1)ⁿ"  # noqa: E731
    print(f"| Yukawa ({klass}) | {p2p:.2f} (added; levels' median {statistics.median(p2p_levels):.2f}) "
          f"| {fmt2(rotation)} | {batched:.4g} (p+1)⁴ | {waves:.4g} (p_w+1)² | {fmt2(p2l)} | {fmt2(m2p)} |"
          if p2p and batched and waves else "| incomplete |")
    c = COMPLEX[klass]
    print(f"| complex ({klass}) | {c[0]} | {c[1][0]:.0f} + {c[1][1]} (p+1)³ | {c[2]} (p+1)⁴ | {c[3]} (p_w+1)² "
          f"| {c[5][0]:.0f} + {c[5][1]} (p+1)² | {c[4][0]:.0f} + {c[4][1]} (p+1)² |")
    print()
    costs = M2L_COSTS["neon" if klass == "neon" else "avx512"]
    print("`YukawaM2lCosts`' per-pair parts beside (µs): " + ", ".join(
        f"p = {p}: Rotation {(costs[0][1] + costs[0][2] * (p + 1) ** 3) / 1e3:.2f}, Batched at m̂ = 4 "
        f"{(p + 1) ** 4 * (costs[1][0] + costs[1][1] / 4) / 1e3:.2f}" for p in (7, 11, 15, 22)))
    print()
    if p2p and rotation and batched:
        print("Crossovers at the fit (n_s n_t; W, X points): " + "; ".join(
            f"p = {p}: Rotation {(rotation[0] + rotation[1] * (p + 1) ** 3) / p2p:.0f}, Batched "
            f"{batched * (p + 1) ** 4 / p2p:.0f}"
            + (f", W {(m2p[0] + m2p[1] * (p + 1) ** 2) / p2p:.0f}, X {(p2l[0] + p2l[1] * (p + 1) ** 2) / p2p:.0f}"
               if p2l and m2p else "")
            for p in (7, 11, 15, 22)))
        print()


def potential(directory):
    """`potential`: the P2P's ns per interaction without gradients over with them."""
    cases = defaultdict(lambda: defaultdict(list))
    for m, path in launches(directory, {"pot", "cal"}):
        if not m["setting"].startswith("rotation") or m["eps"] != "1e-6" or "-n" in m["tree"]:
            continue
        r = sum_row(common.tables(path), "Leaf operators")
        if r and common.number(r.get("ns per interaction")):
            cases[(m["tree"], m["kappa"], m["setting"])][m["stage"]].append(
                common.number(r["ns per interaction"]))
    print("| tree | κD | setting | ns with gradients | ns without | ratio |")
    print("| --- | ---: | --- | ---: | ---: | ---: |")
    ratios = []
    for (tree, kappa, setting), by in sorted(cases.items()):
        if by["pot"] and by["cal"]:
            g, n = mean(by["cal"]), mean(by["pot"])
            ratios.append(n / g)
            print(f"| {tree} | {kappa} | {setting} | {g:.2f} | {n:.2f} | {n / g:.3f} |")
    if ratios:
        print()
        print(f"Median ratio {statistics.median(ratios):.3f} over {len(ratios)} cases "
              f"(the complex path's `V_P2P_POTENTIAL_SHARE` 0.67).")


def run_times(path):
    """(evaluate s, build s, V/W/X pairs converted, φ, ∇φ, ε) of a launch's one run: the times from the
    "Build" table (to the ms; the run row rounds them to 10 ms)."""
    rows, build = common.accuracy_rows(path), common.build_rows(path)
    if not rows or not build:
        return None
    r = rows[0]
    found = common.tables(path)
    near = sum_row(found, "Near pairs")
    ops = sum_row(found, "Leaf operators")
    converted = (common.number(near["converted"], 0) if near else 0) + (
        common.number(ops.get("converted"), 0) + common.number(ops.get("converted (2)"), 0) if ops else 0)
    return (common.number(build[0]["evaluate s"]), common.number(build[0]["build s"]), converted,
            common.number(r["φ"]), common.number(r["∇φ"]), float(r["ε"]))


def time(directory):
    """`time`: Yukawa's constants over the complex path's, per case."""
    cases = defaultdict(lambda: defaultdict(list))
    for m, path in launches(directory, {"time", "large"}):
        t = run_times(path)
        if t:
            cases[(m["tree"], float(m["kappa"]), m["eps"])][m["setting"]].append(t)
    print("| tree | κD | ε | evaluate s (Yukawa's) | (complex's) | ratio | build + evaluate ratio | converted (Yukawa's, complex's) |")
    print("| --- | ---: | --- | ---: | ---: | ---: | ---: | --- |")
    by_eps, ratios, totals, moved, unmoved = defaultdict(list), [], [], [], []
    for (tree, kappa, eps), by in sorted(cases.items()):
        if not by["machine"] or not by["complex"]:
            continue
        e_m, e_c = mean([t[0] for t in by["machine"]]), mean([t[0] for t in by["complex"]])
        b_m, b_c = mean([t[1] for t in by["machine"]]), mean([t[1] for t in by["complex"]])
        n_m, n_c = by["machine"][0][2], by["complex"][0][2]
        ratio, total = e_m / e_c, (b_m + e_m) / (b_c + e_c)
        (moved if n_m != n_c else unmoved).append(ratio)
        by_eps[eps].append(ratio)
        ratios.append(ratio)
        totals.append(total)
        print(f"| {tree} | {kappa:g} | {eps} | {e_m:.4f} | {e_c:.4f} | {common.bold(f'{ratio:.3f}', ratio > TIME_NAMED)} "
              f"| {total:.3f} | {n_m:.0f}, {n_c:.0f} |")
    errors = []
    for (tree, kappa, eps), by in sorted(cases.items()):
        if by["machine"] and by["complex"]:
            a, b = by["machine"][0], by["complex"][0]
            ratios_e = [x / y for x, y in ((a[3], b[3]), (a[4], b[4])) if x is not None and y]
            worst_over_eps = max(x for x in (*a[3:5], *b[3:5]) if x is not None) / a[5]
            errors.append((max(ratios_e), tree, kappa, eps, worst_over_eps))
    errors.sort(reverse=True)
    print()
    print("Errors under Yukawa's constants over the complex path's (the larger of φ and ∇φ): largest " +
          "; ".join(f"{t} κD = {k:g} ε = {e}: {r:.3f}" for r, t, k, e, w in errors[:5]) +
          f"; geometric mean {common.gmean([e[0] for e in errors]):.3f}; within ε under both: "
          f"{all(e[4] <= 1 for e in errors)} (the largest error over ε of either "
          f"{max(e[4] for e in errors):.3f}).")
    print()
    print("Geometric means of the evaluation's ratio: " + ", ".join(
        f"ε = {e}: {common.gmean(v):.3f} ({len(v)})" for e, v in sorted(by_eps.items())) +
          f"; all {common.gmean(ratios):.3f} ({len(ratios)}), largest {max(ratios):.3f}; "
          f"build plus evaluation {common.gmean(totals):.3f}, largest {max(totals):.3f}. Where the pairs "
          f"converted differ: {common.gmean(moved):.3f} ({len(moved)}, {min(moved):.3f}–{max(moved):.3f}); "
          f"where they are the same (the plans' noise): {common.gmean(unmoved):.3f} ({len(unmoved)}, "
          f"{min(unmoved):.3f}–{max(unmoved):.3f}).")


def accuracy(directory):
    """`accuracy`: the cost model's near rules against the rules off, per case."""
    print("| tree | κD | ε | φ ÷ ε (rules on) | ∇φ ÷ ε | φ ratio | ∇φ ratio | M2L per level |")
    print("| --- | ---: | --- | ---: | ---: | ---: | ---: | --- |")
    worst, above, within, n = 0.0, [], True, 0
    same_worst, same_n = 0.0, 0
    for path in sorted(Path(directory).glob("acc-*.md")):
        m = re.fullmatch(r"acc-(?P<tree>.+)-(?P<kappa>[0-9.]+)\.md", path.name)
        by = defaultdict(dict)
        for r in common.accuracy_rows(path):
            m2l = r["M2L"]
            on = "/vcost" in m2l and "/wxcost" in m2l
            off = "/v" not in m2l.replace("/vafter", "") and "/wx" not in m2l
            if on or off:
                by[r["ε"]]["on" if on else "off"] = r
        for eps, pair in sorted(by.items()):
            if "on" not in pair or "off" not in pair:
                continue
            e = float(eps)
            on, off = pair["on"], pair["off"]
            phi, grad = common.number(on["φ"]), common.number(on["∇φ"])
            r_phi = phi / common.number(off["φ"]) if common.number(off["φ"]) else None
            r_grad = grad / common.number(off["∇φ"]) if grad and common.number(off["∇φ"]) else None
            n += 1
            within &= phi <= e and (grad is None or grad <= e)
            ratio = max(x for x in (r_phi, r_grad) if x is not None)
            worst = max(worst, ratio)
            # The M2L per level as run: the column before the rules' suffixes.
            same = on["M2L"].split("/")[0] == off["M2L"].split("/")[0]
            if same:
                same_worst, same_n = max(same_worst, ratio), same_n + 1
            if ratio > NEAR_ERROR_BOUND:
                above.append(f"{m['tree']} κD = {m['kappa']} ε = {eps}: {ratio:.3f}"
                             + ("" if same else " (M2L differs)"))
            print(f"| {m['tree']} | {m['kappa']} | {eps} | {phi / e:.2e} | "
                  f"{'–' if grad is None else f'{grad / e:.2e}'} | {r_phi:.3f} | "
                  f"{'–' if r_grad is None else f'{r_grad:.3f}'} | {'same' if same else 'differs'} |")
    print()
    print(f"{n} cases; within ε: {within}; the largest ratio {worst:.3f}; on the {same_n} cases whose M2L per "
          f"level is the rules off's {same_worst:.3f}; above {NEAR_ERROR_BOUND}: "
          f"{len(above)}" + ("" if not above else " (" + "; ".join(above) + ")"))


def worst(before, after):
    """`worst`: the box measure before and after."""
    print("| case | ε | before: φ ÷ ε, worst box ÷ ε | after |")
    print("| --- | --- | --- | --- |")
    largest, over_eps = [0.0, 0.0], 0.0
    for path in sorted(Path(after).glob("worst-*.md")):
        prior = Path(before) / path.name
        runs_after = common.boxes_runs(path)
        runs_before = {r.eps: r for r in common.boxes_runs(prior)} if prior.exists() else {}
        for r in runs_after:
            b = runs_before.get(r.eps)
            largest[1] = max(largest[1], max(r.worst))
            over_eps = max(over_eps, max(r.s91) / float(r.eps))
            if b:
                largest[0] = max(largest[0], max(b.worst))
            cell = lambda x: "–" if x is None else (  # noqa: E731
                f"{max(x.s91) / float(x.eps):.3f}, {max(x.worst):.2f}")
            print(f"| {path.stem[6:]} | {r.eps} | {cell(b)} | {cell(r)} |")
    print()
    print(f"The worst box over ε: before {largest[0]:.2f}, after {largest[1]:.2f}; §9.1's largest error "
          f"after {over_eps:.3f} ε (within ε: {over_eps <= 1}).")


def main(argv):
    if not argv:
        print(__doc__)
        return 2
    command, rest = argv[0], argv[1:]
    if command == "fit" and len(rest) == 1:
        fit(rest[0])
    elif command == "potential" and len(rest) == 1:
        potential(rest[0])
    elif command == "time" and len(rest) == 1:
        time(rest[0])
    elif command == "accuracy" and len(rest) == 1:
        accuracy(rest[0])
    elif command == "worst" and len(rest) == 2:
        worst(*rest)
    else:
        print(__doc__)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
