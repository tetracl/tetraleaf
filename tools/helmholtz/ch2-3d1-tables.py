#!/usr/bin/env python3
"""tools/helmholtz/ch2-3d1-tables.py: the tables of Helmholtz CH2.3d1's report
(tetraleaf-validate/results/helmholtz-ch2-3d1.md), Yukawa's degrees measured and a rule in κ a and κ a₀,
from
the outputs of tools/helmholtz/ch2-3d1-runs.sh and of the `helmholtz_yukawa_pairs` example:

    python3 tools/helmholtz/ch2-3d1-tables.py scans <scans-dir> [--bands b,…]
    python3 tools/helmholtz/ch2-3d1-tables.py fit <scans-dir> [--bands b,…]
    python3 tools/helmholtz/ch2-3d1-tables.py levels <scans-dir> <workload> <density>
    python3 tools/helmholtz/ch2-3d1-tables.py pairs <pairs.md>
    python3 tools/helmholtz/ch2-3d1-tables.py verify <verify-dir>
    python3 tools/helmholtz/ch2-3d1-tables.py cost <verify-dir>…
    python3 tools/helmholtz/ch2-3d1-tables.py selftest

- `scans`: the FMM's level scans (`point: yukawa` lines): per density, κ a band and decade of ε the
  largest excess of a measured degree (at ε/2) over the default rule's plateau, the points behind
  it, and the worst point of each cell.
- `fit`: `YukawaTerm`'s constants (c, c₂) over a grid: the plateau at ε_l = ε min(1,
  exp(c₂ κ a) / max(1, c κ a₀)), κ a₀ = κ a 2^l the domain's; per pair the misses (those where
  c κ a₀ > 1 apart: below it the term is the plateau, so a miss there is the plateau's own) and the
  mean over-resolution by density; the chosen pair (the least c without a miss of its own, at it the
  largest c₂), its excess by band and decade, the Rust constant and `MEASURED_YUKAWA`.
- `levels`: one tree's excess over the plateau per κD and level, at each ε (the mechanism: the
  excess grows with κD on a level, not with κ a).
- `pairs`: the pair evidence: per chain, decade and κ a the degree in the near scale and its rise
  over the smallest κ a, beside the kernel scale's and the own field's degrees.
- `cost`: build s + evaluate s of each run row (one per tree, κD, density and ε) under `ch2-3d1`
  over the same row under `calibrated`; per κD the geometric mean and the largest, over both
  densities and over each (one launch each: indicative).
- `verify`: `helmholtz_accuracy` under each rule: per tree, κD, density and rule the largest error
  over ε (φ or ∇φ) over the six ε, the cases above ε, and the rules side by side.

Bands (`--bands`) are the upper ends of the κ a bands; default 0.5,1,2,3,4,6,8,12,16,24,32.
Python 3.9 standard library only; on tools/helmholtz/common.py.
"""

import math
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common  # noqa: E402

DECADES = [1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8]
DEFAULT_BANDS = [0.5, 1, 2, 3, 4, 6, 8, 12, 16, 24, 32]


def plateau(epsilon):
    """The default rule's plateau ⌈0.30 L² + 0.25 L + 2.60⌉, L = log₁₀(1/ε)."""
    l = math.log10(1.0 / epsilon)
    return max(0, math.ceil(0.30 * l * l + 0.25 * l + 2.60 - 1e-9))


def band_of(kappa_a, bands):
    """The band index of κ a (band i covers (bands[i − 1], bands[i]]), or None beyond the last."""
    for i, end in enumerate(bands):
        if kappa_a <= end:
            return i
    return None


def decade_of(epsilon):
    """The decade index (0 for 10⁻³ … 5 for 10⁻⁸) of a decade ε."""
    return min(range(6), key=lambda j: abs(math.log10(DECADES[j]) - math.log10(epsilon)))


def points(directory):
    """The `point: yukawa` lines of the scans' outputs: dicts of workload, density, kd, level,
    κ a, ε, p at ε/2, p at ε."""
    out = []
    for path in sorted(Path(directory).glob("scans-*.md")):
        for line in path.read_text().splitlines():
            if not line.startswith("point: yukawa "):
                continue
            f = line.split()[2:]
            workload, density = (f[0].split("/") + ["random"])[:2]
            out.append(
                {
                    "file": path.name,
                    "workload": workload.replace("_", " "),
                    "density": density,
                    "kd": f[1],
                    "level": int(f[2]),
                    "ka": float(f[3]),
                    "ka0": float(f[3]) * 2 ** int(f[2]),
                    "eps": float(f[4]),
                    "half": int(f[5]),
                    "full": int(f[6]),
                }
            )
    return out


def excess_table(pts, bands):
    """{(band, decade): (largest excess over the plateau, count, the worst point)}."""
    table = {}
    for p in pts:
        b = band_of(p["ka"], bands)
        if b is None:
            continue
        j = decade_of(p["eps"])
        e = p["half"] - plateau(DECADES[j])
        best = table.get((b, j))
        if best is None or e > best[0]:
            table[(b, j)] = (e, (best[1] if best else 0) + 1, p)
        else:
            table[(b, j)] = (best[0], best[1] + 1, best[2])
    return table


def band_name(bands, i):
    lo = 0 if i == 0 else bands[i - 1]
    return f"({lo:g}, {bands[i]:g}]"


def print_scans(directory, bands):
    pts = points(directory)
    print(f"{len(pts)} points from {directory}")
    for density in sorted({p["density"] for p in pts}) + ["both"]:
        sub = [p for p in pts if density in ("both", p["density"])]
        table = excess_table(sub, bands)
        print()
        print(f"### {density}: the largest excess over the plateau (points)")
        print()
        print("| κ a | " + " | ".join(f"{e:g}" for e in DECADES) + " |")
        print("| --- |" + " ---: |" * 6)
        for b in range(len(bands)):
            row = []
            for j in range(6):
                c = table.get((b, j))
                row.append("–" if c is None else f"{c[0]:+d} ({c[1]})")
            print(f"| {band_name(bands, b)} | " + " | ".join(row) + " |")
        beyond = [p for p in sub if band_of(p["ka"], bands) is None]
        worst = max((p["half"] - plateau(p["eps"]) for p in beyond), default=None)
        print()
        print(f"Beyond κ a = {bands[-1]:g}: {len(beyond)} points, largest excess {worst}")
    print()
    print("### The worst point of each cell with a positive excess")
    print()
    print("| κ a band | ε | excess | workload | density | κD | level | κ a | p at ε/2 | plateau |")
    print("| --- | --- | ---: | --- | --- | --- | ---: | ---: | ---: | ---: |")
    table = excess_table(pts, bands)
    for (b, j), (e, _, p) in sorted(table.items()):
        if e > 0:
            print(
                f"| {band_name(bands, b)} | {DECADES[j]:g} | {e:+d} | {p['workload']} | "
                f"{p['density']} | {p['kd']} | {p['level']} | {p['ka']:.3f} | {p['half']} | "
                f"{plateau(DECADES[j])} |"
            )


SCALES = [0.25, 0.35, 0.5, 0.75, 1.0]
DAMPINGS = [0.0, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.5]


def tolerance(c, c2, ka, ka0, epsilon):
    """`YukawaTerm::tolerance`: ε min(1, exp(c₂ κ a) / max(1, c κ a₀))."""
    return epsilon * min(1.0, math.exp(c2 * ka) / max(1.0, c * ka0))


def degree(c, c2, ka, ka0, epsilon):
    """`DegreeRule::degree_for` on Yukawa with the term: the plateau at the tolerance."""
    return plateau(tolerance(c, c2, ka, ka0, epsilon))


def misses(c, c2, pts):
    """The points the rule misses, and those of them where c κ a₀ > 1 (not the plateau's own)."""
    all_ = [p for p in pts if degree(c, c2, p["ka"], p["ka0"], p["eps"]) < p["half"]]
    return all_, [p for p in all_ if c * p["ka0"] > 1.0]


def over(c, c2, pts):
    """The mean degrees above the measured over the points the rule covers."""
    o = [degree(c, c2, p["ka"], p["ka0"], p["eps"]) - p["half"] for p in pts]
    o = [x for x in o if x >= 0]
    return sum(o) / max(1, len(o))


def choose(pts):
    """The least c whose c₂ = 0 has no miss of its own, at it the largest c₂ with none."""
    for c in SCALES:
        ok = [c2 for c2 in DAMPINGS if not misses(c, c2, pts)[1]]
        if ok and ok[0] == 0.0:
            return c, max(ok)
    return None


def print_fit(directory, bands):
    pts = points(directory)
    print(f"{len(pts)} points from {directory}; above the plateau: "
          f"{sum(p['half'] > plateau(p['eps']) for p in pts)}")
    print()
    print("| c | c₂ | misses | of which c κ a₀ > 1 | largest | over, constant | over, random |")
    print("| ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for c in SCALES:
        for c2 in DAMPINGS:
            m, own = misses(c, c2, pts)
            largest = max((p["half"] - degree(c, c2, p["ka"], p["ka0"], p["eps"]) for p in m), default=0)
            print(f"| {c} | {c2} | {len(m)} | {len(own)} | {largest} | "
                  f"{over(c, c2, [p for p in pts if p['density'] == 'constant']):.2f} | "
                  f"{over(c, c2, [p for p in pts if p['density'] == 'random']):.2f} |")
    chosen = choose(pts)
    print()
    if chosen is None:
        print("No pair covers the points.")
        return
    c, c2 = chosen
    m, own = misses(c, c2, pts)
    print(f"Chosen: c = {c}, c₂ = {c2}; misses {len(m)} ({len(own)} with c κ a₀ > 1); mean over "
          f"{over(c, c2, pts):.2f} (the plateau alone {over(0.0, 0.0, pts):.2f} over the points it covers)")
    for p in m:
        print(f"  miss: {p}")
    print()
    print(f"### Excess over the chosen rule by κ a band (constant / random)")
    print()
    print("| κ a | " + " | ".join(f"{e:g}" for e in DECADES) + " |")
    print("| --- |" + " ---: |" * 6)
    for b in range(len(bands)):
        row = []
        for j in range(6):
            cell = []
            for d in ("constant", "random"):
                v = [p["half"] - degree(c, c2, p["ka"], p["ka0"], p["eps"]) for p in pts
                     if p["density"] == d and band_of(p["ka"], bands) == b and decade_of(p["eps"]) == j]
                cell.append(f"{max(v):+d}" if v else "–")
            row.append("/".join(cell))
        print(f"| {band_name(bands, b)} | " + " | ".join(row) + " |")
    print()
    print("pub const CH2_3D1_YUKAWA: YukawaTerm = YukawaTerm {")
    print(f"    scale: {c},")
    print(f"    damping: {c2},")
    print("};")
    print()
    print("// MEASURED_YUKAWA: (κ a, κ a₀, ε, the largest p at ε/2) above the plateau, c κ a₀ > 1")
    best = {}
    for p in pts:
        if p["half"] > plateau(p["eps"]):
            key = (round(p["ka"], 4), round(p["ka0"], 3), p["eps"])
            best[key] = max(best.get(key, 0), p["half"])
    for (ka, ka0, eps), half in sorted(best.items()):
        if c * ka0 > 1.0:
            print(f"    ({ka}, {ka0}, {eps:.0e}, {half}),")


def print_levels(directory, workload, density):
    pts = [p for p in points(directory) if p["workload"] == workload and p["density"] == density]
    print(f"### {workload}, {density}: the excess over the plateau per κD and level (10⁻³ … 10⁻⁸)")
    print()
    print("| κD | level | κ a | κ a₀ | " + " | ".join(f"{e:g}" for e in DECADES) + " |")
    print("| ---: | ---: | ---: | ---: |" + " ---: |" * 6)
    rows = {}
    for p in pts:
        rows.setdefault((float(p["kd"].split("+")[1].rstrip("i")), p["level"]), {})[decade_of(p["eps"])] = p
    for (kd, level), by in sorted(rows.items()):
        any_ = next(iter(by.values()))
        cells = [f"{by[j]['half'] - plateau(DECADES[j]):+d}" if j in by else "–" for j in range(6)]
        print(f"| {kd:g} | {level} | {any_['ka']:.3g} | {any_['ka0']:.3g} | " + " | ".join(cells) + " |")


def print_pairs(path):
    rows = {}
    for line in Path(path).read_text().splitlines():
        if line.startswith("pair: "):
            _, chain, ka, eps, near, kernel, own, pl = line.split()
            rows.setdefault((chain, float(eps)), []).append((float(ka), int(near), kernel, own, int(pl)))
    print("| chain | ε | plateau | " + " | ".join(f"κ a = {ka:g}" for ka, *_ in next(iter(rows.values()))) + " |")
    print("| --- | --- | ---: |" + " ---: |" * len(next(iter(rows.values()))))
    for (chain, eps), v in sorted(rows.items(), key=lambda kv: (kv[0][0], -kv[0][1])):
        base = v[0][1]
        cells = [f"{near} ({near - base:+d})" for _, near, *_ in v]
        print(f"| {chain} | {eps:g} | {v[0][4]} | " + " | ".join(cells) + " |")
    print()
    print("Kernel scale and own field (– where not met by the example's largest degree):")
    print()
    for (chain, eps), v in sorted(rows.items(), key=lambda kv: (kv[0][0], -kv[0][1])):
        print(f"- {chain}, ε = {eps:g}: " + ", ".join(f"{ka:g}: {k}/{o}" for ka, _, k, o, _ in v))


_NAME = re.compile(r"verify-(?P<tree>.+)-(?P<kappa>[0-9.]+)-(?P<density>random|constant)-(?P<rule>[a-z0-9-]+)\.md$")


def print_verify(directory):
    results = {}
    for path in sorted(Path(directory).glob("verify-*.md")):
        m = _NAME.search(path.name)
        if not m:
            continue
        worst = None
        for r in common.accuracy_rows(path):
            eps = common.number(r["ε"])
            phi, grad = common.number(r["φ"]), common.number(r["∇φ"])
            if eps is None or phi is None or grad is None:
                continue
            e = max(phi, grad) / eps
            if worst is None or e > worst[0]:
                worst = (e, r["ε"], phi / eps, grad / eps, r.get("p by level", ""))
        if worst:
            results[(m["tree"], float(m["kappa"]), m["density"], m["rule"])] = worst
    rules = sorted({k[3] for k in results})
    print("| tree | κD | density | " + " | ".join(f"{r}: max error / ε (at ε)" for r in rules) + " |")
    print("| --- | ---: | --- |" + " --- |" * len(rules))
    cases = sorted({k[:3] for k in results}, key=lambda k: (k[0], k[2], k[1]))
    for c in cases:
        row = []
        for r in rules:
            w = results.get(c + (r,))
            row.append("–" if w is None else common.bold(f"{w[0]:.3f} ({w[1]})", w[0] > 1.0))
        print(f"| {c[0]} | {c[1]:g} | {c[2]} | " + " | ".join(row) + " |")
    print()
    for r in rules:
        n = [k for k in results if k[3] == r]
        above = [k for k in n if results[k][0] > 1.0]
        largest = max((results[k][0] for k in n), default=0.0)
        print(f"- {r}: {len(n)} cases, {len(above)} above ε, largest {largest:.3f} ε")


def cost_ratios(directories):
    """{(κD, density): [ratios]} of build s + evaluate s, `ch2-3d1` over `calibrated`, per run row
    (tree, κD, density, ε)."""
    seconds = {}
    for directory in directories:
        for path in sorted(Path(directory).glob("verify-*.md")):
            m = _NAME.search(path.name)
            if not m:
                continue
            for r in common.accuracy_rows(path):
                eps, b, e = r["ε"], common.number(r["build s"]), common.number(r["evaluate s"])
                if eps is None or b is None or e is None:
                    continue
                seconds[(m["tree"], float(m["kappa"]), m["density"], eps, m["rule"])] = b + e
    out = {}
    for (tree, kappa, density, eps, rule), t in seconds.items():
        base = seconds.get((tree, kappa, density, eps, "calibrated"))
        if rule == "ch2-3d1" and base:
            out.setdefault((kappa, density), []).append(t / base)
    return out


def print_cost(directories):
    ratios = cost_ratios(directories)
    kappas = sorted({k for k, _ in ratios})
    gm = lambda v: math.exp(sum(map(math.log, v)) / len(v))
    print("| | " + " | ".join(f"κD = {k:g}" for k in kappas) + " |")
    print("| --- |" + " ---: |" * len(kappas))
    for label, densities in (("both", ("random", "constant")), ("random", ("random",)), ("constant", ("constant",))):
        cells = [sum((ratios.get((k, d), []) for d in densities), []) for k in kappas]
        print(f"| {label}: geometric mean | " + " | ".join(f"{gm(v):.2f}" if v else "–" for v in cells) + " |")
        print(f"| {label}: largest | " + " | ".join(f"{max(v):.2f}" if v else "–" for v in cells) + " |")
    n = sum(len(v) for v in ratios.values())
    print()
    print(f"{n} run rows (tree, κD, density, ε) under both rules")


def selftest():
    assert plateau(1e-6) == 15 and plateau(1e-3) == 7 and plateau(1e-8) == 24
    assert band_of(1.0, [1, 2]) == 0 and band_of(1.5, [1, 2]) == 1 and band_of(3, [1, 2]) is None
    assert decade_of(1e-6) == 3
    # The hand values of tests/helmholtz/degree.rs' `a_yukawa_term_by_hand`.
    assert degree(0.5, 0.15, 1.0, 20.0, 1e-6) == 19 and degree(0.5, 0.15, 0.0, 20.0, 1e-6) == 20
    assert degree(0.5, 0.15, 10.0, 20.0, 1e-8) == 26 and degree(0.5, 0.15, 16.0, 20.0, 1e-8) == 24
    assert degree(0.5, 0.15, 1.0, 2.0, 1e-6) == 15
    pts = [
        {"ka": 1.0, "ka0": 20.0, "eps": 1e-6, "half": 19, "density": "constant"},
        {"ka": 0.01, "ka0": 0.5, "eps": 1e-6, "half": 16, "density": "random"},
    ]
    assert misses(0.25, 0.0, pts)[1] == [pts[0]] and misses(0.5, 0.15, pts)[1] == []
    assert len(misses(0.5, 0.15, pts)[0]) == 1
    # c = 0.25 misses the first at c₂ = 0 (18 < 19); c = 0.35 covers it to c₂ = 0.15.
    assert choose(pts) == (0.35, 0.15), choose(pts)
    print("selftest passed")


def main(argv):
    if len(argv) < 1:
        print(__doc__)
        return 2
    bands = DEFAULT_BANDS
    if "--bands" in argv:
        i = argv.index("--bands")
        bands = [float(b) for b in argv[i + 1].split(",")]
        argv = argv[:i] + argv[i + 2:]
    cmd = argv[0]
    if cmd == "scans":
        print_scans(argv[1], bands)
    elif cmd == "fit":
        print_fit(argv[1], bands)
    elif cmd == "levels":
        print_levels(argv[1], argv[2], argv[3])
    elif cmd == "pairs":
        print_pairs(argv[1])
    elif cmd == "verify":
        print_verify(argv[1])
    elif cmd == "cost":
        print_cost(argv[1:])
    elif cmd == "selftest":
        selftest()
    else:
        print(__doc__)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
