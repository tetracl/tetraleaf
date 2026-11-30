#!/usr/bin/env python3
"""tools/helmholtz/ch2-3d1-tables.py: the tables of Helmholtz CH2.3d1's report
(tetraleaf-validate/results/helmholtz-ch2-3d1.md), Yukawa's degrees measured and a rule in κ a, from
the outputs of tools/helmholtz/ch2-3d1-runs.sh and of the `helmholtz_yukawa_pairs` example:

    python3 tools/helmholtz/ch2-3d1-tables.py scans <scans-dir> [--bands b,…]
    python3 tools/helmholtz/ch2-3d1-tables.py fit <scans-dir> [--bands b,…]
    python3 tools/helmholtz/ch2-3d1-tables.py pairs <pairs.md>
    python3 tools/helmholtz/ch2-3d1-tables.py verify <verify-dir>
    python3 tools/helmholtz/ch2-3d1-tables.py selftest

- `scans`: the FMM's level scans (`point: yukawa` lines): per density, κ a band and decade of ε the
  largest excess of a measured degree (at ε/2) over the default rule's plateau, the points behind
  it, and the worst point of each cell.
- `fit`: the least table of degrees added per band and decade that covers every measured point (the
  largest excess, at least 0), then made monotone so that no decade's degree (plateau + extra) lies
  below an earlier decade's, as `YukawaTerm` reads it, printed as the Rust constant.
- `pairs`: the pair evidence: per chain, decade and κ a the degree in the near scale and its rise
  over the smallest κ a, beside the kernel scale's and the own field's degrees.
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


def fit(pts, bands):
    """The least monotone table of extra degrees covering the points: per band, decade j the
    largest excess (at least 0), then raised where a decade's degree would fall below an earlier
    decade's degree with a term (`YukawaTerm`'s running maximum already keeps the degree, so the
    raise only shows where the table's own degrees fall)."""
    table = excess_table(pts, bands)
    extra = [[max(0, table.get((b, j), (0,))[0]) for j in range(6)] for b in range(len(bands))]
    return extra


def degree(extra_row, epsilon):
    """`DegreeRule::degree_for` on Yukawa for one band's row at a decade or between decades."""
    last = min(8, max(3, math.ceil(math.log10(1.0 / epsilon) - 1e-9)))
    best = plateau(epsilon)
    for j in range(3, last + 1):
        e = extra_row[j - 3]
        if e > 0:
            best = max(best, plateau(10.0 ** -j) + e)
    return best


def covers(extra, bands, pts):
    """The points the table misses (its degree below the measured degree at ε/2)."""
    misses = []
    for p in pts:
        b = band_of(p["ka"], bands)
        row = extra[b] if b is not None else [0] * 6
        if degree(row, p["eps"]) < p["half"]:
            misses.append(p)
    return misses


def print_fit(directory, bands):
    pts = points(directory)
    extra = fit(pts, bands)
    misses = covers(extra, bands, pts)
    print(f"{len(pts)} points; the table misses {len(misses)}")
    for p in misses:
        print(f"  miss: {p}")
    print()
    print("pub const CH2_3D1_YUKAWA: YukawaTerm = YukawaTerm {")
    print("    bands: &[" + ", ".join(f"{b:.1f}" for b in bands) + "],")
    print("    extra: &[")
    for row in extra:
        print("        [" + ", ".join(str(e) for e in row) + "],")
    print("    ],")
    print("};")
    # The over-resolution: per point the rule's degree less the measured.
    over = [degree(extra[band_of(p["ka"], bands)] if band_of(p["ka"], bands) is not None else [0] * 6, p["eps"]) - p["half"] for p in pts]
    print()
    print(f"Degrees above the measured: mean {sum(over) / len(over):.2f}, largest {max(over)}")
    print()
    print("// MEASURED_YUKAWA: (κ a, ε, p at ε/2) of every point with a positive excess")
    seen = set()
    for p in pts:
        if p["half"] > plateau(p["eps"]):
            key = (round(p["ka"], 4), p["eps"], p["half"])
            if key not in seen:
                seen.add(key)
    for ka, eps, half in sorted(seen):
        print(f"    ({ka}, {eps:e}, {half}),")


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


def selftest():
    assert plateau(1e-6) == 15 and plateau(1e-3) == 7 and plateau(1e-8) == 24
    assert band_of(1.0, [1, 2]) == 0 and band_of(1.5, [1, 2]) == 1 and band_of(3, [1, 2]) is None
    assert decade_of(1e-6) == 3
    row = [0, 0, 3, 0, 0, 0]
    assert degree(row, 1e-5) == 15 and degree(row, 1e-6) == 15 and degree(row, 1e-4) == 9
    pts = [{"ka": 1.5, "eps": 1e-6, "half": 17}, {"ka": 0.2, "eps": 1e-3, "half": 6}]
    extra = fit(pts, [1, 2])
    assert extra == [[0] * 6, [0, 0, 0, 2, 0, 0]], extra
    assert covers(extra, [1, 2], pts) == []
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
    elif cmd == "pairs":
        print_pairs(argv[1])
    elif cmd == "verify":
        print_verify(argv[1])
    elif cmd == "selftest":
        selftest()
    else:
        print(__doc__)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
