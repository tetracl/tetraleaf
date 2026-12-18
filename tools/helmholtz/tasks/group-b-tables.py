#!/usr/bin/env python3
"""tools/helmholtz/tasks/group-b-tables.py: the tables of Helmholtz group B's locust campaign
(docs/helmholtz/tasks/group-b.md; tools/helmholtz/tasks/group-b-runs.sh), from its out-dir:

    python3 tools/helmholtz/tasks/group-b-tables.py residency <out-dir>
    python3 tools/helmholtz/tasks/group-b-tables.py kinds <out-dir>
    python3 tools/helmholtz/tasks/group-b-tables.py leaf <out-dir>
    python3 tools/helmholtz/tasks/group-b-tables.py lalpha <out-dir> [<crossovers-file>]
    python3 tools/helmholtz/tasks/group-b-tables.py lnear <out-dir>
    python3 tools/helmholtz/tasks/group-b-tables.py ab <out-dir> <name>
    python3 tools/helmholtz/tasks/group-b-tables.py selftest

- `residency` (CH7.8): per row and ε the device's build and evaluation (`run s`) on `main` (res-main) and this branch
  (res-branch), each the median of launches a and b; the evaluation's transfers (uploads, downloads, MB up and down,
  syncs) from the "Device" table; the GPU's peak used memory over the launch (`.gpumem`, MiB, the peak less the first
  sample: the FMM's share); whether the checksums agree; the geometric mean of the ratios; the build by part of this
  branch (B39: the one-rank build).
- `kinds` (CH7.9): with `--device-kind-sync on` (kinds/dev-*), per level the device's thread-nanoseconds per unit
  (seconds × 72 threads × 10⁹ over the count of "Work": P2P per interaction, M2P per target point of a W pair, P2L per
  source point of an X pair, M2L per V pair by family), the host's at 1 × 72 (kinds/ours-*-1x72-*) beside them; the
  fits a + b (p + 1)² of M2P and P2L (`WxCosts`' form), P2P's cost per interaction (the medians), the crossovers they
  give against NEON's table (`WX_COSTS_NEON`, `V_COSTS_NEON`'s P2P); the diagonal levels' S → F share of their M2L
  seconds (A33).
- `leaf` (CH7.9): per row and leaf size the device's build and evaluation, the medians over the four launches.
- `lalpha` (CH7.5g): Laplace's device α per kind (`alpha_ns`, ns per unit) per case, the crossovers N_W = α_M2P / α_P2P
  and N_X = α_P2L / α_P2P; with a file name, writes `<case> W,X` lines for `group-b-runs.sh lnear` (LNEAR).
- `ab` (B5): the A/B `<out-dir>/ab-<name>-{a,b}<n>`: per row and ε the evaluation and build of A and B (medians over
  every launch of each), B ÷ A, the spread (max − min over the median) of each, the errors (φ, ∇φ at the samples) of each
  and whether the checksums agree; the geometric mean of B ÷ A and the cases slower than 1.03×.
- `lnear` (CH7.5g): per case the evaluation (`wall_ms`, the median of the launches) under the host's crossovers (`cost`)
  and the device's, their spread, the pairs converted and the errors.

Times are read from a quiet locust's outputs only. Python 3.9 standard library only.
"""

import re
import statistics
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import common  # noqa: E402

THREADS = 72
KINDS = ["P2M", "M2M", "M2L", "P2L", "L2L", "L2P", "M2P", "P2P"]
# NEON's tables (cost/helmholtz.rs): WX_COSTS_NEON, V_COSTS_NEON's P2P (thread-ns).
NEON_WX = {"M2P": (0.0, 20.2), "P2L": (129.0, 5.67)}
NEON_P2P = 14.0
_LAUNCH = re.compile(r"^(dev|ours)-(?P<row>.+?)-(?P<eps>[0-9.]+e-?[0-9]+)-(?P<split>\d+x\d+)-(?P<order>[ab])\.md$")


def launches(directory, prefix="dev"):
    """{(row, ε): [paths]} of the launches `prefix`-* in `directory`."""
    out = {}
    for path in sorted(Path(directory).glob(f"{prefix}-*.md")):
        m = _LAUNCH.match(path.name)
        if m:
            out.setdefault((m["row"], m["eps"]), []).append(path)
    return out


def ours(path):
    """The row of ours in a compare output."""
    rows = [r for r in common.compare_rows(path) if r.code.startswith("ours")]
    return rows[0] if rows else None


def device_row(path):
    """The "Device" table's row."""
    t = common.find_table(common.tables(path), heading="Device")
    return t.rows[0] if t and t.rows else {}


def work_rows(path):
    """{(ε, level): {kind: count}} of the "Work" table (OperatorKind::ALL order by position)."""
    t = common.find_table(common.tables(path), heading="Work")
    out = {}
    for r in t.rows if t else []:
        values = list(r.values())
        out[(values[0], int(values[1]))] = {k: common.number(v, 0.0) for k, v in zip(KINDS, values[2:])}
    return out


def gpu_peak(path):
    """The GPU's peak used memory over a launch less the first sample, MiB, or None."""
    mem = Path(str(path).replace(".md", ".gpumem"))
    if not mem.exists():
        return None
    samples = [float(x) for x in mem.read_text().split() if x.strip().replace(".", "").isdigit()]
    return max(samples) - samples[0] if samples else None


def median(values):
    values = [v for v in values if v is not None]
    return statistics.median(values) if values else None


def fmt(x, digits=3):
    if x is None:
        return "–"
    return f"{x:.{digits}f}"


def residency(out):
    main, branch = launches(Path(out) / "res-main"), launches(Path(out) / "res-branch")
    print("| row | ε | build main | build branch | eval main | eval branch | eval ratio | up/down main | "
          "up/down branch | MB up/down main | MB up/down branch | syncs main/branch | GPU MiB main | GPU MiB branch | "
          "checksums |")
    print("| --- | --- |" + " ---: |" * 12 + " --- |")
    ratios, builds = [], []
    for key in sorted(set(main) & set(branch)):
        sides = []
        for paths in (main[key], branch[key]):
            rows = [ours(p) for p in paths]
            dev = [device_row(p) for p in paths]
            sides.append({
                "build": median([r.build for r in rows if r]),
                "run": median([r.run for r in rows if r]),
                "checksum": {r.checksum for r in rows if r},
                "dev": dev[0] if dev else {},
                "gpu": median([gpu_peak(p) for p in paths]),
            })
        a, b = sides
        ratio = b["run"] / a["run"] if a["run"] and b["run"] else None
        if ratio:
            ratios.append(ratio)
        builds.append((key, branch[key][0]))

        def updown(d):
            return f"{d.get('evaluation uploads', '–')}/{d.get('evaluation downloads', '–')}"

        def mb(d):
            return f"{d.get('evaluation upload bytes', '–')}/{d.get('evaluation download bytes', '–')}"

        print(f"| {key[0]} | {key[1]} | {fmt(a['build'])} | {fmt(b['build'])} | {fmt(a['run'])} | {fmt(b['run'])} | "
              f"{fmt(ratio)} | {updown(a['dev'])} | {updown(b['dev'])} | {mb(a['dev'])} | {mb(b['dev'])} | "
              f"{a['dev'].get('evaluation syncs', '–')}/{b['dev'].get('evaluation syncs', '–')} | {fmt(a['gpu'], 0)} | "
              f"{fmt(b['gpu'], 0)} | {'same' if a['checksum'] == b['checksum'] else 'differ'} |")
    if ratios:
        print(f"\nEvaluation branch ÷ main: geometric mean {common.gmean(ratios):.3f} over {len(ratios)} cases, "
              f"range {min(ratios):.3f}–{max(ratios):.3f}.")
    print("\n## The build by part (branch, launch a)\n")
    parts = None
    for key, path in builds:
        rows = common.build_rows(path)
        if not rows:
            continue
        r = rows[0]
        if parts is None:
            parts = [k for k in r if k != "ε"]
            print("| row | ε | " + " | ".join(parts) + " |")
            print("| --- | --- |" + " ---: |" * len(parts))
        print(f"| {key[0]} | {key[1]} | " + " | ".join(r.get(k, "–") for k in parts) + " |")


def fit(points):
    """Least squares a + b x over (x, y) points."""
    n = len(points)
    if n < 2:
        return None
    mx = sum(x for x, _ in points) / n
    my = sum(y for _, y in points) / n
    sxx = sum((x - mx) ** 2 for x, _ in points)
    if sxx == 0:
        return None
    b = sum((x - mx) * (y - my) for x, y in points) / sxx
    return my - b * mx, b


def unit_costs(directory, prefix):
    """[(row, ε, level, p, M2L family, kind, thread-ns per unit)] of the launches `prefix`-* in `directory`."""
    out = []
    for (row, eps), paths in sorted(launches(directory, prefix).items()):
        for path in paths:
            levels = {(l.eps, l.level): l for l in common.compare_levels(path)}
            for (e, level), counts in work_rows(path).items():
                lv = levels.get((e, level))
                if not lv:
                    continue
                for kind in ("P2P", "M2P", "P2L", "M2L"):
                    count = counts.get(kind, 0.0)
                    seconds = lv.seconds.get(kind, 0.0)
                    if count > 0 and seconds > 0:
                        out.append((row, e, level, lv.p, lv.m2l, kind, seconds * THREADS * 1e9 / count))
    return out


def level_calls(directory, prefix):
    """[(kind, p, count, seconds)] of every level call of P2P, M2P and P2L with work and time."""
    out = []
    for paths in launches(directory, prefix).values():
        for path in paths:
            levels = {(l.eps, l.level): l for l in common.compare_levels(path)}
            for (e, level), counts in work_rows(path).items():
                lv = levels.get((e, level))
                if not lv:
                    continue
                for kind in ("P2P", "M2P", "P2L"):
                    c, s = counts.get(kind, 0.0), lv.seconds.get(kind, 0.0)
                    if c > 0 and s > 0:
                        out.append((kind, lv.p, c, s))
    return out


def lstsq(rows, y):
    """Least squares by the normal equations (a few unknowns)."""
    n = len(rows[0])
    a = [[sum(r[i] * r[j] for r in rows) for j in range(n)] for i in range(n)]
    b = [sum(r[i] * v for r, v in zip(rows, y)) for i in range(n)]
    for i in range(n):
        k = max(range(i, n), key=lambda r: abs(a[r][i]))
        a[i], a[k], b[i], b[k] = a[k], a[i], b[k], b[i]
        for r in range(i + 1, n):
            f = a[r][i] / a[i][i]
            a[r] = [x - f * y for x, y in zip(a[r], a[i])]
            b[r] -= f * b[i]
    x = [0.0] * n
    for i in reversed(range(n)):
        x[i] = (b[i] - sum(a[i][j] * x[j] for j in range(i + 1, n))) / a[i][i]
    return x


def refit(directory):
    """The costs with a per-call term (seconds = t0 + count (a + b (p + 1)²)), and the long calls' medians (≥ 2 ms)."""
    t = THREADS * 1e9
    print("### Refit\n")
    for prefix, name in (("dev", "device"), ("ours", "host")):
        calls = level_calls(directory, prefix)
        p2p = [(c, s) for k, _, c, s in calls if k == "P2P"]
        if len(p2p) < 3:
            continue
        t0, a = lstsq([[1, c] for c, _ in p2p], [s for _, s in p2p])
        print(f"- {name}: P2P {t0 * 1e6:.0f} µs per call, {a * t:.3f} thread-ns per interaction")
        for kind in ("M2P", "P2L"):
            pts = [(p, c, s) for k, p, c, s in calls if k == kind]
            if len(pts) < 4:
                continue
            t0k, ak, bk = lstsq([[1, c, c * (p + 1) ** 2] for p, c, _ in pts], [s for *_, s in pts])
            cross = [(ak * t + bk * t * (p + 1) ** 2) / (a * t) for p in (5, 10, 15, 20)]
            print(f"  - {kind}: {t0k * 1e6:.0f} µs per call, {ak * t:.0f} + {bk * t:.2f} (p + 1)² thread-ns per point; "
                  f"crossover at p = 5, 10, 15, 20: {', '.join(f'{x:.0f}' for x in cross)}")
        long = [x for x in calls if x[3] >= 2e-3]
        lp2p = median([s * t / c for k, _, c, s in long if k == "P2P"])
        print(f"  - calls of at least 2 ms: P2P {fmt(lp2p, 2)} thread-ns per interaction")
        for kind in ("M2P", "P2L"):
            byp = {}
            for k, p, c, s in long:
                if k == kind:
                    byp.setdefault(p, []).append(s * t / c)
            cells = [f"p = {p}: {median(v):.0f} (N = {median(v) / lp2p:.0f})" for p, v in sorted(byp.items())]
            print(f"  - {kind} per point: " + ", ".join(cells))
    print()


def kinds(out):
    directory = Path(out) / "kinds"
    for prefix, name in (("dev", "the device (CUDA, 1 × 72, every call synced)"), ("ours", "the host (1 × 72)")):
        costs = unit_costs(directory, prefix)
        print(f"## {name}: thread-ns per unit\n")
        p2p = [c[6] for c in costs if c[5] == "P2P"]
        print(f"P2P per interaction: median {fmt(median(p2p), 2)} over {len(p2p)} level calls "
              f"(NEON's table {NEON_P2P}).\n")
        for kind in ("M2P", "P2L"):
            points = [((c[3] + 1) ** 2, c[6]) for c in costs if c[5] == kind]
            f = fit(points)
            if f and p2p:
                a, b = f
                cross = [(a + b * (p + 1) ** 2) / median(p2p) for p in (5, 10, 15, 20)]
                na, nb = NEON_WX[kind]
                neon = [(na + nb * (p + 1) ** 2) / NEON_P2P for p in (5, 10, 15, 20)]
                print(f"{kind}: a + b (p + 1)² = {a:.1f} + {b:.3f} (p + 1)² over {len(points)} level calls; "
                      f"crossover at p = 5, 10, 15, 20: {', '.join(f'{x:.0f}' for x in cross)} points "
                      f"(NEON's {', '.join(f'{x:.0f}' for x in neon)}).")
        m2l = {}
        for c in costs:
            if c[5] == "M2L":
                m2l.setdefault((c[4].split(" ")[0], c[3]), []).append(c[6])
        print("\n| M2L family | p | thread-ns per V pair (median) | level calls |\n| --- | ---: | ---: | ---: |")
        for (family, p), values in sorted(m2l.items()):
            print(f"| {family} | {p} | {fmt(median(values), 1)} | {len(values)} |")
        print()
    refit(directory)
    # A33: the diagonal levels' S → F share of their M2L seconds.
    print("## The diagonal levels' S → F share (A33)\n")
    print("| row | ε | S → F s | diagonal levels' M2L s | share |\n| --- | --- | ---: | ---: | ---: |")
    for (row, eps), paths in sorted(launches(directory, "dev").items()):
        path = paths[0]
        s2f = common.number(device_row(path).get("S → F s"), 0.0)
        m2l = sum(l.seconds.get("M2L", 0.0) for l in common.compare_levels(path) if l.m2l.startswith("diagonal"))
        if m2l > 0:
            print(f"| {row} | {eps} | {s2f:.4f} | {m2l:.4f} | {s2f / m2l:.3f} |")


def leaf(out):
    sizes = {}
    for d in sorted(Path(out).glob("leaf-*-*")):
        size = int(d.name.split("-")[1])
        for key, paths in launches(d).items():
            rows = [ours(p) for p in paths]
            entry = sizes.setdefault((key, size), {"build": [], "run": []})
            entry["build"] += [r.build for r in rows if r]
            entry["run"] += [r.run for r in rows if r]
    print("| row | ε | leaf size | build (median) | evaluation (median) | evaluation spread | launches |")
    print("| --- | --- | ---: | ---: | ---: | ---: | ---: |")
    for ((row, eps), size), e in sorted(sizes.items()):
        runs = e["run"]
        spread = (max(runs) - min(runs)) / median(runs) if runs and median(runs) else None
        print(f"| {row} | {eps} | {size} | {fmt(median(e['build']))} | {fmt(median(runs))} | {fmt(spread)} | "
              f"{len(runs)} |")


def summary(path):
    """The `summary:` line's key=value fields of a scaling log."""
    for line in Path(path).read_text().splitlines():
        if line.startswith("summary:"):
            return dict(f.split("=", 1) for f in line[len("summary:"):].split() if "=" in f)
    return {}


def lalpha(out, write=None):
    rows = []
    print("| case | " + " | ".join(f"α {k}" for k in KINDS) + " | N_W | N_X |")
    print("| --- |" + " ---: |" * (len(KINDS) + 2))
    for path in sorted(Path(out).glob("lalpha-*.log")):
        s = summary(path)
        if "alpha_ns" not in s:
            continue
        alpha = [float(x) for x in s["alpha_ns"].split(",")]
        a = dict(zip(KINDS, alpha))
        nw = a["M2P"] / a["P2P"] if a["P2P"] else None
        nx = a["P2L"] / a["P2P"] if a["P2P"] else None
        name = path.name[len("lalpha-"):-len(".log")]
        rows.append((name, nw, nx))
        print(f"| {name} | " + " | ".join(f"{x:.3f}" for x in alpha) + f" | {fmt(nw, 1)} | {fmt(nx, 1)} |")
    if write:
        with open(write, "w") as f:
            for name, nw, nx in rows:
                if nw and nx:
                    f.write(f"{name} {nw:.1f},{nx:.1f}\n")


def ab(out, name):
    sides = {"a": {}, "b": {}}
    for d in sorted(Path(out).glob(f"ab-{name}-*")):
        side = d.name.split("-")[-1][0]
        for key, paths in launches(d).items():
            for p in paths:
                r = ours(p)
                if r:
                    sides[side].setdefault(key, []).append(r)
    print("| row | ε | eval A | eval B | B ÷ A | spread A | spread B | build A | build B | φ A | φ B | ∇φ A | ∇φ B | "
          "checksums |")
    print("| --- | --- |" + " ---: |" * 11 + " --- |")
    ratios, slower = [], []
    for key in sorted(set(sides["a"]) & set(sides["b"])):
        a, b = sides["a"][key], sides["b"][key]
        ea, eb = median([r.run for r in a]), median([r.run for r in b])

        def spread(rows, m):
            runs = [r.run for r in rows if r.run is not None]
            return (max(runs) - min(runs)) / m if runs and m else None

        ratio = eb / ea if ea and eb else None
        if ratio:
            ratios.append(ratio)
            if ratio > 1.03:
                slower.append((key, ratio))
        same = {r.checksum for r in a} == {r.checksum for r in b}
        print(f"| {key[0]} | {key[1]} | {fmt(ea)} | {fmt(eb)} | {fmt(ratio)} | {fmt(spread(a, ea))} | "
              f"{fmt(spread(b, eb))} | {fmt(median([r.build for r in a]))} | {fmt(median([r.build for r in b]))} | "
              f"{a[0].phi:.2e} | {b[0].phi:.2e} | {a[0].grad:.2e} | {b[0].grad:.2e} | {'same' if same else 'differ'} |")
    if ratios:
        print(f"\nB ÷ A: geometric mean {common.gmean(ratios):.3f}, median {median(ratios):.3f} over {len(ratios)} cases; "
              f"slower than 1.03×: {', '.join(f'{k[0]} {k[1]} {r:.3f}' for k, r in slower) or 'none'}.")


def lnear(out):
    cases = {}
    for path in sorted(Path(out).glob("lnear-*.log")):
        m = re.match(r"^lnear-(?P<case>.+)-(?P<rule>cost|device)-(?P<n>\d+)\.log$", path.name)
        if not m:
            continue
        s = summary(path)
        cases.setdefault(m["case"], {}).setdefault(m["rule"], []).append(s)
    print("| case | crossovers (host model) | crossovers (device) | eval ms host model | eval ms device | ratio | "
          "spread host model | spread device |")
    print("| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |")
    for case, rules in sorted(cases.items()):
        med, spread, cross = {}, {}, {}
        for rule, summaries in rules.items():
            times = [common.number(s.get("wall_ms")) for s in summaries]
            times = [t for t in times if t is not None]
            med[rule] = median(times)
            spread[rule] = (max(times) - min(times)) / med[rule] if times and med[rule] else None
            cross[rule] = summaries[0].get("near_crossovers", "–")
        ratio = med.get("device") / med.get("cost") if med.get("device") and med.get("cost") else None
        print(f"| {case} | {cross.get('cost')} | {cross.get('device')} | {fmt(med.get('cost'))} | "
              f"{fmt(med.get('device'))} | {fmt(ratio)} | {fmt(spread.get('cost'))} | {fmt(spread.get('device'))} |")


def selftest():
    assert fit([(1, 3), (2, 5), (3, 7)]) == (1.0, 2.0)
    assert median([3, None, 1, 2]) == 2
    assert _LAUNCH.match("dev-w1-100-1e-6-1x72-a.md")["row"] == "w1-100"
    print("selftest: ok")


def main(argv):
    if len(argv) < 2:
        print(__doc__)
        return 2
    stage = argv[1]
    if stage == "selftest":
        selftest()
    elif stage == "residency":
        residency(argv[2])
    elif stage == "kinds":
        kinds(argv[2])
    elif stage == "leaf":
        leaf(argv[2])
    elif stage == "lalpha":
        lalpha(argv[2], argv[3] if len(argv) > 3 else None)
    elif stage == "lnear":
        lnear(argv[2])
    elif stage == "ab":
        ab(argv[2], argv[3])
    else:
        print(__doc__)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
