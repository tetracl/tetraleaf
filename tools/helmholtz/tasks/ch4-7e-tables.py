"""Write A8 and print the break-even analysis of the two NEON sweeps."""
from decimal import Decimal
from math import ceil, cos, pi
from pathlib import Path
import re
from statistics import median
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402


def cases():
    for name in ("w1", "w2"):
        for kd in (250, 500, 1000):
            for layout in ("1x72", "4x18"):
                yield "leaves", name, kd, "1e-6", layout
    for name in ("w1", "w3", "cube", "sphere", "plummer", "clusters"):
        frequencies = {"w1": (10, 30, 100), "w3": (10, 30)}
        for kd in frequencies.get(name, (1, 10, 100)):
            for eps in ("1e-3", "1e-6", "1e-8"):
                yield "matrix", name, kd, eps, "1x72"


def require(ok, path):
    if not ok:
        raise ValueError(path)


def problem(name, kd):
    # The Fibonacci sphere has uniformly spaced z midpoints. W2 replaces
    # the polar cap with the cap of a sphere sampled ten times as densely.
    n = ceil(100 * kd**2 / (4 * pi))
    if name == "w1":
        return "W1", n
    if name == "w2":
        fraction = (1 - cos(pi / 6)) / 2
        return "W2", n - round(n * fraction) + round(10 * n * fraction)
    if name == "w3":
        n = ceil(1000 * (kd / (2 * pi))**3)
        return f"W3 (N = {n})", n
    return f"W4 {name} (N = 100000)", 100000


def trial(path, stage, name, kd, eps, layout, leaf):
    text = path.read_text(encoding="utf-8")
    require("Settings named: --settings defaults" in text.splitlines()
            and "\nSources:" not in text and "φ step: product" in text.splitlines()
            and "release build" in text
            and "Machine: Neoverse-V2" in text and "Density: random" in text
            and "OPENBLAS_NUM_THREADS=1\n" in text, path)
    evaluations, = re.findall(r"Σ \| – \| evaluate [\d.]+ s(.*?) \|", text)
    require(evaluations.startswith(" (of 2; first ") if stage == "matrix" else not evaluations, path)
    main, = common.accuracy_rows(path)
    build, = common.build_rows(path)
    # Only the main table expands the M2L description with per-level choices.
    suffix = f"/diagauto/interp/vcost/wxcost/vbox/prune 1e-2:0/n{leaf}"
    require(build["M2L"] == "auto ≤ 10, pw ≥ 11" + suffix, path)
    workload, n = problem(name, kd)
    for row in (main, build):
        require(row["Workload"] == workload and row["N"] == str(n) and row["kD"] == str(kd)
                and row["ε"] == eps and row["M2L"].endswith(suffix)
                and row["ranks × threads"] == layout.replace("x", " × ")
                and row["checksum"] == main["checksum"], path)
    require(main["P2P"] == "neon" and main["charges"] == "complex" and main["m"] == "1"
            and re.fullmatch("[0-9a-f]{16}", main["checksum"]), path)
    errors = [float(main[k]) / float(eps) for k in ("φ", "∇φ")]
    require(all(0 <= x <= 1 for x in errors), path)
    times = [Decimal(build[k]) * 1000000 for k in ("build s", "evaluate s")]
    require(all(t.is_finite() and t > 0 for t in times), path)
    return main["checksum"], times, errors


def compare(a, b, c, d):
    """Winner for one solve and first integer n where the other wins strictly."""
    if a + b > c + d:
        a, b, c, d = c, d, a, b
        winner = 256
    else:
        winner = 128
    switch = int((c - a) // (b - d)) + 1 if b > d else None
    return winner, switch


def number(value):
    return format(value.normalize(), "f")


def summarize(root):
    seen, checksums, rows, errors = set(), {}, [], []
    print("| Case | Build / eval 128 (ms) | Build / eval 256 (ms) | Winner | Switch at n |")
    print("| --- | ---: | ---: | ---: | ---: |")
    for stage, name, kd, eps, layout in cases():
        label = f"{name}-{kd}-{eps}-{layout}"
        key = label if stage == "leaves" else "ch4.0d3-" + label.replace(
            "plummer", "plum").replace("clusters", "clus")
        times, totals = [], []
        for leaf in (128, 256):
            samples = []
            for r in range(1, 4 if stage == "leaves" else 3):
                path = root / stage / f"{label}-leaf{leaf}-r{r}.md"
                seen.add(path)
                checksum, pair, error = trial(path, stage, name, kd, eps, layout, leaf)
                require(checksums.setdefault((name, kd, eps, leaf), checksum) == checksum, path)
                samples.append(pair)
                errors.append(error)
            times.extend(median(column) for column in zip(*samples))
            totals.append([sum(pair) for pair in samples])
        winner, switch = compare(*times)
        rows.append(" ".join([key, str(winner), *map(number, times)]))
        overlap = max(map(min, totals)) <= min(map(max, totals))
        a, b, c, d = (number(t / 1000) for t in times)
        print(f"| {label} | {a} / {b} | {c} / {d} | {winner}{'†' if overlap else ''} | {switch or '–'} |")
    require(seen == set(root.glob("*/*.md")), root)
    print("Max error / ε", *map(max, zip(*errors)))
    (root / "A8").write_text("\n".join(rows) + "\n", encoding="utf-8")


if __name__ == "__main__":
    summarize(Path(sys.argv[1]))
