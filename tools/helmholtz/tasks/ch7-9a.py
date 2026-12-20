"""M1.T9. Run on the reserved, prechecked GH200 from the workspace root."""

import math
import os
from pathlib import Path
from statistics import median
import subprocess
import sys
import time

ROOT = Path(sys.argv[1])
BINARY = Path(os.environ.get("CARGO_TARGET_DIR", "target")) / "release/examples/cuda_leaves"
CASES = "w1-100 w1-500 w2-100 w2-500 w3-100 w3u-200 cube-10 clus-10 dp-w1-100".split()
SIZES = (100000, 1000000, 10000000)
CAP = dict(zip(SIZES, (62387, 623875, 6238748)))
LEAVES = (64, 128, 256, 512, 1024)


def quiet():
    # Exclude the driver itself. Keep sampling load during long launches separately.
    gpu = subprocess.check_output(["nvidia-smi", "--query-compute-apps=pid",
                                   "--format=csv,noheader"])
    processes = subprocess.check_output(["ps", "-eo", "pid=,pcpu=,comm="], text=True)
    other = sum(float(cpu) for pid, cpu, cmd in (s.split(None, 2) for s in processes.splitlines() if s.strip())
                if int(pid) != os.getpid() and cmd != "ps")
    return not gpu.strip() and other <= 50


def launch(stage, case, size, eps, number, leaf):
    kind, kd = case.rsplit("-", 1)
    dist = {"dp-w1": "w1", "w3u": "w3", "cube": "w4-cube", "clus": "w4-clusters"}
    workload = f"{dist.get(kind, kind)}:{CAP[size] if kind == 'w2' else size}"
    n = 99999 if workload == "w2:62387" else size
    sources = "dipoles" if kind == "dp-w1" else "charges"
    stem = f"{stage}-{case}-{n}-{eps}-{number}-{leaf}"
    path = ROOT / stem
    if not path.exists():
        if sys.argv[2] != stage:
            raise ValueError(f"missing {stem}")
        while not quiet():
            time.sleep(10)
        print(time.ctime(), stem, os.getloadavg(), flush=True)
        cmd = ["timeout", "1800", "mpirun", "--map-by", "slot:PE=72", "--bind-to",
               "core", "-n", "1", BINARY, str(ROOT / "cache"), workload, str(n),
               kd, eps, sources, str(leaf)]
        with (ROOT / (stem + ".err")).open("w") as log:
            data = subprocess.check_output(cmd, stderr=log, stdin=subprocess.DEVNULL)
        with path.open("xb") as output:
            output.write(data)
    elif sys.argv[2] == stage:
        raise ValueError(f"existing launch {stem}, use a fresh directory")
    values = list(map(float, path.read_text().split()))
    if (len(values) != (8 if n <= 100000 else 6)
            or values[:2] != [n, 128 if leaf == "default" else leaf]
            or not all(math.isfinite(v) and v >= 0 for v in values)
            or min(values[2:4]) <= 0):
        raise ValueError(stem)
    return values


def sweep():
    lines = []
    for size in SIZES:
        for case in ("w1-500", "w2-500", "w3u-200", "cube-10", "clus-10"):
            groups = {leaf: [] for leaf in LEAVES}
            for direction in (LEAVES, reversed(LEAVES)):
                for leaf in direction:
                    group = groups[leaf]
                    for _ in range(2):
                        group.append(launch("sweep", case, size, "1e-6", len(group), leaf))
            for leaf, group in groups.items():
                n, _, build, evaluation, *_ = zip(*group)
                spread = (max(evaluation) - min(evaluation)) / median(evaluation)
                lines.append(f"{case}-{int(n[0])}-{leaf} {median(build):.9g} "
                             f"{median(evaluation):.9g} {spread:.6g}")
            (ROOT / "A9-sweep").write_text("\n".join(lines) + "\n")


def candidate():
    # Minimise the typical relative evaluation cost within each size tier.
    # Normalise before pooling so fast workloads carry equal weight.
    ratios = {}
    for line in (ROOT / "A9-sweep").read_text().splitlines():
        identifier, _, seconds, _ = line.split()
        key, leaf = identifier.rsplit("-", 1)
        ratios.setdefault(key, {})[int(leaf)] = float(seconds)
    if len(ratios) != 15:
        raise ValueError("incomplete sweep")
    choices = {}
    for size in SIZES:
        rows = [row for key, row in ratios.items()
                if max(100000, int(key.rsplit("-", 1)[1])) == size]
        if len(rows) != 5:
            raise ValueError(size)
        costs = {leaf: median(row[leaf] / row[128] for row in rows) for leaf in LEAVES}
        print(size, costs, flush=True)
        choices[size] = min(costs, key=costs.get)
    return choices


def confirm(choices):
    if all(choices[size] == 128 for size in SIZES):
        raise ValueError("confirmation must exercise a distinct candidate")
    lines, gains, noise = [], [], []
    allowed = True
    for case in CASES:
        for size in SIZES:
            for eps in ("1e-3", "1e-6"):
                series = [launch("confirm", case, size, eps, i,
                                 "default" if side == "A" else choices[size])
                          for i, side in enumerate("ABBAAB")]
                n, leaf, build, evaluation, p, g, *full = zip(*series)
                a, b = (0, 3, 4), (1, 2, 5)
                baseline = [evaluation[i] for i in a]
                ratio = median(evaluation[i] for i in b) / median(baseline)
                gains.append(1 - ratio)
                noise.append((max(baseline) - min(baseline)) / median(baseline))
                allowed &= ratio <= 1.03
                key = f"{case}-{int(n[0])}-{eps}"
                builds = [median(build[i] for i in side) for side in (a, b)]
                sample = max(field[i] for field in (p, g) for i in b)
                values = [key, *evaluation, *builds, int(leaf[0]), int(leaf[1]), sample]
                lines.append(" ".join(map(str, values)))
                if leaf[0] != leaf[1]:
                    allowed &= sample <= float(eps)
                    if full:
                        error = max(field[i] for field in full for i in b)
                        lines.append(f"{key}-full {error}")
                        allowed &= error <= float(eps)
    print("median gain", median(gains), "noise", median(noise), "max ratio", 1 - min(gains))
    passed = allowed and median(gains) > median(noise)
    lines.append(f"decision {int(passed)} 0")
    (ROOT / "A9").write_text("\n".join(lines) + "\n")


stage = sys.argv[2]
if stage not in ("sweep", "confirm", "report"):
    raise ValueError(stage)
(ROOT / "cache").mkdir(parents=True, exist_ok=True)
sweep()
if stage != "sweep":
    confirm(candidate())
