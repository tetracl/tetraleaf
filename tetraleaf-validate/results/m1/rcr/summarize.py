"""Prepare A10 and the raw files for M1_RESULTS from two run.sh directories."""
import hashlib
import math
from pathlib import Path
import re
import shutil
import struct
import sys


def fields(path, tag):
    rows = [line for line in path.read_text().splitlines() if tag in line]
    if len(rows) != 1:
        raise ValueError((path, tag))
    return [v.strip() for v in rows[0].split("|")[1:-1]]


def check(folder, c, out, errors, bits):
    key = f"w1-500-L2-p131-{c}"
    measurements = {}
    base = folder / "base.bits-0"
    if base.stat().st_size != 8 * 8 * 1989437:
        raise ValueError(base)
    reference = hashlib.sha256(base.read_bytes()).hexdigest()
    digests = []
    pair = [list(struct.iter_unpack("<Q", (folder / (mode + ".bin")).read_bytes()))
            for mode in ("ordered", "lanes")]
    if not all(len(p) == 2 * 132**2 for p in pair):
        raise ValueError("incomplete pair")
    print(key, "changed words", sum(a != b for a, b in zip(*pair)))
    for run in ("scalar", "batched", "batched1", "scalar1", "batched2", "scalar2"):
        level = fields(folder / run, "| 2 | 131 | rotation by pairs |")
        log = (folder / (run + ".err")).read_text()
        width = 8 if run.startswith("batched") else 1
        threads = 1 if run.endswith("1") else c
        marker = f"level two: 2504 pairs, width {width}, {threads} threads"
        samples = re.findall(r"^sample errors (\S+) (\S+)$", log, re.M)
        if (log.splitlines().count(marker) != 1 or len(samples) != 1
                or level[:4] != ["W1", "1989437", "500", "CH3.3 ε = 1e-6"]
                or "/rcr-pairs" not in level[4] or level[5] != f"1 × {c}" or level[9] != "2504"):
            raise ValueError(run)
        data = folder / (run + ".bits-0")
        digest = hashlib.sha256(data.read_bytes()).hexdigest()
        if digest != reference or data.stat().st_size != base.stat().st_size:
            raise ValueError(data)
        measurements[run] = float(level[10])
        if not math.isfinite(measurements[run]) or measurements[run] <= 0:
            raise ValueError(level)
        print(run, measurements[run], samples[0])
        if run in ("scalar", "batched"):
            shutil.copyfile(data, out / f"{key}.{run}")
            digests.extend([str(data.stat().st_size // 8), digest])
            if run == "scalar":
                baseline = samples[0]
            else:
                for field, a, b in zip(("potential", "gradient"), baseline, samples[0]):
                    errors.append(f"{key}-{field} {a} {b}\n")
    bits.append(f"{key} {' '.join(digests)}\n")
    for side in ("scalar", "batched"):
        node = (measurements[side] + measurements[side + "2"]) / 2
        efficiency = measurements[side + "1"] / (node * c)
        if not math.isfinite(efficiency) or efficiency <= 0:
            raise ValueError(side)
        print(side, "mean", node, "efficiency", efficiency)


if __name__ == "__main__":
    x86, arm, dest = map(Path, sys.argv[1:])
    dest.mkdir()
    errors, bits = [], []
    for folder, cores in [(x86, 40), (arm, 72)]:
        check(folder, cores, dest, errors, bits)
    (dest / "A10").write_text("".join(errors))
    (dest / "A10-bits").write_text("".join(bits))
