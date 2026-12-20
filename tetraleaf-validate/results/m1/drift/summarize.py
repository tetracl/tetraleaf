"""Generate A6 and A6-bits in a fresh copy of the Slurm drift job directory."""
import argparse
import hashlib
from math import isfinite
from pathlib import Path
import re
import runpy
from statistics import median

tools = Path(__file__).resolve().parents[4] / "tools/helmholtz"
group = runpy.run_path(str(tools / "tasks/group-c-tables.py"))
common = group["common"]


def require(ok, key):
    if not ok:
        raise ValueError(key)


def rows(path, eps, layout, count):
    data = common.accuracy_rows(path)
    require(len(data) == count and "release build" in path.read_text(), path)
    for row in data:
        require(row["Workload"] == "W3 (N = 1000000)" and row["N"] == "1000000"
                and row["kD"] == "200" and row["degrees"] == f"ε = {eps}"
                and row["P2P"] == "avx512" and row["charges"] == "complex"
                and row["m"] == "1" and "/diag" not in row["M2L"]
                and "planewave" in row["M2L"] and "/vcost/wxcost" in row["M2L"]
                and row["ranks × threads"] == layout.replace("x", " × "), path)
        require(all(0 < float(row[k]) <= float(eps) for k in ("φ", "∇φ")), path)
    return data


def trial(path, eps, layout, mode, side):
    # Identify the controls from the command line as well as the filenames.
    log = path.with_suffix(".err").read_text()
    command, = [line for line in log.splitlines() if line.startswith("# mpirun ")]
    binary = command.split(" --levels ")[0].split()[-1]
    pool = re.search(r"/target/drift-[0-9]+/target/release/examples/helmholtz_accuracy$", binary)
    require(binary.endswith("/target/release/examples/helmholtz_accuracy"), path)
    require("FAILED:" not in log and ("--interleave=all" in command) == ("interleave" in mode)
            and bool(pool) == (side == "pool"), path)
    if layout == "2x20":
        require(all(f"rank {i} bound to socket {i}[" in log for i in (0, 1)), path)
    suffix = "4 --diagonal off" if mode.endswith("eval4") else "2 --diagonal off,off,off,off"
    require(command.endswith("--evaluations " + suffix), path)
    return rows(path, eps, layout, 1 if mode.endswith("eval4") else 4)


def assemble(root, check):
    bits, timings = [], []
    production = (root / "control-only").is_file()
    require(not production or not (root / "pool").exists(), root)
    sides = ("control",) if production else ("control", "pool")
    for eps in ("1e-6", "1e-8"):
        reference = checksum = None
        for side in sides:
            folder = root / side
            require(len(list((folder / "drift").glob("*.md"))) == 24, folder)
            require(len(list(folder.glob("*.bits-*"))) == 24, folder)
            for mode in ("1x40-off4", "2x20-off4", "1x40-interleave-off4", "1x40-eval4"):
                layout = mode.split("-")[0]
                samples = []
                for rnd in range(1, 4):
                    path = folder / "drift" / f"w3-200-{eps}-{mode}-r{rnd}.md"
                    data = trial(path, eps, layout, mode, side)
                    checksum = checksum or data[0]["checksum"]
                    require(all(r["checksum"] == checksum for r in data), path)
                    times = [float(r["evaluate s"]) for r in data]
                    numa = group["numa_share"](path.with_suffix(".numa"))
                    require(numa and all(isfinite(t) and t > 0 for t in times + list(numa)), path)
                    samples.append([numa[2], *times])
                values = [median(col) for col in zip(*samples)]
                timings.append(f"{side}-{eps}-{mode} " + " ".join(map(str, values)))
            for ranks in (1, 2):
                case = f"w3-1000000-200-{eps}-{ranks}x{40 // ranks}"
                data = rows(folder / f"{case}.md", eps, case.split("-")[-1], 4)
                for i, row in enumerate(data, 1):
                    require(row["checksum"] == checksum, case)
                    digest = hashlib.sha256()
                    words = 0
                    for rank in range(ranks):
                        path = folder / f"{case}.{i}.bits-{rank}"
                        block = path.read_bytes()
                        require(len(block) == 64_000_000 // ranks, path)
                        words += len(block) // 8
                        digest.update(block)
                    reference = reference or digest.hexdigest()
                    require(digest.hexdigest() == reference, path)
                    bits.append(f"{side}-{case}.{i} {words} {digest.hexdigest()}")
    for name, lines in (("A6", timings), ("A6-bits", bits)):
        text = "\n".join(lines) + "\n"
        if check:
            require((root / name).read_text() == text, name)
        else:
            (root / name).write_text(text)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    assemble(args.directory, args.check)
