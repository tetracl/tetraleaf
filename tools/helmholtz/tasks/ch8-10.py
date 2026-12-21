"""Assemble A5 from the two group C ranks runs per machine (M1_WAVES=1).

Run with DIR containing private/ranks and shared/ranks from both systems.
Outputs in DIR include both complete, point-ordered sides for live replay.
"""
import hashlib
import math
from pathlib import Path
import runpy
import sys

tables = runpy.run_path(str(Path(__file__).resolve().parents[1] / "ch4-3b1-fit.py"))["tables"]


def require(ok, context):
    if not ok:
        raise ValueError(context)


def trial(prefix, c, r, eps, n, kind):
    path = Path(f"{prefix}.md")
    data = tables(path)
    text = path.read_text()
    require("Settings named: --settings defaults" in text and "Density: random" in text
            and "release build" in text, path)
    row, = data[""]
    require(row["N"] == str(n) and row["kD"] == "500" and row["degrees"] == f"ε = {eps}"
            and row["Workload"] == ("W1" if n != 1000000 else "W3 (N = 1000000)")
            and row["ranks × threads"] == f"{r} × {c // r}" and row["charges"] == "complex"
            and row["m"] == "1" and row["P2P"] == {40: "avx512", 72: "neon"}[c]
            and "/node " in row["M2L"], path)
    require(all(0 < float(row[k]) <= float(eps) for k in ("φ", "∇φ")), path)
    levels = data["M2L per level"]
    # The report omits levels without any V pairs.
    active = [int(x["level"]) for x in levels if x["level"] != "Σ"]
    require(active == sorted(set(active)) and min(active) >= 2 and max(active) < int(row["levels"]), path)
    level, = [x for x in levels if x["level"] == "4"]
    require(level["p"] == ("41" if eps == "1e-6" else "45"), path)
    if kind == "off":
        require("/diag" not in row["M2L"] and level["ran"].startswith("planewave "), path)
    else:
        flag = "/diagauto:form/" if kind == "form" else "/diagauto/"
        require(flag in row["M2L"], path)
    return row, levels, level, data["Diagonal-form scratch"]


def compare(root, c, r, case, eps, n):
    key = f"{case}-{eps}-500-{r}x{c // r}"
    stem = f"{case[:2]}-500-{eps}-{r}x{c // r}"
    costs, hashes, layouts, copies = [], [], [], []
    source_counts = []
    for side in ("private", "shared"):
        for kind in ("defaults", "form", "off"):
            prefix = root / side / "ranks" / f"{stem}-{kind}-r1"
            row, levels, level, scratch = trial(prefix, c, r, eps, n, kind)
            layout = [(x["level"], x["p"], x["ran"], x["V pairs"]) for x in levels if x["level"] != "Σ"]
            layouts.append((row["checksum"], layout))
        # Only 'off' forces every eligible level to use waves.
        sources, = [int(x["sources"]) for x in scratch if x["level"] == "4"]
        source_counts.append(sources)
        cost = float(level["waves s"]) * (c // r) * 1000 / sources
        require(math.isfinite(cost) and cost > 0, prefix)
        costs.append(cost)
        waves = {int(x["level"]) for x in levels if x["ran"].startswith("planewave ")}
        digest = hashlib.sha256()
        builds = [0] * int(row["levels"])
        with (root / f"{key}.{side}").open("wb") as out:
            for rank in range(r):
                records = Path(f"{prefix}.counts-{rank}").read_text().splitlines()
                require(len(records) == int(row["levels"]), prefix)
                for i, record in enumerate(records):
                    built, reused, size = map(int, record.split())
                    builds[i] += built
                    expected_owner = i in waves and (side == "private" or rank == 0)
                    require(size >= 0 and built == int(expected_owner)
                            and reused == 0 and (size > 0) == expected_owner, (prefix, rank, i))
                block = Path(f"{prefix}.bits-{rank}").read_bytes()
                require(len(block) == 64 * (n // r + int(rank < n % r)), (prefix, rank))
                out.write(block)
                digest.update(block)
        copies.append(builds[4])
        hashes.append(digest.hexdigest())
    require(layouts[:3] == layouts[3:] and hashes[0] == hashes[1], key)
    require(copies == [r, 1] and source_counts[0] == source_counts[1], key)
    return (f"{key} {costs[0]} {costs[1]} {copies[1]} 0 {copies[1]} {costs[1] / costs[0]}",
            f"{key} {8*n} {hashes[0]} {8*n} {hashes[1]}")


if __name__ == "__main__":
    directory = Path(sys.argv[1])
    summary, bits = [], []
    for cores in (40, 72):
        summary.append(f"fallback-{cores} 0")
        for ranks in (1, 2, 4, cores):
            for args in [("w3-1000000", "1e-8", 1000000), ("w1", "1e-6", 1989437),
                         ("w1", "1e-8", 1989437)]:
                price, identity = compare(directory, cores, ranks, *args)
                summary.append(price)
                bits.append(identity)
    for name, lines in [("A5", summary), ("A5-bits", bits)]:
        (directory / name).write_text("\n".join(lines) + "\n")
