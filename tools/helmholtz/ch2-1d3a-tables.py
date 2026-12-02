#!/usr/bin/env python3
"""tools/helmholtz/ch2-1d3a-tables.py: the tables of Helmholtz CH2.1d3a's report, Auto's M2L rule on
Yukawa (docs/helmholtz/tasks/CH2.1d3a.md), from the outputs of tools/helmholtz/ch2-1d3a-runs.sh.

    tools/helmholtz/ch2-1d3a-tables.py pairs <machine>=<out-dir> [...]
    tools/helmholtz/ch2-1d3a-tables.py levels <machine>=<out-dir> [...]
    tools/helmholtz/ch2-1d3a-tables.py rule <machine>:<isa>=<out-dir> [...]

`pairs` reads every `pairs-<isa>-c<c>-<a|b>.md` (`helmholtz_m2l --k 0+1` at c pairs per offset) and
prints, per machine and ISA, Rotation's time per pair over fused Batched's at each column count (the
mean of the two launches' ratios), then CH4.0's fit per degree (Batched over Rotation per pair as
a/c + b, least squares in 1/c) and m*, the column count at which Rotation over Batched reaches the
margin μ: a / (1/μ − b), `∞` where 1/μ ≤ b; at μ = 1.0, 1.15, 1.2 and 1.45 (CH4.0's margins).

`levels` reads every `<stage>-<p2p>-<tree>-<κ>-<ε>-<method>-<a|b>.md` (helmholtz_accuracy with
`--levels`, one M2L setting per launch) and prints, per machine and case (tree, κD, ε, threads), each
level's M2L seconds by the method that ran there (`ran`: rotation, batched, classes, planewave; the
mean of the launches that ran it, every launch of every setting counted), its degree as run, m̂, the
fastest method and Rotation's time over it; each setting's evaluation (mean of the launches) and the
largest spread between a setting's launches. Then a summary over every case's levels with V pairs:
per method that ran, the levels it is fastest on, by degree, and, on the levels whose waves are
raised (the planewave run's degree above Rotation's), the waves at p_w against Rotation and Batched at
p_l.

`rule` evaluates Yukawa's Batched rule at the constants of `CROSSOVER` and `MIN_COLUMNS` (which
mirror `tetraleaf_exec::helmholtz::{auto_yukawa_batched_max_degree, auto_yukawa_batched_min_columns}`;
`D_B=d` overrides the crossover) on each case's measured per-level times: a level runs Batched where
p ≤ d_b, m̂ ≥ m*(p) and Batched ran there in some launch, else Rotation; its M2L sum against the
per-level best of Rotation and Batched and against Rotation on every level, and the evaluation with
Rotation's M2L replaced by the rule's; the largest ratio to the best over the cases.

Python 3.9 standard library only; reads through `tools/helmholtz/common.py` (`tables`, `number`).
"""

import os
import re
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common  # noqa: E402

MARGINS = (1.0, 1.15, 1.2, 1.45)
METHODS = ("rotation", "batched", "classes", "planewave")
LAUNCH = re.compile(
    r"(?P<stage>levels1?|sweep|time)-(?P<p2p>[a-z0-9]+)-(?P<tree>.+)-(?P<kappa>[0-9.]+)-"
    r"(?P<eps>1e-\d+)-(?P<setting>rotation|batched-fused|classes|planewave|auto-pw|auto|sweep)-"
    r"(?P<order>[ab])\.md"
)


def machines(arguments):
    """`machine=directory` pairs."""
    out = []
    for a in arguments:
        machine, _, directory = a.partition("=")
        if not directory:
            sys.exit(f"expected <machine>=<out-dir>, got {a}")
        out.append((machine, directory))
    return out


def pairs(arguments):
    for machine, directory in machines(arguments):
        # (isa, p) -> {c: [Rotation / fused, ...]}
        ratios = defaultdict(lambda: defaultdict(list))
        for name in sorted(os.listdir(directory)):
            m = re.fullmatch(r"pairs-(\w+)-c(\d+)-[ab]\.md", name)
            if not m:
                continue
            isa, c = m.group(1), int(m.group(2))
            with open(os.path.join(directory, name), encoding="utf-8") as f:
                for line in f:
                    if not re.match(r"\| \d+ \|", line):
                        continue
                    row = common.cells(line)
                    rotation, fused = common.number(row[3]), common.number(row[18])
                    if rotation is None or fused is None:
                        continue
                    ratios[(isa, int(row[0]))][c].append(rotation / fused)
        for isa in sorted({k[0] for k in ratios}):
            keys = sorted(k for k in ratios if k[0] == isa)
            columns = sorted({c for k in keys for c in ratios[k]})
            launches = max(len(v) for k in keys for v in ratios[k].values())
            print(f"### {machine}, {isa}, Yukawa (one plane in and out)")
            print()
            print("Rotation's time per pair over fused Batched's at c pairs per offset (the mean of "
                  f"{launches} launches); the fit of Batched ÷ Rotation as a/c + b; m* at margin μ.")
            print()
            print("| p | " + " | ".join(f"c = {c}" for c in columns) + " | a | b | "
                  + " | ".join(f"m* μ = {mu}" for mu in MARGINS) + " |")
            print("| ---: |" + " ---: |" * (len(columns) + 2 + len(MARGINS)))
            for key in keys:
                means = {c: sum(v) / len(v) for c, v in ratios[key].items()}
                a, b = fit({c: 1.0 / r for c, r in means.items()})
                need = []
                for mu in MARGINS:
                    room = 1.0 / mu - b
                    need.append(f"{a / room:.1f}" if room > 0 and a / room > 0 else "∞")
                print(f"| {key[1]} | "
                      + " | ".join(f"{means[c]:.2f}" if c in means else "–" for c in columns)
                      + f" | {a:.3f} | {b:.3f} | " + " | ".join(need) + " |")
            print()


def fit(points):
    """Least squares of y = a/c + b over {c: y}."""
    xs = [1.0 / c for c in points]
    ys = list(points.values())
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    if sxx == 0:
        return 0.0, my
    a = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sxx
    return a, my - a * mx


def method(ran):
    """The method of a level row's `ran` cell."""
    for m in METHODS:
        if ran.startswith(m):
            return m
    return ran


def read(path):
    """A launch: its main row and its level rows (level, p, ran, pairs, seconds, m̂)."""
    found = common.tables(path)
    main = common.find_table(found, first="Workload")
    level_table = common.find_table(found, heading="M2L per level")
    if main is None or not main.rows or level_table is None:
        return None
    row = main.rows[0]
    levels = []
    evaluate = None
    for r in level_table.rows:
        if r["level"] == "Σ":
            m = re.search(r"evaluate ([0-9.]+) s", r["ran"])
            evaluate = float(m.group(1)) if m else None
            continue
        levels.append({
            "level": int(r["level"]),
            "p": int(r["p"]),
            "method": method(r["ran"]),
            "pairs": int(r["V pairs"]),
            "seconds": common.number(r["M2L s"]),
            "columns": common.number(r["m̂"]),
            "waves_eps": r.get("waves ε", "–"),
        })
    return {
        "evaluate": evaluate if evaluate is not None else common.number(row["evaluate s"]),
        "build": common.number(row["build s"]),
        "phi": common.number(row["φ"]),
        "grad": common.number(row["∇φ"]),
        "checksum": row["checksum"],
        "threads": row["ranks × threads"],
        "levels": levels,
    }


def collect(directory):
    """{(stage, p2p, tree, κ, ε): {setting: [launch, ...]}}."""
    cases = defaultdict(lambda: defaultdict(list))
    for name in sorted(os.listdir(directory)):
        m = LAUNCH.fullmatch(name)
        if not m:
            continue
        launch = read(os.path.join(directory, name))
        if launch is None:
            continue
        key = (m["stage"], m["p2p"], m["tree"], m["kappa"], m["eps"])
        cases[key][m["setting"]].append(launch)
    return cases


def level_times(settings):
    """{level: {method: (p, mean seconds)}} over every launch of every setting."""
    seen = defaultdict(lambda: defaultdict(list))
    for launches in settings.values():
        for launch in launches:
            for lv in launch["levels"]:
                # Levels without pairs, and times below the output's microsecond, say nothing.
                if lv["pairs"] == 0 or not lv["seconds"]:
                    continue
                seen[lv["level"]][(lv["method"], lv["p"])].append((lv["seconds"], lv["columns"]))
    out = {}
    for level, by in seen.items():
        out[level] = {}
        for (m, p), values in by.items():
            seconds = sum(v[0] for v in values) / len(values)
            columns = values[0][1]
            # One degree per method and level: the raised one where the waves ran raised.
            if m not in out[level] or p > out[level][m][0]:
                out[level][m] = (p, seconds, columns)
    return out


def levels(arguments):
    summary = defaultdict(list)
    raised = []
    for machine, directory in machines(arguments):
        cases = collect(directory)
        print(f"## {machine}")
        print()
        for key in sorted(cases, key=lambda k: (k[0], k[2], float(k[3]), float(k[4]))):
            stage, p2p, tree, kappa, eps = key
            settings = cases[key]
            first = next(iter(settings.values()))[0]
            print(f"### {tree}, κD = {kappa}, ε = {eps}, {first['threads']}, P2P {p2p} ({stage})")
            print()
            print("| level | p | p_w | m̂ | " + " | ".join(f"{m} ms" for m in METHODS)
                  + " | fastest | Rotation ÷ fastest |")
            print("| ---: | ---: | ---: | ---: |" + " ---: |" * len(METHODS) + " --- | ---: |")
            times = level_times(settings)
            for level in sorted(times):
                by = times[level]
                rotation = by.get("rotation")
                p = rotation[0] if rotation else min(v[0] for v in by.values())
                p_w = by["planewave"][0] if "planewave" in by else None
                columns = rotation[2] if rotation else next(iter(by.values()))[2]
                fastest = min(by, key=lambda m: by[m][1])
                cells = [f"{by[m][1] * 1e3:.3f}" if m in by else "–" for m in METHODS]
                over = f"{rotation[1] / by[fastest][1]:.2f}" if rotation else "–"
                print(f"| {level} | {p} | {p_w if p_w is not None else '–'} | "
                      f"{columns if columns is not None else '–'} | " + " | ".join(cells)
                      + f" | {fastest} | {over} |")
                summary[(machine, p2p, first["threads"])].append((p, fastest, by, columns))
                if p_w is not None and p_w > p and rotation:
                    raised.append((machine, p2p, first["threads"], tree, kappa, eps, level, p, p_w,
                                   by))
            print()
            print("| setting | evaluate s | spread | φ | ∇φ |")
            print("| --- | ---: | ---: | ---: | ---: |")
            for setting, launches in sorted(settings.items()):
                ev = [x["evaluate"] for x in launches if x["evaluate"] is not None]
                spread = max(ev) / min(ev) if ev and min(ev) > 0 else float("nan")
                print(f"| {setting} | {sum(ev) / len(ev):.4f} | {spread:.2f} | "
                      f"{launches[0]['phi']:.2e} | {launches[0]['grad']:.2e} |")
            print()
    print("## Summary: the fastest method by degree")
    print()
    for (machine, p2p, threads), rows in sorted(summary.items()):
        print(f"### {machine}, P2P {p2p}, {threads}")
        print()
        print("| p | levels | " + " | ".join(METHODS)
              + " | Rotation ÷ Batched (min–max) | Rotation ÷ waves at p_l (min–max) |")
        print("| ---: | ---: |" + " ---: |" * len(METHODS) + " --- | --- |")
        by_p = defaultdict(list)
        for p, fastest, by, columns in rows:
            by_p[p].append((fastest, by))
        for p in sorted(by_p):
            counts = defaultdict(int)
            rb, rw = [], []
            for fastest, by in by_p[p]:
                counts[fastest] += 1
                if "rotation" in by and "batched" in by:
                    rb.append(by["rotation"][1] / by["batched"][1])
                if "rotation" in by and "planewave" in by and by["planewave"][0] == p:
                    rw.append(by["rotation"][1] / by["planewave"][1])
            span = lambda v: f"{min(v):.2f}–{max(v):.2f}" if v else "–"  # noqa: E731
            print(f"| {p} | {len(by_p[p])} | " + " | ".join(str(counts[m]) for m in METHODS)
                  + f" | {span(rb)} | {span(rw)} |")
        print()
    if raised:
        print("## The raised levels: the waves at p_w against Rotation and Batched at p_l")
        print()
        print("| machine | P2P | threads | tree | κD | ε | level | p_l | p_w | Rotation ms | "
              "Batched ms | waves ms | best at p_l ÷ waves |")
        print("| --- | --- | --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: "
              "| ---: |")
        for machine, p2p, threads, tree, kappa, eps, level, p, p_w, by in raised:
            best = min(by[m][1] for m in ("rotation", "batched", "classes") if m in by)
            ms = lambda m: f"{by[m][1] * 1e3:.3f}" if m in by else "–"  # noqa: E731
            print(f"| {machine} | {p2p} | {threads} | {tree} | {kappa} | {eps} | {level} | {p} | "
                  f"{p_w} | {ms('rotation')} | {ms('batched')} | {ms('planewave')} | "
                  f"{best / by['planewave'][1]:.2f} |")
        print()


# Mirrors of tetraleaf_exec::helmholtz::{auto_yukawa_batched_max_degree,
# auto_yukawa_batched_min_columns}: the ISA's crossover and m* by degree (64 beyond the table).
CROSSOVER = {"avx512": 18, "avx2": 15, "neon": 15, "scalar": 10}
MIN_COLUMNS = {
    "avx512": [0.4, 0.4, 0.4, 0.4, 0.6, 0.8, 0.9, 1.1, 1.6, 2.5, 3.1, 3.8, 4.6, 5.4, 9.1, 11.8,
               15.0, 20.0, 25.0],
    "avx2": [0.3, 0.3, 0.3, 0.3, 0.5, 0.7, 0.9, 1.2, 1.9, 3.1, 3.9, 10.6, 14.5, 16.3, 32.3, 41.3],
    "neon": [0.3, 0.3, 0.3, 0.3, 0.6, 0.8, 1.3, 2.1, 3.2, 8.0, 13.7, 13.7, 20.0, 25.0, 30.0, 40.0],
}


def min_columns(isa, p):
    table = MIN_COLUMNS.get(isa, MIN_COLUMNS["neon"])
    return table[p] if p < len(table) else 64.0


def rule(arguments):
    worst = []
    for a in arguments:
        head, _, directory = a.partition("=")
        machine, _, isa = head.partition(":")
        if not directory or not isa:
            sys.exit(f"expected <machine>:<isa>=<out-dir>, got {a}")
        d_b = int(os.environ.get("D_B", CROSSOVER.get(isa, CROSSOVER["neon"])))
        cases = collect(directory)
        print(f"## {machine}, {isa}: d_b = {d_b}")
        print()
        print("| case | levels (rule) | rule M2L ms | best M2L ms | Rotation M2L ms | rule ÷ best "
              "| Rotation ÷ rule | evaluation: rule ÷ Rotation |")
        print("| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |")
        for key in sorted(cases, key=lambda k: (k[0], k[2], float(k[3]), float(k[4]))):
            stage, p2p, tree, kappa, eps = key
            settings = cases[key]
            if "rotation" not in settings:
                continue
            times = level_times(settings)
            chosen, rule_sum, best_sum, rot_sum = [], 0.0, 0.0, 0.0
            for level in sorted(times):
                by = times[level]
                if "rotation" not in by:
                    continue
                p, rot, columns = by["rotation"]
                bat = by.get("batched")
                take = (bat is not None and p <= d_b and columns is not None
                        and columns >= min_columns(isa, p))
                chosen.append(f"{level}:{'B' if take else 'R'}{p}")
                rule_sum += bat[1] if take else rot
                best_sum += min(rot, bat[1]) if bat else rot
                rot_sum += rot
            ev = [x["evaluate"] for x in settings["rotation"] if x["evaluate"]]
            rot_ev = sum(ev) / len(ev)
            rule_ev = rot_ev - rot_sum + rule_sum
            ratio = rule_sum / best_sum if best_sum else 1.0
            worst.append((ratio, machine, isa, tree, kappa, eps))
            print(f"| {tree}, κD = {kappa}, ε = {eps} ({stage}) | {' '.join(chosen)} | "
                  f"{rule_sum * 1e3:.2f} | {best_sum * 1e3:.2f} | {rot_sum * 1e3:.2f} | "
                  f"{common.bold(f'{ratio:.3f}', ratio > 1.10)} | {rot_sum / rule_sum:.3f} | "
                  f"{rule_ev / rot_ev:.3f} |")
        print()
    if worst:
        ratio, machine, isa, tree, kappa, eps = max(worst)
        print(f"Largest rule ÷ best: {ratio:.3f} ({machine}, {isa}, {tree}, κD = {kappa}, ε = {eps}).")


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    mode, arguments = sys.argv[1], sys.argv[2:]
    {"pairs": pairs, "levels": levels, "rule": rule}.get(mode, lambda _: sys.exit(__doc__))(arguments)


if __name__ == "__main__":
    main()
