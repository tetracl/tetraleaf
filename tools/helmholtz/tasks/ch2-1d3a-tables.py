#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch2-1d3a-tables.py: the tables of Helmholtz CH2.1d3a's report, Auto's M2L rule on
Yukawa (docs/helmholtz/tasks/CH2.1d3a.md), from the outputs of tools/helmholtz/tasks/ch2-1d3a-runs.sh.

    tools/helmholtz/tasks/ch2-1d3a-tables.py pairs <machine>=<out-dir> [...]
    tools/helmholtz/tasks/ch2-1d3a-tables.py levels <machine>=<out-dir> [...]
    tools/helmholtz/tasks/ch2-1d3a-tables.py rule <machine>:<isa>=<out-dir> [...]
    tools/helmholtz/tasks/ch2-1d3a-tables.py sweep <machine>:<isa>=<sweep-dir>+<levels-dir>[,…] [...]
    tools/helmholtz/tasks/ch2-1d3a-tables.py time <machine>=<out-dir> [...]
    tools/helmholtz/tasks/ch2-1d3a-tables.py accuracy <machine>=<out-dir> [...]
    tools/helmholtz/tasks/ch2-1d3a-tables.py worst <after-dir> <before-dir>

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

`sweep` reads the `sweep` stage's launches (`auto`, and `sweep`, Auto with no crossover) and, per case,
the levels Auto ran, whether each is the mirror's choice, Auto's M2L sum against the per-level best of
Rotation and Batched from the `levels` outputs of the same case (other launches, so their noise enters),
against Rotation's there and against Auto ≤ ∞'s, and Auto's evaluation over Rotation's. Pruned levels
(no call) are left out.

`time` reads launches of the settings `auto` and `rotation` (one per launch, forward then reversed;
the `time` stage, or `sweep` with `SWEEP_METHODS="auto rotation"`) and prints, per case, the levels Auto
ran Batched on, both evaluations (means), Auto over Rotation, the builds' ratio and the largest spread
between a setting's launches; then the geometric mean, range and the cases above 1.05, by ε.

`accuracy` reads the `accuracy` stage (`--m2l rotation,auto` in one launch) and prints the cases within
ε, Auto's largest error over ε, the cases with Batched on some level, those whose checksum is
Rotation's, and Auto's error over Rotation's (the larger of φ's and ∇φ's), with the twelve furthest
from 1.

`worst` reads `helmholtz_boxes`' runs of the `worst` stage and the same files of an earlier run (its
`defaults` rows; CH2.1d2b's) and prints per case and ε the degrees, §9.1's error over ε, the worst box
over ε, the before's worst box and §9.1's error over the before's.

Python 3.9 standard library only; reads through `tools/helmholtz/common.py` (`tables`, `number`).
"""

import os
import re
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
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
CROSSOVER = {"avx512": 14, "avx2": 14, "neon": 12, "scalar": 10}
MIN_COLUMNS = {
    "avx512": [0.3, 0.3, 0.3, 0.3, 0.5, 0.7, 0.8, 0.9, 1.2, 1.5, 2.1, 2.9, 3.7, 4.6, 7.9],
    "avx2": [0.2, 0.2, 0.2, 0.2, 0.4, 0.6, 0.8, 1.0, 1.1, 1.5, 2.6, 8.0, 11.5, 13.4, 26.5],
    "neon": [0.3, 0.3, 0.3, 0.3, 0.5, 0.7, 1.1, 1.3, 2.4, 3.0, 4.4, 7.0, 21.7],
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


def setting_levels(launches):
    """{level: (p, method, mean seconds, m̂)} of one setting's launches (levels with pairs)."""
    seen = defaultdict(list)
    for launch in launches:
        for lv in launch["levels"]:
            # Pruned levels (no call, 0 s) and levels without pairs, as in `level_times`.
            if lv["pairs"] == 0 or not lv["seconds"]:
                continue
            seen[lv["level"]].append(lv)
    return {level: (rows[0]["p"], rows[0]["method"],
                    sum(r["seconds"] for r in rows) / len(rows), rows[0]["columns"])
            for level, rows in seen.items()}


def sweep(arguments):
    worst = []
    for a in arguments:
        head, _, directories = a.partition("=")
        machine, _, isa = head.partition(":")
        directory, _, level_dirs = directories.partition("+")
        if not directory or not isa or not level_dirs:
            sys.exit(f"expected <machine>:<isa>=<sweep-dir>+<levels-dir>[,…], got {a}")
        d_b = CROSSOVER.get(isa, CROSSOVER["neon"])
        reference = {}
        for d in level_dirs.split(","):
            for (stage, *rest), settings in collect(d).items():
                reference[tuple(rest)] = settings
        cases = collect(directory)
        print(f"## {machine}, {isa}: d_b = {d_b}")
        print()
        print("| case | levels (Auto) | as the mirror | Auto M2L ms | best M2L ms | Auto ÷ best "
              "| Rotation ÷ Auto | auto ≤ ∞ ÷ Auto | Auto's evaluation ÷ Rotation's |")
        print("| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |")
        for key in sorted(cases, key=lambda k: (k[2], float(k[3]), float(k[4]))):
            stage, p2p, tree, kappa, eps = key
            settings = cases[key]
            ref = reference.get((p2p, tree, kappa, eps))
            if "auto" not in settings or ref is None or "rotation" not in ref:
                continue
            auto = setting_levels(settings["auto"])
            unbounded = setting_levels(settings.get("sweep", []))
            times = level_times(ref)
            chosen, mismatches, auto_sum, best_sum, rot_sum = [], 0, 0.0, 0.0, 0.0
            for level in sorted(auto):
                p, ran, seconds, columns = auto[level]
                mirror = ("batched" if p <= d_b and columns is not None
                          and columns >= min_columns(isa, p) else "rotation")
                mismatches += ran != mirror
                chosen.append(f"{level}:{'B' if ran == 'batched' else 'R'}{p}")
                auto_sum += seconds
                by = times.get(level, {})
                rot = by["rotation"][1] if "rotation" in by else seconds
                bat = by["batched"][1] if "batched" in by else rot
                best_sum += min(rot, bat)
                rot_sum += rot
            unbounded_sum = sum(v[2] for v in unbounded.values())
            ev = [x["evaluate"] for x in settings["auto"] if x["evaluate"]]
            rot_ev = [x["evaluate"] for x in ref["rotation"] if x["evaluate"]]
            ratio = auto_sum / best_sum if best_sum else 1.0
            worst.append((ratio, machine, isa, tree, kappa, eps))
            print(f"| {tree}, κD = {kappa}, ε = {eps} | {' '.join(chosen)} | "
                  f"{'yes' if not mismatches else f'{mismatches} differ'} | {auto_sum * 1e3:.2f} | "
                  f"{best_sum * 1e3:.2f} | {common.bold(f'{ratio:.3f}', ratio > 1.10)} | "
                  f"{rot_sum / auto_sum:.3f} | "
                  f"{f'{unbounded_sum / auto_sum:.3f}' if unbounded else '–'} | "
                  f"{(sum(ev) / len(ev)) / (sum(rot_ev) / len(rot_ev)):.3f} |")
        print()
    if worst:
        over = sum(1 for w in worst if w[0] > 1.10)
        ratio, machine, isa, tree, kappa, eps = max(worst)
        print(f"Largest Auto ÷ best: {ratio:.3f} ({machine}, {isa}, {tree}, κD = {kappa}, ε = {eps}); "
              f"above 1.10 on {over} of {len(worst)}.")


def time(arguments):
    for machine, directory in machines(arguments):
        cases = collect(directory)
        print(f"## {machine}")
        print()
        print("| case | Auto's levels | Auto evaluate s | Rotation evaluate s | Auto ÷ Rotation "
              "| build ÷ Rotation's | largest spread |")
        print("| --- | --- | ---: | ---: | ---: | ---: | ---: |")
        ratios, by_eps = [], defaultdict(list)
        for key in sorted(cases, key=lambda k: (k[2], float(k[3]), float(k[4]))):
            stage, p2p, tree, kappa, eps = key
            settings = cases[key]
            if "auto" not in settings or "rotation" not in settings:
                continue
            mean = {}
            spread = 1.0
            for s in ("auto", "rotation"):
                ev = [x["evaluate"] for x in settings[s] if x["evaluate"]]
                bu = [x["build"] for x in settings[s] if x["build"]]
                mean[s] = (sum(ev) / len(ev), sum(bu) / len(bu))
                spread = max(spread, max(ev) / min(ev))
            auto = setting_levels(settings["auto"])
            batched = [str(level) for level in sorted(auto) if auto[level][1] == "batched"]
            r = mean["auto"][0] / mean["rotation"][0]
            ratios.append((r, tree, kappa, eps))
            by_eps[eps].append(r)
            print(f"| {tree}, κD = {kappa}, ε = {eps} | "
                  f"{'Batched on ' + ','.join(batched) if batched else 'Rotation'} | "
                  f"{mean['auto'][0]:.4f} | {mean['rotation'][0]:.4f} | "
                  f"{common.bold(f'{r:.3f}', r > 1.05)} | {mean['auto'][1] / mean['rotation'][1]:.3f} | "
                  f"{spread:.2f} |")
        print()
        if ratios:
            values = [r[0] for r in ratios]
            print(f"Auto ÷ Rotation over {len(values)} cases: geometric mean "
                  f"{common.gmean(values):.3f}, {min(values):.3f}–{max(values):.3f}; above 1.05 on "
                  f"{sum(v > 1.05 for v in values)}; by ε: " + ", ".join(
                      f"{e} {common.gmean(v):.3f} ({min(v):.3f}–{max(v):.3f})"
                      for e, v in sorted(by_eps.items(), key=lambda kv: -float(kv[0]))) + ".")
            print()


def accuracy(arguments):
    for machine, directory in machines(arguments):
        rows = []
        for name in sorted(os.listdir(directory)):
            if not name.endswith(".md"):
                continue
            by_eps = defaultdict(dict)
            for r in common.accuracy_rows(os.path.join(directory, name)):
                kind = "auto" if r["M2L"].startswith("auto") else "rotation"
                by_eps[r["ε"]][kind] = r
            for eps, kinds in by_eps.items():
                if set(kinds) != {"auto", "rotation"}:
                    continue
                a, rot = kinds["auto"], kinds["rotation"]
                e = float(eps)
                err = max(common.number(a["φ"]), common.number(a["∇φ"])) / e
                ratio = max(common.number(a["φ"]) / common.number(rot["φ"]),
                            common.number(a["∇φ"]) / common.number(rot["∇φ"]))
                batched = "batched" in a["M2L"].split("/")[0]
                rows.append((name[:-3], eps, err, ratio, a["checksum"] == rot["checksum"],
                             batched))
        print(f"## {machine}")
        print()
        within = sum(r[2] <= 1.0 for r in rows)
        same = sum(r[4] for r in rows)
        with_b = [r for r in rows if r[5]]
        print(f"{len(rows)} cases: within ε on {within}; Auto's largest error {max(r[2] for r in rows):.3f} ε; "
              f"Batched on some level in {len(with_b)}; the checksum Rotation's on {same} "
              f"(every case without Batched: {all(r[4] for r in rows if not r[5])}); Auto's error over "
              f"Rotation's {min(r[3] for r in rows):.4f}–{max(r[3] for r in rows):.4f} "
              f"({min(r[3] for r in with_b):.4f}–{max(r[3] for r in with_b):.4f} with Batched).")
        print()
        print("| case | ε | Auto's error ÷ ε | Auto ÷ Rotation (φ, ∇φ larger) | Batched |")
        print("| --- | --- | ---: | ---: | --- |")
        for name, eps, err, ratio, same_sum, batched in sorted(rows, key=lambda r: -abs(r[3] - 1))[:12]:
            print(f"| {name} | {eps} | {err:.3f} | {ratio:.4f} | {'yes' if batched else 'no'} |")
        print()


def worst(arguments):
    """`worst <after-dir> <before-dir>`: helmholtz_boxes' runs, now and CH2.1d2b's defaults."""
    after, before = arguments[0], arguments[1]
    print("| tree, κD | ε | p by level | §9.1 φ, ∇φ ÷ ε | worst box ÷ ε | before: worst box ÷ ε "
          "| φ, ∇φ ÷ before |")
    print("| --- | --- | --- | ---: | ---: | ---: | ---: |")
    largest, over, cases, moved = 0.0, 0, 0, []
    for name in sorted(os.listdir(after)):
        if not name.endswith(".md"):
            continue
        runs = common.boxes_runs(os.path.join(after, name))
        prior = {r.eps: r for r in common.boxes_runs(os.path.join(before, name))
                 if "defaults" in r.label} \
            if os.path.exists(os.path.join(before, name)) else {}
        for r in runs:
            e = float(r.eps)
            cases += 1
            s91 = max(r.s91) / e
            box = max(r.worst)
            largest = max(largest, box)
            over += s91 > 1.0
            b = prior.get(r.eps)
            change = max(r.s91[0] / b.s91[0], r.s91[1] / b.s91[1]) if b else None
            if change is not None and abs(change - 1) > 0.01:
                moved.append((change, name[:-3], r.eps))
            print(f"| {name[6:-3]} | {r.eps} | {r.p} | {s91:.3f} | {box:.2f} | "
                  f"{f'{max(b.worst):.2f}' if b else '–'} | "
                  f"{f'{change:.3f}' if change is not None else '–'} |")
    print()
    print(f"{cases} cases: above ε (§9.1) on {over}; the largest worst box {largest:.2f} ε; "
          f"§9.1's error moved by more than 1 % from the before on {len(moved)}"
          + (f" ({min(moved)[0]:.3f}–{max(moved)[0]:.3f})" if moved else "") + ".")


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    mode, arguments = sys.argv[1], sys.argv[2:]
    modes = {"pairs": pairs, "levels": levels, "rule": rule, "sweep": sweep, "time": time,
             "accuracy": accuracy, "worst": worst}
    modes.get(mode, lambda _: sys.exit(__doc__))(arguments)


if __name__ == "__main__":
    main()
