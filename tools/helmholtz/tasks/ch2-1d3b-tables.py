#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch2-1d3b-tables.py: the tables of Helmholtz CH2.1d3b's report (Auto's waves on Yukawa
by a cost model; docs/helmholtz/tasks/CH2.1d3b.md), from the outputs of `ch2-1d3a-runs.sh levels` and
`ch2-1d3b-runs.sh` (one `helmholtz_accuracy` launch per file, its `--levels` tables).

    python3 tools/helmholtz/tasks/ch2-1d3b-tables.py fit <class>=<dir>[,<dir>…] … [--hold <dir>,…]
    python3 tools/helmholtz/tasks/ch2-1d3b-tables.py choice <class>=<dir>[,<dir>…] …
    python3 tools/helmholtz/tasks/ch2-1d3b-tables.py sweep <class>=<dir> …
    python3 tools/helmholtz/tasks/ch2-1d3b-tables.py time <class>=<dir> …
    python3 tools/helmholtz/tasks/ch2-1d3b-tables.py accuracy <dir>
    python3 tools/helmholtz/tasks/ch2-1d3b-tables.py worst <before-dir> <dir>

A class is `avx512`, `avx2` or `neon` (the column kernel's ISA, for the Batched rule's mirror).

- `fit`: per class, the three level models of `tetraleaf_exec::helmholtz::YukawaM2lCosts` fitted by
  least squares relative to each level's time (thread-ns of the level call, M2L s × ranks × threads; a/b
  launches averaged), from the named levels runs (`rotation`, `batched-fused`, `planewave`): the waves
  t (a q³ + b W q) + c P W at p_w, Rotation t a q² + P (b + c q³), Batched q⁴ (P (a + b / max(m̂, ½)) + c t
  + 316 d), with q = p + 1, t the boxes with a V row (the "Diagonal-form scratch" table's targets at one
  rank), P the V pairs, W the waves per direction, m̂ the columns per read; each model's spread
  (prediction ÷ measured); then the choice on every candidate level (the waves at p_w against the
  Batched rule's M2L at p_l, CH2.1d3a's constants mirrored): the levels the model gives the waves, those
  where the waves are measured faster, the sum of the chosen levels' times over the sum of each level's
  best, and the misses (chosen above 1.1× the best and 0.2 ms). With `--hold`, the fit on the other
  directories and the choice on the held ones.
- `choice`: the choice at the library's constants (`CONSTANTS`, a mirror of `YUKAWA_M2L_COSTS_*`) on the
  named levels runs, as `fit`'s.
- `sweep`: per class, the rule (`auto-pw`) against CH2.1d3a's Auto (`auto`) and PlaneWave (`planewave`)
  per case (the mean of a/b launches' evaluations): the rule over the best of the three, the misses
  above 1.10, the geometric means; and, from the rule's "Yukawa's waves" table, the levels it kept and
  their share of the evaluation's M2L.
- `time`: per class, `auto-pw` over `auto` per case, launch by launch (A B B A), and by ε.
- `accuracy`: CH2.1b's 114 cases under `rotation`, `auto` and `auto-pw` (the `accuracy` stage): within
  ε, the rule over Rotation's errors (φ and ∇φ), above 1.1 named.
- `worst`: `helmholtz_boxes --m2l defaults` before (CH2.1d3a's `worst`) and after: the errors over ε and
  the worst box.

On `tools/helmholtz/common.py`; Python 3.9 standard library only.
"""

import math
import os
import re
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

LAUNCH = re.compile(
    r"(?P<stage>levels|sweep|time)-(?P<p2p>[a-z0-9]+)-(?P<tree>.+)-(?P<kappa>[0-9.]+)-"
    r"(?P<eps>1e-\d+)-(?P<setting>rotation|batched-fused|classes|planewave|auto-pw|auto)-"
    r"(?P<order>[ab])\.md"
)

# Mirrors of tetraleaf_exec::helmholtz::{auto_yukawa_batched_max_degree,
# auto_yukawa_batched_min_columns} (CH2.1d3a): the crossover and m* by degree (64 beyond the table).
CROSSOVER = {"avx512": 14, "avx2": 14, "neon": 12}
MIN_COLUMNS = {
    "avx512": [0.3, 0.3, 0.3, 0.3, 0.5, 0.7, 0.8, 0.9, 1.2, 1.5, 2.1, 2.9, 3.7, 4.6, 7.9],
    "avx2": [0.2, 0.2, 0.2, 0.2, 0.4, 0.6, 0.8, 1.0, 1.1, 1.5, 2.6, 8.0, 11.5, 13.4, 26.5],
    "neon": [0.3, 0.3, 0.3, 0.3, 0.5, 0.7, 1.1, 1.3, 2.4, 3.0, 4.4, 7.0, 21.7],
}

# Mirror of tetraleaf_exec::helmholtz::YUKAWA_M2L_COSTS_* (waves, Rotation, Batched).
CONSTANTS = {
    "avx512": ([12.13, 39.98, 2.673], [426.9, 1257.0, 4.391], [0.1277, 0.7409, 1.885, 1.439]),
    "avx2": ([12.54, 39.27, 2.784], [441.5, 1117.0, 4.347], [0.1775, 0.6561, 3.064, 1.289]),
    "neon": ([3.901, 8.973, 1.182], [276.4, 266.1, 1.401], [0.07909, 0.264, 3.354, 1.056]),
}

MISS_RATIO = 1.1
MISS_SECONDS = 2e-4


def min_columns(isa, p):
    table = MIN_COLUMNS[isa]
    return table[p] if p < len(table) else 64.0


def classes(arguments):
    """`class=dir[,dir…]` pairs, and the `--hold` directories."""
    out, hold = [], []
    it = iter(arguments)
    for a in it:
        if a == "--hold":
            hold = next(it).split(",")
            continue
        isa, _, dirs = a.partition("=")
        if isa not in CROSSOVER or not dirs:
            sys.exit(f"expected <avx512|avx2|neon>=<dir>[,<dir>…], got {a}")
        out.append((isa, dirs.split(",")))
    return out, hold


def read_levels(path):
    """A launch's level rows with V pairs: level, p, ran, pairs, seconds, thread-ns, waves, boxes with
    a V row (the scratch table's targets), m̂; and the Yukawa table's rows by level."""
    found = common.tables(path)
    main = common.find_table(found, first="Workload")
    level_table = common.find_table(found, heading="M2L per level")
    if main is None or not main.rows or level_table is None:
        return None
    scratch = common.find_table(found, heading="Diagonal-form scratch")
    targets = {int(r["level"]): int(r["targets"]) for r in scratch.rows} if scratch else {}
    yukawa = common.find_table(found, heading="Yukawa's waves")
    near = common.find_table(found, heading="Near pairs")
    total = next((r for r in near.rows if r["level"] == "Σ"), None) if near else None
    converted = total["converted"] if total else None
    choices = {int(r["level"]): r for r in yukawa.rows} if yukawa else {}
    threads = main.rows[0]["ranks × threads"]
    ranks, _, per = threads.partition("×")
    width = int(ranks) * int(per)
    levels, evaluate = [], None
    for r in level_table.rows:
        if r["level"] == "Σ":
            m = re.search(r"evaluate ([0-9.]+) s", r["ran"])
            evaluate = float(m.group(1)) if m else None
            continue
        seconds = common.number(r["M2L s"])
        pairs = int(r["V pairs"])
        level = int(r["level"])
        levels.append({
            "level": level,
            "p": int(r["p"]),
            "ran": r["ran"],
            "pairs": pairs,
            "seconds": seconds or 0.0,
            "ns": (seconds or 0.0) * width * 1e9,
            "waves": int(common.number(r.get("waves"), 0) or 0),
            "targets": targets.get(level),
            "columns": common.number(r["m̂"], 0.0),
        })
    row = main.rows[0]
    return {
        "levels": levels,
        "choices": choices,
        "converted": converted,
        "evaluate": evaluate if evaluate is not None else common.number(row["evaluate s"]),
        "build": common.number(row["build s"]),
        "phi": common.number(row["φ"]),
        "grad": common.number(row["∇φ"]),
        "checksum": row["checksum"],
        "threads": threads,
    }


def collect(directories):
    """{(tree, κ, ε): {setting: [launch, …]}} over the directories."""
    cases = defaultdict(lambda: defaultdict(list))
    for directory in directories:
        for name in sorted(os.listdir(directory)):
            m = LAUNCH.fullmatch(name)
            if not m:
                continue
            launch = read_levels(os.path.join(directory, name))
            if launch is None:
                continue
            cases[(m["tree"], m["kappa"], m["eps"])][m["setting"]].append(launch)
    return cases


def level_means(launches):
    """{level: row} with the seconds and thread-ns averaged over the launches."""
    by = defaultdict(list)
    for launch in launches:
        for lv in launch["levels"]:
            by[lv["level"]].append(lv)
    out = {}
    for level, rows in by.items():
        r = dict(rows[0])
        r["seconds"] = sum(x["seconds"] for x in rows) / len(rows)
        r["ns"] = sum(x["ns"] for x in rows) / len(rows)
        out[level] = r
    return out


def waves_x(r):
    q = r["p"] + 1
    return [r["targets"] * q ** 3, r["targets"] * r["waves"] * q, r["pairs"] * r["waves"]]


def rotation_x(r):
    q = r["p"] + 1
    return [r["targets"] * q * q, r["pairs"], r["pairs"] * q ** 3]


def batched_x(r):
    q4 = (r["p"] + 1) ** 4
    return [r["pairs"] * q4, r["pairs"] * q4 / max(r["columns"], 0.5), r["targets"] * q4, 316 * q4]


def solve(a, b):
    n = len(b)
    m = [row[:] + [b[i]] for i, row in enumerate(a)]
    for i in range(n):
        pivot = max(range(i, n), key=lambda r: abs(m[r][i]))
        m[i], m[pivot] = m[pivot], m[i]
        for r in range(n):
            if r != i:
                f = m[r][i] / m[i][i]
                for c in range(i, n + 1):
                    m[r][c] -= f * m[i][c]
    return [m[i][n] / m[i][i] for i in range(n)]


def least_squares(rows, features):
    """Coefficients minimising Σ ((x·c − y) / y)², y the thread-ns."""
    xs = [features(r) for r in rows]
    ys = [r["ns"] for r in rows]
    k = len(xs[0])
    a = [[sum(x[i] * x[j] / (y * y) for x, y in zip(xs, ys)) for j in range(k)] for i in range(k)]
    b = [sum(x[i] / y for x, y in zip(xs, ys)) for i in range(k)]
    return solve(a, b)


def model(coefficients, features, r):
    return sum(c * x for c, x in zip(coefficients, features(r)))


def percentile(values, q):
    values = sorted(values)
    return values[min(len(values) - 1, int(q / 100 * len(values)))] if values else float("nan")


def candidates(isa, cases):
    """Per candidate level (a level PlaneWave runs with waves and V pairs, with the rule's M2L run):
    (case, level, waves row, the rule's other M2L, its row)."""
    out = []
    for key, settings in cases.items():
        if not {"planewave", "rotation"} <= settings.keys():
            continue
        waves = level_means(settings["planewave"])
        rotation = level_means(settings["rotation"])
        batched = level_means(settings.get("batched-fused", []))
        for level, w in waves.items():
            if not w["ran"].startswith("planewave") or w["pairs"] == 0 or level not in rotation:
                continue
            r = rotation[level]
            if w["targets"] is None or r["targets"] is None:
                continue
            p = r["p"]
            other = ("rotation", r)
            b = batched.get(level)
            if (p <= CROSSOVER[isa] and r["columns"] >= min_columns(isa, p) and b is not None
                    and b["ran"].startswith("batched")):
                other = ("batched", b)
            out.append((key, level, w, other[0], other[1]))
    return out


def fits(rows_by_setting):
    w = [r for r in rows_by_setting["planewave"] if r["ran"].startswith("planewave")]
    r = rows_by_setting["rotation"]
    b = [x for x in rows_by_setting["batched-fused"] if x["ran"].startswith("batched")]
    return least_squares(w, waves_x), least_squares(r, rotation_x), least_squares(b, batched_x)


def level_rows(cases):
    rows = defaultdict(list)
    for settings in cases.values():
        for setting in ("planewave", "rotation", "batched-fused"):
            for lv in level_means(settings.get(setting, [])).values():
                if lv["pairs"] > 0 and lv["targets"] and lv["ns"] > 0:
                    rows[setting].append(lv)
    return rows


def choose(isa, cases, constants, label):
    cw, cr, cb = constants
    levels = candidates(isa, cases)
    chosen_sum = best_sum = other_sum = waves_sum = 0.0
    taken = faster = 0
    misses = []
    # The kept levels at Im κ_l ≥ 5π (D8's bound for real and complex k; κ_l = κD 2⁻ˡ on the unit
    # cube): their count and the time the waves save there over the rule's other M2L.
    beyond, beyond_saved = 0, 0.0
    for key, level, w, other, o in levels:
        model_w = model(cw, waves_x, w)
        model_o = model(cr, rotation_x, o) if other == "rotation" else model(cb, batched_x, o)
        take = model_w <= model_o
        chosen = w["seconds"] if take else o["seconds"]
        best = min(w["seconds"], o["seconds"])
        chosen_sum += chosen
        best_sum += best
        other_sum += o["seconds"]
        waves_sum += w["seconds"]
        taken += take
        faster += w["seconds"] < o["seconds"]
        if take and float(key[1]) / 2 ** level >= 5 * math.pi:
            beyond += 1
            beyond_saved += o["seconds"] - w["seconds"]
        if chosen > MISS_RATIO * best and chosen - best > MISS_SECONDS:
            misses.append((chosen / best, key, level, o["p"], w["p"], w["waves"], o["targets"],
                           w["pairs"], other, "waves" if take else other, chosen, best))
    print(f"#### {label}: the choice on {len(levels)} candidate levels")
    print()
    print("| levels | model takes the waves | waves measured faster | chosen ÷ best | "
          "Auto without waves ÷ best | waves everywhere ÷ best | misses |")
    print("| ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    if best_sum > 0:
        print(f"| {len(levels)} | {taken} | {faster} | {chosen_sum / best_sum:.3f} | "
              f"{other_sum / best_sum:.3f} | {waves_sum / best_sum:.3f} | {len(misses)} |")
    print()
    print(f"Kept at Im κ_l ≥ 5π: {beyond} levels, saving {beyond_saved * 1e3:.1f} ms of "
          f"{(other_sum - chosen_sum) * 1e3:.1f} ms that the choice saves over Auto without waves.")
    print()
    if misses:
        print("| chosen ÷ best | tree | κD | ε | level | p | p_w | W | boxes with a V row | V pairs "
              "| other | chose | chosen ms | best ms |")
        print("| ---: | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- | ---: "
              "| ---: |")
        for m in sorted(misses, reverse=True):
            ratio, (tree, kappa, eps), level, p, p_w, waves, t, pairs, other, chose, c, b = m
            print(f"| {ratio:.2f} | {tree} | {kappa} | {eps} | {level} | {p} | {p_w} | {waves} | "
                  f"{t} | {pairs} | {other} | {chose} | {c * 1e3:.3f} | {b * 1e3:.3f} |")
        print()


def fit(arguments):
    by_class, hold = classes(arguments)
    for isa, directories in by_class:
        train = [d for d in directories if d not in hold]
        held = [d for d in directories if d in hold]
        cases = collect(train)
        rows = level_rows(cases)
        constants = fits(rows)
        print(f"## {isa}: the fit on {', '.join(train)}")
        print()
        print("| model | constants | levels | prediction ÷ measured p10 | p50 | p90 |")
        print("| --- | --- | ---: | ---: | ---: | ---: |")
        for name, c, features, setting in (
                ("waves", constants[0], waves_x, "planewave"),
                ("Rotation", constants[1], rotation_x, "rotation"),
                ("Batched", constants[2], batched_x, "batched-fused")):
            sample = [r for r in rows[setting] if r["ran"].startswith(
                {"planewave": "planewave", "rotation": "rotation",
                 "batched-fused": "batched"}[setting])]
            q = [model(c, features, r) / r["ns"] for r in sample]
            print(f"| {name} | {', '.join(f'{x:.4g}' for x in c)} | {len(sample)} | "
                  f"{percentile(q, 10):.2f} | {percentile(q, 50):.2f} | {percentile(q, 90):.2f} |")
        print()
        choose(isa, cases, constants, f"{isa}, fitted")
        if held:
            choose(isa, collect(held), constants, f"{isa}, held out ({', '.join(held)})")
            choose(isa, collect(held), CONSTANTS[isa], f"{isa}, held out, the library's constants")


def choice(arguments):
    by_class, _ = classes(arguments)
    for isa, directories in by_class:
        choose(isa, collect(directories), CONSTANTS[isa], f"{isa}, the library's constants")


def sweep(arguments):
    by_class, _ = classes(arguments)
    for isa, directories in by_class:
        cases = collect(directories)
        print(f"## {isa}")
        print()
        print("| tree | κD | ε | rule s | Auto without waves s | PlaneWave s | rule ÷ best | "
              "rule ÷ Auto without waves | levels kept / candidates | waves' share of M2L | of the "
              "evaluation | cause above 1.10 |")
        print("| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: | --- |")
        ratios, against, misses, shares = [], [], [], []
        for key in sorted(cases, key=lambda k: (k[0], float(k[1]), float(k[2]))):
            settings = cases[key]
            if not {"auto-pw", "auto"} <= settings.keys():
                continue
            mean = lambda s: sum(x["evaluate"] for x in settings[s]) / len(settings[s])  # noqa
            rule, without = mean("auto-pw"), mean("auto")
            plane = mean("planewave") if "planewave" in settings else float("nan")
            best = min(v for v in (rule, without, plane) if not math.isnan(v))
            choices = settings["auto-pw"][0]["choices"]
            kept = sum(1 for r in choices.values() if r["choice"] == "waves")
            levels = level_means(settings["auto-pw"])
            m2l = sum(r["seconds"] for r in levels.values())
            waves = sum(r["seconds"] for r in levels.values() if r["ran"].startswith("planewave"))
            share = waves / m2l if m2l > 0 else 0.0
            of_evaluation = waves / rule if rule > 0 else 0.0
            if kept:
                shares.append(of_evaluation)
            ratios.append(rule / best)
            against.append(rule / without)
            cause = ""
            if rule > MISS_RATIO * best:
                same = settings["auto-pw"][0]["checksum"] == settings["auto"][0]["checksum"]
                regrouped = settings["auto-pw"][0]["converted"] != settings["auto"][0]["converted"]
                if kept == 0 and same:
                    cause = "drift (Auto without waves' output)"
                elif best == plane:
                    cause = ("the V rule's price (waves on every candidate)"
                             if kept == len(choices) else "the model left waves PlaneWave gains on")
                elif regrouped:
                    cause = "the V rule's grouping on the levels left (P2P)"
                else:
                    cause = "the model kept waves that lose"
            if rule > MISS_RATIO * best:
                misses.append(key)
            tree, kappa, eps = key
            print(f"| {tree} | {kappa} | {eps} | {rule:.4f} | {without:.4f} | {plane:.4f} | "
                  f"{common.bold(f'{rule / best:.3f}', rule > MISS_RATIO * best)} | "
                  f"{rule / without:.3f} | {kept}/{len(choices)} | {share:.2f} | "
                  f"{of_evaluation:.2f} | {cause} |")
        print()
        if ratios:
            print(f"Cases {len(ratios)}: rule ÷ best geometric mean {common.gmean(ratios):.3f}, "
                  f"largest {max(ratios):.3f}; rule ÷ Auto without waves geometric mean "
                  f"{common.gmean(against):.3f} (min {min(against):.3f}, max {max(against):.3f}); "
                  f"above {MISS_RATIO}: {len(misses)}. Where waves are kept ({len(shares)} cases) "
                  f"their share of the evaluation: median {percentile(shares, 50):.2f}, largest "
                  f"{max(shares, default=0.0):.2f}.")
            print()


def time(arguments):
    by_class, _ = classes(arguments)
    for isa, directories in by_class:
        cases = collect(directories)
        print(f"## {isa}")
        print()
        print("| tree | κD | ε | rule s (a, b) | Auto without waves s (a, b) | rule ÷ without |")
        print("| --- | ---: | --- | --- | --- | ---: |")
        by_eps = defaultdict(list)
        ratios = []
        for key in sorted(cases, key=lambda k: (k[0], float(k[1]), float(k[2]))):
            settings = cases[key]
            if not {"auto-pw", "auto"} <= settings.keys():
                continue
            a = [x["evaluate"] for x in settings["auto-pw"]]
            b = [x["evaluate"] for x in settings["auto"]]
            ratio = (sum(a) / len(a)) / (sum(b) / len(b))
            ratios.append(ratio)
            by_eps[key[2]].append(ratio)
            tree, kappa, eps = key
            print(f"| {tree} | {kappa} | {eps} | {', '.join(f'{x:.4f}' for x in a)} | "
                  f"{', '.join(f'{x:.4f}' for x in b)} | {ratio:.3f} |")
        print()
        if ratios:
            print(f"Cases {len(ratios)}: geometric mean {common.gmean(ratios):.3f}, "
                  f"min {min(ratios):.3f}, max {max(ratios):.3f}; by ε: " + ", ".join(
                      f"{e} {common.gmean(v):.3f}" for e, v in sorted(by_eps.items())))
            print()


def accuracy(arguments):
    directory = arguments[0]
    rows = []
    for name in sorted(os.listdir(directory)):
        if not (name.startswith("acc-") and name.endswith(".md")):
            continue
        for r in common.accuracy_rows(os.path.join(directory, name)):
            rows.append((name[4:-3], r))
    # Each launch runs `--m2l rotation,auto,auto-pw` at each ε in that order; on Yukawa the column
    # "M2L" names `auto` and `auto-pw` alike (no smallest degree), so the order tells them apart.
    groups = defaultdict(dict)
    order = ("rotation", "auto", "auto-pw")
    for case, r in rows:
        group = groups[(case, r["ε"])]
        group[order[len(group)]] = r
    print("| case | ε | rule φ ÷ ε | rule ∇φ ÷ ε | rule ÷ Rotation φ | ∇φ | Auto without waves ÷ "
          "Rotation φ | ∇φ |")
    print("| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |")
    worst_eps, above, ratios = 0.0, [], []
    for (case, eps), by in sorted(groups.items()):
        if not {"auto-pw", "rotation", "auto"} <= by.keys():
            continue
        e = float(eps)
        f = lambda s, c: common.number(by[s][c])  # noqa: E731
        rp, rg = f("auto-pw", "φ") / f("rotation", "φ"), f("auto-pw", "∇φ") / f("rotation", "∇φ")
        ap, ag = f("auto", "φ") / f("rotation", "φ"), f("auto", "∇φ") / f("rotation", "∇φ")
        over = max(f("auto-pw", "φ"), f("auto-pw", "∇φ")) / e
        worst_eps = max(worst_eps, over)
        ratios += [rp, rg]
        if max(rp, rg) > MISS_RATIO:
            above.append((case, eps, rp, rg))
        print(f"| {case} | {eps} | {f('auto-pw', 'φ') / e:.3f} | {f('auto-pw', '∇φ') / e:.3f} | "
              f"{common.bold(f'{rp:.3f}', rp > MISS_RATIO)} | "
              f"{common.bold(f'{rg:.3f}', rg > MISS_RATIO)} | {ap:.3f} | {ag:.3f} |")
    print()
    print(f"Worst error over ε {worst_eps:.3f}; rule ÷ Rotation geometric mean "
          f"{common.gmean(ratios):.3f}; above {MISS_RATIO}: {len(above)}.")


def worst(arguments):
    before, after = arguments
    print("| tree | κD | ε | §9.1 error ÷ ε before | after | worst box ÷ ε before | after |")
    print("| --- | ---: | --- | ---: | ---: | ---: | ---: |")
    largest = 0.0
    for name in sorted(os.listdir(after)):
        if not (name.startswith("worst-") and name.endswith(".md")):
            continue
        new = {r.eps: r for r in common.boxes_runs(os.path.join(after, name))}
        path = os.path.join(before, name)
        old = {r.eps: r for r in common.boxes_runs(path)} if os.path.exists(path) else {}
        tree, _, kappa = name[6:-3].rpartition("-")
        for eps, r in sorted(new.items(), key=lambda t: -float(t[0])):
            o = old.get(eps)
            e = float(eps)
            worst_now = max(r.worst)
            largest = max(largest, worst_now)
            over = lambda run: max(run.s91) / e if run else float("nan")  # noqa: E731
            print(f"| {tree} | {kappa} | {eps} | {over(o):.3f} | {over(r):.3f} | "
                  f"{max(o.worst) if o else float('nan'):.2f} | {worst_now:.2f} |")
    print()
    print(f"Largest worst box after: {largest:.2f} ε.")


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    stage, arguments = sys.argv[1], sys.argv[2:]
    {"fit": fit, "choice": choice, "sweep": sweep, "time": time, "accuracy": accuracy,
     "worst": worst}.get(stage, lambda _: sys.exit(__doc__))(arguments)


if __name__ == "__main__":
    main()
