#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch4-7b1c-tables.py: the tables of Helmholtz CH4.7b1c's report, the time rule's choices scored per
level (docs/helmholtz/tasks/CH4.7b1c.md), from tools/helmholtz/tasks/ch4-7b1c-runs.sh's launches:

    python3 tools/helmholtz/tasks/ch4-7b1c-tables.py choices <class>=<dir> …
    python3 tools/helmholtz/tasks/ch4-7b1c-tables.py summary <class>=<dir> …
    python3 tools/helmholtz/tasks/ch4-7b1c-tables.py named <class>=<dir> …
    python3 tools/helmholtz/tasks/ch4-7b1c-tables.py errors <class>=<dir> …
    python3 tools/helmholtz/tasks/ch4-7b1c-tables.py misses <class>=<dir> …
    python3 tools/helmholtz/tasks/ch4-7b1c-tables.py selftest

A launch is one case under one setting (`<case>-<setting>-<round>.md`: off, machine, form, rcr). Per (case, setting) a
level's M2L seconds ("M2L per level", the second evaluation's) is the median of its launches. Per level in the rule's
range (k a ≥ 2.8, "Time rule") on which `off` runs the waves or RCR, the options are CH4.3b2a's
(`ch4-3b2a-tables.py`'s `choices`, by import): the waves or RCR from `off`, the form from `form` where it ran the form,
RCR from `rcr`; the rule's choice is `machine`'s, scored by that option's median over the fastest's. The plan's reading:
a hit within 1.05×; levels whose fastest option is below 5 ms listed, not scored.
"""

import importlib.util
import statistics
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import common  # noqa: E402

_spec = importlib.util.spec_from_file_location("ch4_3b2a_tables", HERE / "ch4-3b2a-tables.py")
base = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(base)

WITHIN = 1.05
FLOOR = 5e-3
SETTINGS = ("off", "machine", "form", "rcr")
# CH4.6a2 §5–§6's levels: (class, case, level).
NAMED = [("x86", "w3n1000000-500-1e-8", 4), ("neon", "w1-200-1e-7", 4), ("neon", "w1-500-1e-8", 5),
         ("neon", "w3n1000000-200-1e-8", 3)]


def parse_name(stem):
    """(case, setting, round) of `<case>-<setting>-<round>`."""
    rest, _, rnd = stem.rpartition("-")
    case, _, setting = rest.rpartition("-")
    return case, setting, int(rnd)


def collect(directory):
    """{case: {setting: {"levels": {level: (p, ran, median s)}, "main": [rows], "ka": {level: k a}}}}."""
    raw = defaultdict(lambda: defaultdict(list))
    for path in sorted(Path(directory).glob("*.md")):
        case, setting, _ = parse_name(path.stem)
        if setting not in SETTINGS:
            continue
        main, levels, ka = base.runs(path)
        if not levels:
            continue
        # One setting per launch: the file's one row set, whatever its "M2L" names it.
        (name, lv), = levels.items() if len(levels) == 1 else [(None, None)]
        if lv is None:
            continue
        row = next(iter(main.values()), {})
        raw[case][setting].append((lv, row, ka))
    out = {}
    for case, settings in raw.items():
        out[case] = {}
        for setting, launches in settings.items():
            levels = {}
            for level in launches[0][0]:
                values = [lv[level] for lv, _, _ in launches if level in lv]
                p, ran = values[0][0], values[0][1]
                levels[level] = (p, ran, statistics.median(v[2] for v in values))
            out[case][setting] = {"levels": levels, "main": [r for _, r, _ in launches], "ka": launches[0][2],
                                  "launches": len(launches)}
    return out


def choices(case_data):
    """CH4.3b2a's choices on the medians: [(level, p, k a, options, own, took, took's own s)]."""
    if not set(SETTINGS) <= set(case_data):
        return []
    lv = {s: case_data[s]["levels"] for s in SETTINGS}
    ka = case_data["machine"]["ka"] or case_data["off"]["ka"]
    out = []
    for level, (p, ran, seconds) in sorted(lv["off"].items()):
        if level not in ka or ka[level] < base.MIN_KA:
            continue
        own = base.kind(ran)
        if own == "other":
            continue
        options = {"waves" if own == "waves" else "rcr": seconds}
        if level in lv["form"] and base.kind(lv["form"][level][1]) == "form":
            options["form"] = lv["form"][level][2]
        if level in lv["rcr"] and base.kind(lv["rcr"][level][1]) == "rcr" and "rcr" not in options:
            options["rcr"] = lv["rcr"][level][2]
        p_m, ran_m, s_m = lv["machine"][level]
        out.append((level, p_m, ka[level], options, own, base.kind(ran_m), s_m))
    return out


def arguments(args):
    for arg in args:
        cls, where = arg.split("=", 1)
        yield cls, collect(where)


def fmt(x):
    return f"{x:.4f}" if x is not None else "–"


def scored(options, took, own_s):
    best = min(options.values())
    return options.get(took, own_s), best


def cmd_choices(args):
    print("| class | case | level | p | k a | off runs | waves s | form s | RCR s | rule took | ÷ best | |")
    print("| --- | --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | ---: | --- |")
    for cls, data in arguments(args):
        for case in sorted(data):
            for level, p, ka, options, own, took, s_m in choices(data[case]):
                took_s, best = scored(options, took, s_m)
                mark = "below the floor" if best < FLOOR else ("hit" if took_s <= WITHIN * best else "**miss**")
                print(f"| {cls} | {case} | {level} | {p} | {ka:.2f} | {own} | {fmt(options.get('waves'))} "
                      f"| {fmt(options.get('form'))} | {fmt(options.get('rcr'))} | {took} | {took_s / best:.2f} | {mark} |")


def cmd_summary(args):
    print("| class | levels scored | hits (≤ 1.05×) | misses | of them with a choice (hits / levels) | seconds lost "
          "| seconds at the best | below the floor |")
    print("| --- | ---: | ---: | ---: | --- | ---: | ---: | ---: |")
    for cls, data in arguments(args):
        n = hits = small = choice_n = choice_hits = 0
        lost = at_best = 0.0
        for case in data:
            for level, p, ka, options, own, took, s_m in choices(data[case]):
                took_s, best = scored(options, took, s_m)
                if best < FLOOR:
                    small += 1
                    continue
                n += 1
                hit = took_s <= WITHIN * best
                hits += hit
                # A level with one option (no class passes, so `form` and `rcr` keep the waves) is a hit by itself.
                if len(options) > 1:
                    choice_n += 1
                    choice_hits += hit
                lost += took_s - best
                at_best += best
        print(f"| {cls} | {n} | {hits} | {n - hits} | {choice_hits} / {choice_n} | {lost:.3f} | {at_best:.3f} | {small} |")


def cmd_misses(args):
    """Each miss above the floor with its seconds lost over the case's M2L (`machine`'s Σ of medians)."""
    print("| class | case | level | took | ÷ best | lost s | case's M2L s | share |")
    print("| --- | --- | ---: | --- | ---: | ---: | ---: | ---: |")
    for cls, data in arguments(args):
        for case in sorted(data):
            if "machine" not in data[case]:
                continue
            total = sum(v[2] for v in data[case]["machine"]["levels"].values())
            for level, p, ka, options, own, took, s_m in choices(data[case]):
                took_s, best = scored(options, took, s_m)
                if best >= FLOOR and took_s > WITHIN * best:
                    print(f"| {cls} | {case} | {level} | {took} | {took_s / best:.2f} | {took_s - best:.4f} "
                          f"| {total:.3f} | {100 * (took_s - best) / total:.1f} % |")


def cmd_named(args):
    print("| class | case | level | options | rule took | ÷ best | CH4.6a2's reading |")
    print("| --- | --- | ---: | --- | --- | ---: | --- |")
    for cls, data in arguments(args):
        for want_cls, case, level in NAMED:
            if case not in data:
                continue
            for lvl, p, ka, options, own, took, s_m in choices(data[case]):
                if lvl != level:
                    continue
                took_s, best = scored(options, took, s_m)
                opts = ", ".join(f"{k} {v:.4f}" for k, v in sorted(options.items()))
                note = "named on this class" if want_cls == cls else f"named on {want_cls}"
                print(f"| {cls} | {case} | {level} | {opts} | {took} | {took_s / best:.2f} | {note} |")


def cmd_errors(args):
    print("| class | case | setting | φ ÷ off | ∇φ ÷ off | evaluate ÷ off | build ÷ off |")
    print("| --- | --- | --- | ---: | ---: | ---: | ---: |")
    for cls, data in arguments(args):
        for case in sorted(data):
            if "off" not in data[case]:
                continue
            def med(setting, key):
                values = [common.number(r.get(key, "")) for r in data[case][setting]["main"]]
                values = [v for v in values if v is not None]
                return statistics.median(values) if values else None
            for setting in ("machine", "form", "rcr"):
                if setting not in data[case]:
                    continue
                cells = []
                for key in ("φ", "∇φ", "evaluate s", "build s"):
                    a, b = med(setting, key), med("off", key)
                    cells.append(f"{a / b:.3f}" if a is not None and b else "–")
                print(f"| {cls} | {case} | {setting} | {' | '.join(cells)} |")


def selftest():
    assert parse_name("w3n1000000-200-1e-8-form-2") == ("w3n1000000-200-1e-8", "form", 2)
    assert parse_name("w2-100-1e-3-off-1") == ("w2-100-1e-3", "off", 1)
    data = {s: {"levels": {}, "ka": {3: 5.0, 2: 1.0}, "main": [], "launches": 3} for s in SETTINGS}
    data["off"]["levels"] = {2: (10, "rotation", 0.1), 3: (20, "planewave", 1.0)}
    data["form"]["levels"] = {2: (10, "rotation", 0.1), 3: (20, "diagonal 34", 0.8)}
    data["rcr"]["levels"] = {2: (10, "rotation", 0.1), 3: (20, "rotation", 2.0)}
    data["machine"]["levels"] = {2: (10, "rotation", 0.1), 3: (20, "planewave", 1.0)}
    out = choices(data)
    assert len(out) == 1 and out[0][0] == 3 and out[0][5] == "waves"
    took_s, best = scored(out[0][3], out[0][5], out[0][6])
    assert abs(took_s / best - 1.25) < 1e-12
    print("selftest: passed")


def main(argv):
    if len(argv) < 2:
        print(__doc__)
        return 2
    cmd = argv[1]
    if cmd == "selftest":
        selftest()
        return 0
    {"choices": cmd_choices, "summary": cmd_summary, "named": cmd_named, "errors": cmd_errors,
     "misses": cmd_misses}[cmd](argv[2:])
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
