#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch2-2b3b-tables.py: the tables of Helmholtz CH2.2b3b's report
(tetraleaf-validate/results/helmholtz-ch2-2b3b.md), every table family's build per level in a store,
from the launches of tools/helmholtz/tasks/ch2-2b3b-runs.sh.

    python3 tools/helmholtz/tasks/ch2-2b3b-tables.py sweep <dir> <name>         # per kD, store against cold
    python3 tools/helmholtz/tasks/ch2-2b3b-tables.py levels <dir> <name> <kD>   # per family and level at kD
    python3 tools/helmholtz/tasks/ch2-2b3b-tables.py families <dir>             # the `families` stage
    python3 tools/helmholtz/tasks/ch2-2b3b-tables.py capped <dir> [<launch>]    # `capped` against `real`
    python3 tools/helmholtz/tasks/ch2-2b3b-tables.py selftest

<name> is a stage of the runs script (`real`, `repeat`, `smoke`, `families-<m2l>`): its launches
<dir>/<name>-store.md (the sweep sharing one store) and <dir>/<name>-cold.md (every case without
one). A run's families are the RCR tables ("RCR tables by level") and the waves, the matrices and the
diagonal form ("M2L tables by level"); its tables' seconds are the four table parts of "Build" (the
slowest rank's wall time), its thread-seconds and parts the level rows summed.
`sweep`: per kD the build and the tables' seconds of both launches and their ratio, each family's
parts built/reused with the store, the thread-seconds of both, the tables' MB, the store's MB after
the case and whether the checksums agree. `levels`: per family and level of one kD's run, k̂_l, p,
q, the parts built and reused with the store, the thread-seconds with and without it, the level's
MB. `families`: `sweep`'s columns for each `families-<m2l>` stage found. `capped`: per kD the
`capped` launch's (<dir>/capped.md, or <dir>/<launch>: `cap256/capped.md` for a launch at another
CAP_MB) parts built and reused, tables' seconds and store MB against `real-store`'s, its checksums
against `real-cold`'s. A run's level rows are keyed by its kD and occurrence: a run without "M2L tables
by level" rows before another run of the same kD would shift the second's key (none of CH2.2b3b's
launches has one). Python 3.9 standard library only; the parsers are tools/helmholtz/common.py's.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

RCR = "RCR tables by level"
M2L = "M2L tables by level"
FAMILIES = ["RCR", "waves", "matrices", "diagonal"]
PARTS = ["RCR tables s", "plane-wave tables s", "matrices s", "diagonal tables s"]


def _keys(rows, new_run):
    """Each row's run key, its kD cell (`1000 (2)` for a kD's second run, the `repeat` stage's)."""
    seen, keys, last = {}, [], None
    for r in rows:
        if new_run(r, last):
            seen[r["kD"]] = seen.get(r["kD"], 0) + 1
        last = r
        n = seen[r["kD"]]
        keys.append(r["kD"] if n == 1 else f"{r['kD']} ({n})")
    return keys


def _order(r):
    """A level row's place within its run: the family's, then the level."""
    family = FAMILIES.index(r.get("family", "RCR"))
    return (family, common.number(r["level"], 0))


def runs(path):
    """Per run, in order, keyed by its kD cell: the run row, the "Build" row and the level rows of
    every family, each with a "family" (`RCR` for the RCR tables). A run's level rows of one table
    start a new run where the kD changes or (family, level) does not rise."""
    found = common.tables(path)

    def level_run(r, last):
        return last is None or r["kD"] != last["kD"] or _order(r) <= _order(last)

    out = {}
    rows = common.accuracy_rows(path)
    for key, r in zip(_keys(rows, lambda r, last: True), rows):
        out[key] = {"run": r, "build": None, "levels": []}
    rows = common.build_rows(path)
    for key, r in zip(_keys(rows, lambda r, last: True), rows):
        out[key]["build"] = r
    for heading in (RCR, M2L):
        t = common.find_table(found, heading=heading)
        rows = [dict(r, family=r.get("family", "RCR")) for r in (t.rows if t else [])]
        for key, r in zip(_keys(rows, level_run), rows):
            if key in out:
                out[key]["levels"].append(r)
    return out


def total(levels, key, family=None):
    return sum(
        common.number(r[key], 0.0) for r in levels if family is None or r["family"] == family
    )


def tables_seconds(run):
    """The four table parts of a run's "Build" row, summed (None without them)."""
    if run["build"] is None:
        return None
    parts = [common.number(run["build"].get(p)) for p in PARTS]
    return None if any(p is None for p in parts) else sum(parts)


def store_mb(run):
    """The store's MB after the run: the RCR tables' column, built last."""
    rcr = [r for r in run["levels"] if r["family"] == "RCR"]
    return rcr[0]["store MB"] if rcr else "–"


def same(a, b):
    return "same" if a["run"]["checksum"] == b["run"]["checksum"] else "**differ**"


def sweep_rows(store, cold):
    print(
        "| kD | build s (store) | build s (cold) | tables s (store) | tables s (cold) | ÷ "
        "| RCR built/reused | waves | matrices | diagonal | thread-s (store) | thread-s (cold) "
        "| tables MB | store MB | checksums |"
    )
    print("| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |")
    for kd, s in store.items():
        c = cold.get(kd)
        if c is None:
            continue
        ts, tc = tables_seconds(s), tables_seconds(c)
        ratio = f"{ts / tc:.2f}" if ts is not None and tc else "–"
        seconds = ["–" if x is None else f"{x:.3f}" for x in (ts, tc)]
        parts = [
            f"{total(s['levels'], 'built', f):.0f}/{total(s['levels'], 'reused', f):.0f}"
            for f in FAMILIES
        ]
        print(
            f"| {kd} | {s['build']['build s']} | {c['build']['build s']} | {seconds[0]} "
            f"| {seconds[1]} | {ratio} | {' | '.join(parts)} "
            f"| {total(s['levels'], 'thread-s'):.3f} | {total(c['levels'], 'thread-s'):.3f} "
            f"| {total(s['levels'], 'MB'):.1f} | {store_mb(s)} | {same(s, c)} |"
        )


def sweep(directory, name):
    sweep_rows(
        runs(Path(directory) / f"{name}-store.md"), runs(Path(directory) / f"{name}-cold.md")
    )


def levels(directory, name, kd):
    s = runs(Path(directory) / f"{name}-store.md")[kd]
    c = runs(Path(directory) / f"{name}-cold.md").get(kd, {"levels": []})
    cold = {(r["family"], r["level"]): r for r in c["levels"]}
    print("| family | level | k̂_l | p | q | built | reused | thread-s (store) | thread-s (cold) | MB |")
    print("| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for r in s["levels"]:
        rc = cold.get((r["family"], r["level"]), {})
        print(
            f"| {r['family']} | {r['level']} | {r['k̂_l']} | {r['p']} | {r['q']} | {r['built']} "
            f"| {r['reused']} | {r['thread-s']} | {rc.get('thread-s', '–')} | {r['MB']} |"
        )


def families(directory):
    for path in sorted(Path(directory).glob("families-*-store.md")):
        name = path.name[: -len("-store.md")]
        print(f"`{name}`:")
        print()
        sweep(directory, name)
        print()


def capped(directory, launch="capped.md"):
    cap = runs(Path(directory) / launch)
    full = runs(Path(directory) / "real-store.md")
    cold = runs(Path(directory) / "real-cold.md")
    print(
        "| kD | built (capped) | reused (capped) | built (uncapped) | reused (uncapped) "
        "| tables s (capped) | tables s (uncapped) | tables s (cold) "
        "| store MB (capped) | store MB (uncapped) | checksums (cold) |"
    )
    print("| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |")
    for kd, r in cap.items():
        f, c = full.get(kd), cold.get(kd)
        if f is None or c is None:
            continue
        seconds = [tables_seconds(x) for x in (r, f, c)]
        seconds = ["–" if x is None else f"{x:.3f}" for x in seconds]
        print(
            f"| {kd} | {total(r['levels'], 'built'):.0f} | {total(r['levels'], 'reused'):.0f} "
            f"| {total(f['levels'], 'built'):.0f} | {total(f['levels'], 'reused'):.0f} "
            f"| {' | '.join(seconds)} | {store_mb(r)} | {store_mb(f)} | {same(r, c)} |"
        )


SAMPLE = """| Workload | N | kD | degrees | charges | m | P2P | M2L | ranks × threads | levels | leaf level | p by level | leaves | max leaf | build s | evaluate s | φ | ∇φ | checksum | ÷ Rotation |
| --- | ---: | --- | --- | --- | ---: | --- | --- | --- | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- |
| W1 | 10 | 15 | ε = 1e-6 | complex | 1 | neon | auto | 1 × 2 | 4 | 3 | 0×2, 9, 9 | 8 | 3 | 0.10 | 0.01 | 1e-7 | 1e-7 | 00000000000000aa | – |
| W1 | 10 | 30 | ε = 1e-6 | complex | 1 | neon | auto | 1 × 2 | 4 | 3 | 0×2, 9, 9 | 8 | 3 | 0.20 | 0.01 | 1e-7 | 1e-7 | 00000000000000bb | – |

## Build

| Workload | N | kD | degrees | M2L | ranks × threads | build s | RCR tables s | matrices s | plane-wave tables s | diagonal tables s | evaluate s | checksum |
| --- | ---: | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | --- |
| W1 | 10 | 15 | ε = 1e-6 | auto | 1 × 2 | 0.100 | 0.050 | 0.010 | 0.020 | 0.000 | 0.010 | 00000000000000aa |
| W1 | 10 | 30 | ε = 1e-6 | auto | 1 × 2 | 0.200 | {rcr} | {matrices} | 0.020 | 0.000 | 0.010 | 00000000000000bb |

## RCR tables by level

| Workload | N | kD | degrees | M2L | ranks × threads | level | k̂_l | p | q | built | reused | thread-s | MB | store MB |
| --- | ---: | --- | --- | --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| W1 | 10 | 15 | ε = 1e-6 | auto | 1 × 2 | 2 | 1.0 + 0.0i | 9 | 9 | 10 | 0 | 0.0400 | 1.00 | {store} |
| W1 | 10 | 30 | ε = 1e-6 | auto | 1 × 2 | 2 | 2.0 + 0.0i | 9 | 9 | 10 | 0 | 0.0400 | 1.00 | {store} |
| W1 | 10 | 30 | ε = 1e-6 | auto | 1 × 2 | 3 | 1.0 + 0.0i | 9 | 9 | {built} | {reused} | {seconds} | 1.00 | {store} |

## M2L tables by level

| Workload | N | kD | degrees | M2L | ranks × threads | family | level | k̂_l | p | q | built | reused | thread-s | MB | store MB |
| --- | ---: | --- | --- | --- | --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| W1 | 10 | 15 | ε = 1e-6 | auto | 1 × 2 | waves | 3 | 0.5 + 0.0i | 9 | 9 | 1 | 0 | 0.0100 | 2.00 | {store} |
| W1 | 10 | 15 | ε = 1e-6 | auto | 1 × 2 | matrices | 2 | 1.0 + 0.0i | 9 | 9 | 1 | 0 | 0.0200 | 3.00 | {store} |
| W1 | 10 | 30 | ε = 1e-6 | auto | 1 × 2 | waves | 3 | 1.0 + 0.0i | 9 | 9 | {built} | {reused} | {seconds} | 2.00 | {store} |
| W1 | 10 | 30 | ε = 1e-6 | auto | 1 × 2 | matrices | 2 | 2.0 + 0.0i | 9 | 9 | 1 | 0 | 0.0200 | 3.00 | {store} |
| W1 | 10 | 30 | ε = 1e-6 | auto | 1 × 2 | diagonal | 2 | 2.0 + 0.0i | 9 | 9 | 2 | 0 | 0.0300 | 4.00 | {store} |
"""


def selftest():
    import io
    import tempfile
    from contextlib import redirect_stdout

    def captured(f, *args):
        buf = io.StringIO()
        with redirect_stdout(buf):
            f(*args)
        return buf.getvalue().splitlines()

    with tempfile.TemporaryDirectory() as d:
        store = SAMPLE.format(
            rcr="0.010", matrices="0.010", store="2.00", built=0, reused=1, seconds="0.0000"
        )
        cold = SAMPLE.format(
            rcr="0.050", matrices="0.030", store="–", built=1, reused=0, seconds="0.0400"
        )
        Path(d, "x-store.md").write_text(store, encoding="utf-8")
        Path(d, "x-cold.md").write_text(cold, encoding="utf-8")
        Path(d, "families-dense-store.md").write_text(store, encoding="utf-8")
        Path(d, "families-dense-cold.md").write_text(cold, encoding="utf-8")
        Path(d, "real-store.md").write_text(store, encoding="utf-8")
        Path(d, "real-cold.md").write_text(cold, encoding="utf-8")
        Path(d, "capped.md").write_text(cold.replace("| – |", "| 1.00 |"), encoding="utf-8")
        found = runs(Path(d, "x-store.md"))
        assert list(found) == ["15", "30"], list(found)
        assert [r["family"] for r in found["30"]["levels"]] == [
            "RCR", "RCR", "waves", "matrices", "diagonal"
        ], found["30"]["levels"]
        lines = captured(sweep, d, "x")
        assert len(lines) == 4, lines
        row = common.cells(lines[3])
        assert row[0] == "30", row
        assert row[3] == "0.040" and row[4] == "0.100" and row[5] == "0.40", row
        assert row[6:10] == ["10/1", "0/1", "1/0", "2/0"], row
        assert row[10] == "0.090" and row[11] == "0.170", row
        assert row[12] == "11.0" and row[13] == "2.00" and row[14] == "same", row
        lines = captured(levels, d, "x", "30")
        assert len(lines) == 7, lines
        assert common.cells(lines[4])[:2] == ["waves", "3"], lines[4]
        assert common.cells(lines[4])[5:9] == ["0", "1", "0.0000", "0.0400"], lines[4]
        lines = captured(families, d)
        assert lines[0] == "`families-dense`:" and len(lines) == 7, lines
        lines = captured(capped, d)
        assert len(lines) == 4, lines
        assert common.cells(lines[3]) == [
            "30", "15", "0", "13", "2", "0.100", "0.040", "0.100", "1.00", "2.00", "same"
        ], lines
        Path(d, "c").mkdir()
        Path(d, "c", "capped.md").write_text(store, encoding="utf-8")
        lines = captured(capped, d, "c/capped.md")
        assert common.cells(lines[3])[1:3] == ["13", "2"], lines
    print("selftest passed")


def main(argv):
    if argv[1:2] == ["selftest"]:
        selftest()
    elif len(argv) == 4 and argv[1] == "sweep":
        sweep(argv[2], argv[3])
    elif len(argv) == 5 and argv[1] == "levels":
        levels(argv[2], argv[3], argv[4])
    elif len(argv) == 3 and argv[1] == "families":
        families(argv[2])
    elif len(argv) in (3, 4) and argv[1] == "capped":
        capped(*argv[2:])
    else:
        print(__doc__, file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
