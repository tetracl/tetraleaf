#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch8-8-tables.py: the tables of Helmholtz CH8.8's report
(tetraleaf-validate/results/helmholtz-ch8-8.md) from `tools/helmholtz/tasks/ch8-8-campaign.sh`'s outputs.

    python3 tools/helmholtz/tasks/ch8-8-tables.py <root>
    python3 tools/helmholtz/tasks/ch8-8-tables.py selftest

<root> holds `kathleen-<n>n/<part>/` (n = 1, 2, 4; parts timed, memory, counted), each file one launch of
`helmholtz_accuracy` named `<setting>-<case>.r<ranks>x<threads>.<launch>.md` (ch8-8-runs.sh; settings pl, sh, plmem,
shmem, sh1024mem). The launches are read by ch8-2-tables.py's `launch` (the same harness output), with the columns
CH8.8 added to "Top and stores per rank and node": the values the multipole exchange's buffers hold (MiB, measured,
the largest rank and the largest node) and the buffers built. A time is the slowest rank's last evaluation of three
(`evaluate s`); a setting's time is the median of its launches, its spread the largest over the smallest minus one.

The reading, fixed at the plan (docs/helmholtz/tasks/CH8.8.md, "Machine runs"; the user, 2026-12-15: "As proposed
(Recommended)"): `shared` becomes the Helmholtz default if
  (a) every case's checksum is the same under both settings (and W1's CH8.1d's),
  (b) the node's peak Pss is lower under `shared` in every memory case, and
  (c) the median evaluation of `shared`'s three timed launches is no slower than `per-level`'s beyond the larger of
      the two settings' spreads.

Sections, each a Markdown table: 1. memory (per case, nodes and ranks per node: the node's peak Pss, the exchange's
buffers counted and held per node, both settings); 2. the time (W1 kD 1000 at 4 × 40); 3. the cap under `shared` (1
against 4 GiB per node at 4 nodes); 4. bits; then the verdict.

Python 3.9 standard library only; imports `common.py` and ch8-2-tables.py (its launch reader and helpers).
"""

import importlib.util
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import common  # noqa: E402

_SPEC = importlib.util.spec_from_file_location("ch8_2_tables", HERE / "ch8-2-tables.py")
ch82 = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(ch82)

CASES = ch82.CASES
CH8_1D = ch82.CH8_1D
f, pct, table, median, spread, group = ch82.f, ch82.pct, ch82.table, ch82.median, ch82.spread, ch82.group
SHARED = {"sh", "shmem", "sh1024mem"}
MEMORY = {"plmem", "shmem", "sh1024mem"}
TIMED = {"pl", "sh"}


def launch(path):
    """One output's values (ch8-2-tables.py's) with the held buffers and the setting checked, or None."""
    values = ch82.launch(path)
    if values is None:
        return None
    top = common.find_table(common.tables(path), heading="Top and stores per rank and node").rows[0]
    values["held_rank"] = common.number(top.get("exchange held MiB rank max"))
    values["held_node"] = common.number(top.get("exchange held MiB node max"))
    values["buffers"] = top.get("buffers", "–")
    values["shared"] = values["setting"] in SHARED
    values["cap"] = 1024 if values["setting"] == "sh1024mem" else 4096
    if values["buffers"] != ("shared" if values["shared"] else "per-level"):
        raise SystemExit(f"{path}: built {values['buffers']!r}, the file name says {values['setting']!r}")
    return values


def read(root):
    """Every launch under <root>/kathleen-<n>n/<part>/, by part."""
    parts = defaultdict(list)
    for directory in sorted(Path(root).glob("kathleen-*n/*")):
        for path in sorted(directory.glob("*.md")):
            values = launch(path)
            if values is not None:
                values["part"] = directory.name
                parts[directory.name].append(values)
    return parts


def memory(parts):
    """The rows of the memory cases (the 4 GiB cap) and the verdict (b): Pss lower under `shared` in every case."""
    launches = [v for p in ("memory", "counted") for v in parts.get(p, []) if v["cap"] == 4096
                and v["setting"] in MEMORY]
    rows, verdict, cases = [], True, 0
    for (case, nodes, per_node), runs in sorted(group(launches, "case", "nodes", "per_node").items()):
        pl = [v for v in runs if not v["shared"]]
        sh = [v for v in runs if v["shared"]]
        if not pl or not sh:
            verdict = False
            continue
        cases += 1
        a, b = pl[-1], sh[-1]
        measured = a["pss"] is not None and b["pss"] is not None
        lower = measured and b["pss"] < a["pss"]
        verdict = verdict and lower
        rows.append([CASES.get(case, case), nodes, per_node, f(a["pss"]), f(b["pss"]),
                     f(b["pss"] - a["pss"]) if measured else "–", pct(b["pss"] / a["pss"] - 1) if measured else "–",
                     f(a["buffers_node"], 1), f(a["held_node"], 1),
                     f(b["held_node"], 1), f(a["held_rank"], 1), f(b["held_rank"], 1),
                     ("lower" if lower else "not lower") if measured else "no Pss"])
    header = ["case", "nodes", "ranks per node", "Pss peak GB per-level", "Pss peak GB shared", "change GB",
              "change", "buffers counted MiB node", "held MiB node per-level", "held MiB node shared",
              "held MiB rank per-level", "held MiB rank shared", "(b)"]
    return table(header, rows), verdict and cases > 0


def timed(parts):
    """The time's rows and the verdict (c): `shared`'s median no slower than `per-level`'s beyond the larger spread."""
    launches = parts.get("timed", [])
    rows, verdict = [], bool(launches)
    for (case, nodes), runs in sorted(group(launches, "case", "nodes").items()):
        pl = [v["evaluate"] for v in runs if not v["shared"]]
        sh = [v["evaluate"] for v in runs if v["shared"]]
        if len(pl) < 3 or len(sh) < 3:
            verdict = False
            continue
        t_pl, t_sh = median(pl), median(sh)
        margin = max(spread(pl) or 0, spread(sh) or 0)
        change = t_sh / t_pl - 1
        ok = change <= margin
        verdict = verdict and ok
        rows.append([CASES.get(case, case), nodes, f"{len(pl)}/{len(sh)}", " ".join(f(t) for t in pl),
                     " ".join(f(t) for t in sh), f(t_pl), f(t_sh), pct(change), pct(margin),
                     "pass" if ok else "fail"])
    header = ["case", "nodes", "launches", "per-level s", "shared s", "per-level median s", "shared median s",
              "change", "margin", "(c)"]
    return table(header, rows), verdict


def caps(parts):
    """`shared` under 1 and 4 GiB per node: the node's peak Pss and the top's and the exchange's buffers."""
    launches = [v for v in parts.get("memory", []) if v["shared"] and v["setting"] in MEMORY]
    rows = []
    for (case, nodes), runs in sorted(group(launches, "case", "nodes").items()):
        by_cap = {v["cap"]: v for v in runs}
        if set(by_cap) != {1024, 4096}:
            continue
        for cap in (1024, 4096):
            v = by_cap[cap]
            rows.append([CASES.get(case, case), nodes, f"{cap // 1024} GiB", f(v["pss"]), f(v["top_node"], 1),
                         f(v["held_node"], 1), f(v["buffers_node"], 1)])
    header = ["case", "nodes", "cap per node", "Pss peak GB", "top MiB node", "exchange held MiB node",
              "exchange counted MiB node"]
    return table(header, rows)


def bits(parts):
    """Per case the checksums over every launch, and the verdict (a)."""
    launches = [v for p in parts.values() for v in p]
    rows, verdict = [], bool(launches)
    for (case,), runs in sorted(group(launches, "case").items()):
        sums = sorted({v["checksum"] for v in runs})
        known = CH8_1D.get(case)
        ok = len(sums) == 1 and (known is None or sums == [known])
        verdict = verdict and ok
        rows.append([CASES.get(case, case), len(runs), ", ".join(sums), known or "–", "same" if ok else "differ"])
    return table(["case", "launches", "checksums", "CH8.1d's", "(a)"], rows), verdict


def selftest():
    def run(setting, case="w1k1000", nodes=4, per_node=40, **extra):
        shared = setting in SHARED
        return dict({"setting": setting, "case": case, "nodes": nodes, "per_node": per_node, "shared": shared,
                     "cap": 1024 if setting == "sh1024mem" else 4096, "checksum": CH8_1D["w1k1000"],
                     "pss": 35.0, "buffers_node": 2000.0, "held_node": 2000.0, "held_rank": 70.0,
                     "top_node": 6000.0, "evaluate": 4.8}, **extra)

    lower = {"memory": [run("plmem"), run("shmem", pss=34.0, held_node=700.0)]}
    assert memory(lower)[1] is True
    assert memory({"memory": [run("plmem"), run("shmem", pss=35.0)]})[1] is False
    assert memory({"memory": [run("plmem")]})[1] is False
    assert memory({"memory": [run("plmem", pss=None), run("shmem", pss=None)]})[1] is False
    # The 1 GiB launch is not a memory case of the verdict.
    assert memory({"memory": lower["memory"] + [run("sh1024mem", pss=40.0)]})[1] is True
    assert "1 GiB" in caps({"memory": lower["memory"] + [run("sh1024mem", pss=40.0)]})

    def times(pl, sh):
        return {"timed": [run("pl", evaluate=t) for t in pl] + [run("sh", evaluate=t) for t in sh]}

    assert timed(times([4.8, 4.9, 5.0], [4.85, 4.95, 5.05]))[1] is True  # +1.0 % within a 4.2 % spread
    assert timed(times([4.8, 4.81, 4.82], [5.0, 5.01, 5.02]))[1] is False  # +4.2 % beyond a 0.4 % spread
    assert timed(times([4.8, 4.81, 4.82], [4.5, 4.51, 4.52]))[1] is True  # faster
    assert timed(times([4.8, 4.81], [4.5, 4.51, 4.52]))[1] is False  # a launch missing
    assert bits(lower)[1] is True
    assert bits({"memory": [run("plmem"), run("shmem", checksum="0")]})[1] is False
    print("selftest: ok")


def main(argv):
    if len(argv) != 2:
        raise SystemExit(__doc__)
    if argv[1] == "selftest":
        selftest()
        return
    parts = read(argv[1])
    text, verdict_b = memory(parts)
    print("## 1. Memory (4 GiB per node; one launch per setting, untimed)\n")
    print(text)
    text, verdict_c = timed(parts)
    print("\n## 2. The time (three launches per setting)\n")
    print(text)
    print("\n## 3. The cap under `shared`\n")
    print(caps(parts))
    text, verdict_a = bits(parts)
    print("\n## 4. Bits\n")
    print(text)
    adopt = verdict_a and verdict_b and verdict_c
    print(f"\nverdict: (a) {verdict_a}, (b) {verdict_b}, (c) {verdict_c}: "
          + ("`shared` becomes the default" if adopt else "a question for the user"))


if __name__ == "__main__":
    main(sys.argv)
