#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch8-9-tables.py: the tables of Helmholtz CH8.9's report
(tetraleaf-validate/results/helmholtz-ch8-9.md) from `tools/helmholtz/tasks/ch8-9-campaign.sh`'s outputs.

    python3 tools/helmholtz/tasks/ch8-9-tables.py <root>
    python3 tools/helmholtz/tasks/ch8-9-tables.py selftest

<root> holds `kathleen-<n>n/<part>/` (n = 1, 2, 4; parts timed, memory, counted), each file one launch of
`helmholtz_accuracy` named `<setting>-<case>.r<ranks>x<threads>.<launch>.md` (ch8-9-runs.sh; settings c1, c4, c1mem,
c4mem: the replicated top's byte cap per node, 1 or 4 GiB, under `MultipoleBuffers::Shared`). The launches are read by
ch8-2-tables.py's `launch` (the same harness output), with CH8.8's columns of "Top and stores per rank and node" (the
values the multipole exchange's buffers hold, the buffers built) and the cap per node from "top cap bytes rank" × the
ranks per node, checked against the file name. A time is the slowest rank's last evaluation of three (`evaluate s`); a
setting's time is the median of its launches, its spread the largest over the smallest minus one.

The reading, fixed at the plan (docs/helmholtz/tasks/CH8.9.md, "Machine runs"): 1 GiB per node becomes the Helmholtz
default if
  (a) every case's checksum is the same over every launch and CH8.1d's,
  (b) the node's peak Pss under 1 GiB is lower than under 4 GiB in every memory case (40 and 160 ranks per node), and
  (c) on each timed case 1 GiB's median is at most 4 GiB's × (1 + margin), the margin the larger of 2 % and the two
      settings' larger spread (CH8.7 §2's).
(c) failing keeps 4 GiB; (b) missing with (a) and (c) passing is a question for the user; (a) failing is a defect.

Sections, each a Markdown table: 1. memory (per case, nodes and ranks per node: the node's peak Pss, the top's and the
exchange's buffers per node, both caps); 2. the time (4 × 40); 3. bits; then the verdict.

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
CAP = {"c1": 1024, "c4": 4096, "c1mem": 1024, "c4mem": 4096}
MEMORY = {"c1mem", "c4mem"}
TIMED = {"c1", "c4"}
LEAST_MARGIN = 0.02


def launch(path):
    """One output's values (ch8-2-tables.py's) with the held buffers and the cap checked, or None."""
    values = ch82.launch(path)
    if values is None:
        return None
    if values["setting"] not in CAP:
        raise SystemExit(f"{path}: unknown setting {values['setting']!r}")
    top = common.find_table(common.tables(path), heading="Top and stores per rank and node").rows[0]
    values["held_rank"] = common.number(top.get("exchange held MiB rank max"))
    values["held_node"] = common.number(top.get("exchange held MiB node max"))
    values["buffers"] = top.get("buffers", "–")
    values["cap"] = CAP[values["setting"]]
    cap_rank = common.number(top.get("top cap bytes rank"))
    built = None if cap_rank is None else round(cap_rank * values["per_node"] / (1 << 20))
    if values["buffers"] != "shared":
        raise SystemExit(f"{path}: built {values['buffers']!r} buffers, the plan runs `shared`")
    if built is None or abs(built - values["cap"]) > 1:
        raise SystemExit(f"{path}: a cap of {built} MiB per node, the file name says {values['cap']}")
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
    """The memory rows and the verdict (b): the node's peak Pss lower under 1 GiB in every case."""
    launches = [v for p in ("memory", "counted") for v in parts.get(p, []) if v["setting"] in MEMORY]
    rows, verdict, cases = [], True, 0
    for (case, nodes, per_node), runs in sorted(group(launches, "case", "nodes", "per_node").items(),
                                                key=lambda item: (item[0][2], item[0][0], item[0][1])):
        four = [v for v in runs if v["cap"] == 4096]
        one = [v for v in runs if v["cap"] == 1024]
        if not four or not one:
            verdict = False
            continue
        cases += 1
        a, b = four[-1], one[-1]
        measured = a["pss"] is not None and b["pss"] is not None
        lower = measured and b["pss"] < a["pss"]
        verdict = verdict and lower
        rows.append([CASES.get(case, case), nodes, per_node, f(a["pss"]), f(b["pss"]),
                     f(b["pss"] - a["pss"]) if measured else "–", pct(b["pss"] / a["pss"] - 1) if measured else "–",
                     f(a["top_node"], 1), f(b["top_node"], 1), f(a["held_node"], 1), f(b["held_node"], 1),
                     f(a["held_rank"], 1), f(b["held_rank"], 1),
                     ("lower" if lower else "not lower") if measured else "no Pss"])
    header = ["case", "nodes", "ranks per node", "Pss peak GB 4 GiB", "Pss peak GB 1 GiB", "change GB", "change",
              "top MiB node 4 GiB", "top MiB node 1 GiB", "exchange held MiB node 4 GiB",
              "exchange held MiB node 1 GiB", "exchange held MiB rank 4 GiB", "exchange held MiB rank 1 GiB", "(b)"]
    return table(header, rows), verdict and cases > 0


def timed(parts):
    """The time's rows and the verdict (c): 1 GiB's median no slower than 4 GiB's beyond the margin, every case."""
    launches = parts.get("timed", [])
    rows, verdict = [], bool(launches)
    for (case, nodes), runs in sorted(group(launches, "case", "nodes").items()):
        four = [v["evaluate"] for v in runs if v["cap"] == 4096]
        one = [v["evaluate"] for v in runs if v["cap"] == 1024]
        if len(four) < 3 or len(one) < 3:
            verdict = False
            continue
        t4, t1 = median(four), median(one)
        margin = max(LEAST_MARGIN, spread(four) or 0, spread(one) or 0)
        change = t1 / t4 - 1
        ok = change <= margin
        verdict = verdict and ok
        rows.append([CASES.get(case, case), nodes, f"{len(four)}/{len(one)}", " ".join(f(t) for t in four),
                     " ".join(f(t) for t in one), f(t4), f(t1), pct(change), pct(margin),
                     "pass" if ok else "fail"])
    header = ["case", "nodes", "launches 4/1 GiB", "4 GiB s", "1 GiB s", "4 GiB median s", "1 GiB median s",
              "change", "margin", "(c)"]
    return table(header, rows), verdict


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


def verdict(a, b, c):
    """The plan's rule on the three verdicts."""
    if not a:
        return "a defect: the outputs differ, stop"
    if not c:
        return "4 GiB stays (the time)"
    if not b:
        return "a question for the user (the peak not lower in every case)"
    return "1 GiB becomes the default"


def selftest():
    def run(setting, case="w1k1000", nodes=4, per_node=40, **extra):
        return dict({"setting": setting, "case": case, "nodes": nodes, "per_node": per_node, "cap": CAP[setting],
                     "checksum": CH8_1D["w1k1000"], "pss": 34.0, "top_node": 6000.0, "held_node": 800.0,
                     "held_rank": 30.0, "evaluate": 4.6}, **extra)

    lower = {"memory": [run("c4mem"), run("c1mem", pss=32.0, top_node=570.0)]}
    assert memory(lower)[1] is True
    assert memory({"memory": [run("c4mem"), run("c1mem", pss=34.0)]})[1] is False
    assert memory({"memory": [run("c4mem")]})[1] is False
    assert memory({"memory": [run("c4mem", pss=None), run("c1mem", pss=None)]})[1] is False
    # The counted cases count too.
    counted = {"memory": lower["memory"],
               "counted": [run("c4mem", per_node=160, pss=42.0), run("c1mem", per_node=160, pss=43.0)]}
    assert memory(counted)[1] is False

    def times(four, one, case="w1k1000"):
        return [run("c4", case=case, evaluate=t) for t in four] + [run("c1", case=case, evaluate=t) for t in one]

    assert timed({"timed": times([4.6, 4.61, 4.62], [4.65, 4.66, 4.67])})[1] is True  # +1.1 % within 2 %
    assert timed({"timed": times([4.6, 4.61, 4.62], [4.75, 4.76, 4.77])})[1] is False  # +3.3 % beyond 2 %
    assert timed({"timed": times([4.6, 4.8, 5.0], [4.9, 4.95, 5.0])})[1] is True  # +3.1 % within an 8.7 % spread
    assert timed({"timed": times([4.6, 4.61], [4.5, 4.51, 4.52])})[1] is False  # a launch missing
    both = times([4.6, 4.61, 4.62], [4.6, 4.61, 4.62]) + times([1.6, 1.61, 1.62], [1.7, 1.71, 1.72], "w3k500")
    assert timed({"timed": both})[1] is False  # W3 +6.2 % fails it
    assert bits(lower)[1] is True
    assert bits({"memory": [run("c4mem"), run("c1mem", checksum="0")]})[1] is False
    assert verdict(True, True, True) == "1 GiB becomes the default"
    assert verdict(True, False, True).startswith("a question")
    assert verdict(True, True, False).startswith("4 GiB stays")
    assert verdict(False, True, True).startswith("a defect")
    print("selftest: ok")


def main(argv):
    if len(argv) != 2:
        raise SystemExit(__doc__)
    if argv[1] == "selftest":
        selftest()
        return
    parts = read(argv[1])
    text, verdict_b = memory(parts)
    print("## 1. Memory (`Shared`; one launch per setting, untimed)\n")
    print(text)
    text, verdict_c = timed(parts)
    print("\n## 2. The time (three launches per setting)\n")
    print(text)
    text, verdict_a = bits(parts)
    print("\n## 3. Bits\n")
    print(text)
    print(f"\nverdict: (a) {verdict_a}, (b) {verdict_b}, (c) {verdict_c}: {verdict(verdict_a, verdict_b, verdict_c)}")


if __name__ == "__main__":
    main(sys.argv)
