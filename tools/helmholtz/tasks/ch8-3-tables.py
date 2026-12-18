#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch8-3-tables.py: the tables of Helmholtz CH8.3's report
(tetraleaf-validate/results/helmholtz-ch8-3.md) from `tools/helmholtz/tasks/ch8-3-runs.sh`'s outputs.

    python3 tools/helmholtz/tasks/ch8-3-tables.py <out-dir>
    python3 tools/helmholtz/tasks/ch8-3-tables.py selftest

<out-dir> holds one launch of `helmholtz_accuracy --levels` per file, `<binary>-<case>.r<ranks>x<threads>.<launch>.md`
(ch8-3-runs.sh; binary `before`, the translations of every level pair, or `after`, only from the first far level). The
launches are read by ch8-2-tables.py's `launch` (the checksum, the node's peak Pss, the build by part), with two tables
of `--levels`: "RCR tables by level" (the MB of each level's RCR tables, the largest rank's: one copy per node under
the default tables per node) and "Translations and leaf expansions" (each level's M2M and L2L level calls' seconds, the
slowest rank's; M2M and L2L each into the level's boxes). A level without a row holds no RCR table, and its calls did no
work.

The reading, fixed at the plan (docs/helmholtz/tasks/CH8.3.md, "Machine runs"):
  left out: the `after` run's RCR tables on levels 0 and 1 (no V, W or X pair reads their expansions in any octree)
            are 0 MB, and every other level's MB is the `before` run's (the levels above the first far level are 0
            and 1 on W1's cases, unpruned with V pairs from level 2; a case whose first far level lies deeper would
            leave out more, which this reading does not ask);
  bits: every `after` checksum is its `before` checksum.
The seconds and the Pss are reported, not decided on.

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

f, table = ch82.f, ch82.table
CASES = {
    "w1k1000": "W1 kD = 1000, 10⁻⁶",
    "w1k500": "W1 kD = 500, 10⁻⁶",
    "w1k100": "W1 kD = 100, 10⁻⁶",
}
BINARIES = ("before", "after")
TOP = (0, 1)  # the levels without a V, W or X pair in any octree


def by_level(found, heading, columns):
    """{level: [the columns' numbers]} of the table under `heading`, or {} without it."""
    found_table = common.find_table(found, heading=heading)
    if found_table is None:
        return {}
    return {int(row["level"]): [common.number(row[c], 0.0) for c in columns] for row in found_table.rows}


def launch(path):
    """One output's values (ch8-2-tables.py's) with the RCR MB and the translations' seconds by level, or None."""
    values = ch82.launch(path)
    if values is None:
        return None
    if values["setting"] not in BINARIES:
        raise SystemExit(f"{path}: unknown binary {values['setting']!r}")
    found = common.tables(path)
    values["mb"] = {l: v[0] for l, v in by_level(found, "RCR tables by level", ["MB"]).items()}
    values["seconds"] = by_level(found, "Translations and leaf expansions", ["M2M s", "L2L s"])
    values["rcr_s"] = values["build_parts"].get("RCR tables s")
    return values


def read(root):
    """Every launch in <root>, by case and binary (the last launch of each)."""
    runs = defaultdict(dict)
    for path in sorted(Path(root).glob("*.md")):
        values = launch(path)
        if values is not None:
            runs[values["case"]][values["setting"]] = values
    return runs


def levels_text(mb):
    """`1: 151.2, 2: 178.3` of the levels holding tables."""
    return ", ".join(f"{l}: {mb[l]:.1f}" for l in sorted(mb) if mb[l] > 0) or "none"


def order(runs):
    return sorted(runs, key=lambda c: list(CASES).index(c) if c in CASES else len(CASES))


def rows(runs):
    """The two tables and the verdicts (left out, bits) over every case with both binaries."""
    out, seconds, left, same, cases = [], [], True, True, 0
    for case in order(runs):
        pair = runs[case]
        if not all(b in pair for b in BINARIES):
            continue
        cases += 1
        a, b = pair["before"], pair["after"]
        top_a = sum(a["mb"].get(l, 0.0) for l in TOP)
        top_b = sum(b["mb"].get(l, 0.0) for l in TOP)
        rest = sorted((set(a["mb"]) | set(b["mb"])) - set(TOP))
        kept = all(a["mb"].get(l, 0.0) == b["mb"].get(l, 0.0) for l in rest)
        ok_left = top_b == 0.0 and kept
        ok_bits = a["checksum"] == b["checksum"]
        left, same = left and ok_left, same and ok_bits
        out.append([CASES.get(case, case), f"{a['nodes']} × {a['per_node']}", levels_text(a["mb"]),
                    levels_text(b["mb"]), f(top_a, 1), f(top_b, 1), f(sum(a["mb"].values()), 1),
                    f(sum(b["mb"].values()), 1), f(a["rcr_s"], 3), f(b["rcr_s"], 3), f(a["pss"]), f(b["pss"]),
                    a["checksum"], "same" if ok_bits else "differ", "yes" if ok_left else "no"])
        for level in sorted(set(a["seconds"]) | set(b["seconds"])):
            sa = a["seconds"].get(level, [0.0, 0.0])
            sb = b["seconds"].get(level, [0.0, 0.0])
            if level > 3 and sa == sb:
                continue
            seconds.append([CASES.get(case, case), str(level), f(sa[0], 4), f(sb[0], 4), f(sa[1], 4), f(sb[1], 4)])
    header = ["case", "nodes × ranks", "RCR MB by level before", "RCR MB by level after", "levels 0–1 MB before",
              "levels 0–1 MB after", "MB before", "MB after", "RCR tables s before", "RCR tables s after",
              "Pss peak GB before", "Pss peak GB after", "checksum", "bits", "left out"]
    seconds_header = ["case", "level", "M2M s before", "M2M s after", "L2L s before", "L2L s after"]
    return table(header, out), table(seconds_header, seconds), left and cases > 0, same and cases > 0


def selftest():
    def run(setting, case="w1k1000", **extra):
        return dict({"setting": setting, "case": case, "nodes": 1, "per_node": 40, "checksum": "ab", "pss": 40.0,
                     "mb": {1: 151.2, 2: 178.3, 3: 27.9}, "seconds": {1: [0.5, 0.0], 2: [0.1, 0.4]},
                     "rcr_s": 1.0}, **extra)

    left = {"w1k1000": {"before": run("before"),
                        "after": run("after", mb={2: 178.3, 3: 27.9}, seconds={2: [0.1, 0.0]})}}
    text, seconds, ok_left, same = rows(left)
    assert ok_left and same, (ok_left, same)
    assert "1: 151.2, 2: 178.3, 3: 27.9" in text and "| 151.2 | 0.0 |" in text, text
    assert "| 1 | 0.5000 | 0.0000 |" in seconds, seconds
    kept = {"w1k1000": {"before": run("before"), "after": run("after")}}
    assert rows(kept)[2] is False  # level 1's tables kept
    moved = {"w1k1000": {"before": run("before"), "after": run("after", mb={2: 170.0, 3: 27.9})}}
    assert rows(moved)[2] is False  # another level's tables changed
    differ = {"w1k1000": {"before": run("before"), "after": run("after", mb={2: 178.3, 3: 27.9}, checksum="cd")}}
    assert rows(differ)[3] is False
    assert rows({"w1k1000": {"before": run("before")}})[2] is False  # no pair, no verdict
    assert levels_text({0: 0.0, 1: 0.0}) == "none"
    print("selftest: ok")


def main(argv):
    if len(argv) != 2:
        raise SystemExit(__doc__)
    if argv[1] == "selftest":
        selftest()
        return
    text, seconds, left, same = rows(read(argv[1]))
    print("## Before and after (one launch each)\n")
    print(text)
    print("\n## The translations' level calls (the slowest rank's s; levels to 3, and any later that differ)\n")
    print(seconds)
    print(f"\nleft out on levels 0–1, the rest kept: {'yes' if left else 'no'}; bits: {'same' if same else 'differ'}")


if __name__ == "__main__":
    main(sys.argv)
