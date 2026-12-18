#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch8-5-tables.py: the tables of Helmholtz CH8.5's report
(tetraleaf-validate/results/helmholtz-ch8-5.md) from `tools/helmholtz/tasks/ch8-5-runs.sh`'s outputs.

    python3 tools/helmholtz/tasks/ch8-5-tables.py <out-dir>
    python3 tools/helmholtz/tasks/ch8-5-tables.py selftest

<out-dir> holds one launch of `helmholtz_accuracy` per file, `<binary>-<case>.r<ranks>x<threads>.<launch>.md`
(ch8-5-runs.sh; binary `before`, the waves' tables on every level with waves, or `after`, only on the levels with V
pairs). The launches are read by ch8-2-tables.py's `launch` (the same harness output), with the exponential M2L's bytes
from the first table's "M2L" cell: "X MB in all" (the M2L families' tables with the waves' tables, buffer and scratch)
and "waves Y MB" (the waves buffer), each the largest rank's; their per-node figures are those times the ranks per node
(a bound: every rank at the largest).

The reading, fixed at the plan (docs/helmholtz/tasks/CH8.5.md, "Machine runs"):
  sized: the `after` row's waves buffer and the M2L bytes are at most the `before` row's (lower where a level was left
         out; which levels keep their tables is the tests' check, `check_wave_tables`, the rows here are bytes);
  bits: every `after` checksum is its `before` checksum;
  Pss: the drop in the node's peak Pss (before − after) against T, the waves' tables and scratch per node removed (the
       M2L bytes' change less the buffer's), and B, the buffer per node removed: within 0.25 GiB of T "never resident"
       (the buffer's pages were never made resident), at least T + B / 2 "resident", else "between".

Python 3.9 standard library only; imports `common.py` and ch8-2-tables.py (its launch reader and helpers).
"""

import importlib.util
import re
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
    "w1k1000e8": "W1 kD = 1000, 10⁻⁸",
    "w1k500e8": "W1 kD = 500, 10⁻⁸",
    "w3k500": "W3 (10⁶) kD = 500, 10⁻⁶",
    "w1k100e8": "W1 kD = 100, 10⁻⁸",
}
BINARIES = ("before", "after")
GIB = (1 << 30) / 1e9  # GB per GiB
SLACK = 0.25 * GIB  # the plan's 0.25 GiB, in GB
_M2L = re.compile(r"planewave (?P<levels>[0-9:i,]*) \((?P<all>[0-9.]+) MB in all; waves (?P<buffer>[0-9.]+) MB")


def m2l_bytes(cell):
    """The waves' levels, the M2L bytes in all and the waves buffer (MB) of an "M2L" cell, or Nones."""
    match = _M2L.search(cell or "")
    if not match:
        return None, None, None
    return match["levels"], float(match["all"]), float(match["buffer"])


def launch(path):
    """One output's values (ch8-2-tables.py's) with the M2L cell's bytes, or None."""
    values = ch82.launch(path)
    if values is None:
        return None
    if values["setting"] not in BINARIES:
        raise SystemExit(f"{path}: unknown binary {values['setting']!r}")
    first = common.find_table(common.tables(path), first="Workload").rows[0]
    values["waves"], values["m2l_mb"], values["buffer_mb"] = m2l_bytes(first.get("M2L"))
    return values


def read(root):
    """Every launch in <root>, by case and binary (the last launch of each)."""
    runs = defaultdict(dict)
    for path in sorted(Path(root).glob("*.md")):
        values = launch(path)
        if values is not None:
            runs[values["case"]][values["setting"]] = values
    return runs


def residency(drop, tables_gb, buffer_gb):
    """The plan's reading of a drop in the node's peak Pss (GB)."""
    if drop is None or tables_gb is None or buffer_gb is None:
        return "–"
    if abs(drop - tables_gb) <= SLACK:
        return "never resident"
    if drop >= tables_gb + buffer_gb / 2:
        return "resident"
    return "between"


def rows(runs):
    """The table's rows and the verdicts (sized, bits) over every case with both binaries."""
    out, sized, same, cases = [], True, True, 0
    for case in sorted(runs, key=lambda c: list(CASES).index(c) if c in CASES else len(CASES)):
        pair = runs[case]
        if not all(b in pair for b in BINARIES):
            continue
        cases += 1
        a, b = pair["before"], pair["after"]
        per_node = a["per_node"]
        ok_bits = a["checksum"] == b["checksum"]
        same = same and ok_bits
        measured = None not in (a["m2l_mb"], b["m2l_mb"], a["buffer_mb"], b["buffer_mb"])
        # No level with waves in either run (the M2L cell names none): nothing to size, no verdict.
        no_waves = a["m2l_mb"] is None and b["m2l_mb"] is None
        ok_size = measured and b["m2l_mb"] <= a["m2l_mb"] and b["buffer_mb"] <= a["buffer_mb"]
        sized = sized and (ok_size or no_waves)
        buffer_gb = (a["buffer_mb"] - b["buffer_mb"]) * per_node / 1e3 if measured else None
        tables_gb = ((a["m2l_mb"] - a["buffer_mb"]) - (b["m2l_mb"] - b["buffer_mb"])) * per_node / 1e3 \
            if measured else None
        drop = a["pss"] - b["pss"] if None not in (a["pss"], b["pss"]) else None
        out.append([CASES.get(case, case), f"{a['nodes']} × {per_node}", a["waves"] or "–", b["waves"] or "–",
                    f(a["m2l_mb"], 1), f(b["m2l_mb"], 1), f(a["buffer_mb"], 1), f(b["buffer_mb"], 1),
                    f(tables_gb, 3), f(buffer_gb, 3), f(a["pss"]), f(b["pss"]), f(drop),
                    residency(drop, tables_gb, buffer_gb), a["checksum"], "same" if ok_bits else "differ",
                    "no waves" if no_waves else "yes" if ok_size else "no"])
    header = ["case", "nodes × ranks", "waves before", "waves after", "M2L MB rank before", "M2L MB rank after",
              "buffer MB rank before", "buffer MB rank after", "tables removed GB node (T)",
              "buffer removed GB node (B)", "Pss peak GB before", "Pss peak GB after", "drop GB", "the buffer's pages",
              "checksum", "bits", "sized"]
    return table(header, out), sized and cases > 0, same and cases > 0


def selftest():
    assert m2l_bytes("auto ≤ 10, pw ≥ 11: rotation; planewave 2:i3,3:i3 (83 MB in all; waves 49 MB, 2 chunks in 2 "
                     "calls, 888 waves); diagonal none") == ("2:i3,3:i3", 83.0, 49.0)
    assert m2l_bytes("rotation") == (None, None, None)
    assert residency(0.1, 0.0, 8.0) == "never resident"
    assert residency(0.5, 0.3, 8.0) == "never resident"
    assert residency(4.5, 0.3, 8.0) == "resident"
    assert residency(2.0, 0.3, 8.0) == "between"
    assert residency(None, 0.3, 8.0) == "–"
    assert residency(-0.1, 0.3, 8.0) == "between"  # below T beyond the slack: not the reading's

    def run(setting, case="w1k1000e8", **extra):
        return dict({"setting": setting, "case": case, "nodes": 1, "per_node": 40, "checksum": "ab",
                     "pss": 40.0, "m2l_mb": 300.0, "buffer_mb": 205.0, "waves": "7:i3"}, **extra)

    left = {"w1k1000e8": {"before": run("before"), "after": run("after", m2l_mb=10.0, buffer_mb=0.0, pss=36.0)}}
    _, sized, same = rows(left)
    assert sized and same
    grown = {"w1k1000e8": {"before": run("before"), "after": run("after", buffer_mb=210.0)}}
    assert rows(grown)[1] is False
    differ = {"w1k1000e8": {"before": run("before"), "after": run("after", checksum="cd")}}
    assert rows(differ)[2] is False
    assert rows({"w1k1000e8": {"before": run("before")}})[1] is False  # no pair, no verdict
    none = dict(m2l_mb=None, buffer_mb=None, waves=None)
    no_waves = {"w3k500": {"before": run("before", "w3k500", **none), "after": run("after", "w3k500", **none)}}
    assert rows(dict(left, **no_waves))[1] is True  # a case without waves neither passes nor fails it
    half = {"w3k500": {"before": run("before", "w3k500"), "after": run("after", "w3k500", **none)}}
    assert rows(half)[1] is False  # waves in one run only
    print("selftest: ok")


def main(argv):
    if len(argv) != 2:
        raise SystemExit(__doc__)
    if argv[1] == "selftest":
        selftest()
        return
    text, sized, same = rows(read(argv[1]))
    print("## Before and after (one launch each, untimed)\n")
    print(text)
    print(f"\nsized only where V pairs: {'yes' if sized else 'no'}; bits: {'same' if same else 'differ'}")


if __name__ == "__main__":
    main(sys.argv)
