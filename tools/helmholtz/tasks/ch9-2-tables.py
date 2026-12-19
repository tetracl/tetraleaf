#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch9-2-tables.py: the tables of Helmholtz CH9.2's report
(tetraleaf-validate/results/helmholtz-ch9-2.md) from the outputs of `ch9-2-runs.sh`.

    python3 tools/helmholtz/tasks/ch9-2-tables.py levels <out-dir>

`levels`: per binary and vector count (the launches `<binary>-<m>-<round>.md`), the medians over the rounds of the
evaluation, the RCR levels' M2L, M2M + L2L over the levels and P2P (seconds, `compare`'s "Levels", each the slowest
rank's), the launches' evaluations and their checksums (one per binary and m, or the cell says "differ").
"""
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402


def levels(out):
    groups = {}
    for path in sorted(Path(out).glob("*-*-*.md")):
        binary, m, _ = path.stem.rsplit("-", 2)
        rows = [r for r in common.compare_rows(path) if r.code.startswith("ours")]
        if not rows:
            continue
        lv = common.compare_levels(path)
        groups.setdefault((binary, int(m)), []).append((rows[0], lv))
    rcr = sorted({x.level for runs in groups.values() for _, lv in runs for x in lv if x.m2l == "RCR"})
    head = ["binary", "vectors", "evaluation"] + [f"RCR level {l}" for l in rcr] + ["M2M + L2L", "P2P", "launches", "checksum"]
    print("| " + " | ".join(head) + " |")
    print("| --- | ---: | ---: |" + " ---: |" * (len(rcr) + 2) + " --- | --- |")
    for (binary, m), runs in sorted(groups.items(), key=lambda kv: (-kv[0][1], kv[0][0] != "main")):
        med = lambda f: statistics.median(f(r, lv) for r, lv in runs)
        cells = [binary, str(m), f"{med(lambda r, lv: r.run):.2f}"]
        for level in rcr:
            cells.append(f"{med(lambda r, lv: sum(x.seconds['M2L'] for x in lv if x.level == level)):.3f}")
        cells.append(f"{med(lambda r, lv: sum(x.seconds['M2M'] + x.seconds['L2L'] for x in lv)):.3f}")
        cells.append(f"{med(lambda r, lv: sum(x.seconds['P2P'] for x in lv)):.3f}")
        cells.append(", ".join(f"{r.run:.2f}" for r, _ in runs))
        checksums = {r.checksum for r, _ in runs}
        cells.append(checksums.pop() if len(checksums) == 1 else "differ")
        print("| " + " | ".join(cells) + " |")


if __name__ == "__main__":
    if len(sys.argv) != 3 or sys.argv[1] != "levels":
        sys.exit(__doc__)
    levels(sys.argv[2])
