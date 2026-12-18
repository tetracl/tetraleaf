#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch8-0c2a-tables.py: the tables of Helmholtz CH8.0c2a's report
(docs/helmholtz/tasks/CH8.0c2a.md) from the outputs of `tools/helmholtz/tasks/ch8-0c2a-runs.sh`.

    python3 tools/helmholtz/tasks/ch8-0c2a-tables.py <out-dir>…

Reads every `<stage>.r<ranks>.md` of each <out-dir> (one directory per pass of the A B B A order) and prints
one Markdown row per run row: directory, stage, ranks × threads, kD, the levels with the diagonal form and
their classes of 34 (table "M2L per level"), the node's signature buffer and the largest segment in MB (the
column "M2L"'s `; signatures/node <MB> MB/rank <MB>`), the build's and the evaluation's seconds, the
barriers' seconds summed over the levels with the form (table "Diagonal M2L", the slowest rank's per level),
the errors φ and ∇φ and the checksum. Then per kD: the median evaluation seconds of each stage over the
passes, and the checks: the node's signatures (`node`) and the per-rank signatures without a budget
(`free`) at the same levels give the same checksum; `ref` (1 × 40) the same where it takes the same levels.
Exits 1 if a pair that must agree differs. Python 3.9 standard library only; on
`tools/helmholtz/common.py` (CHA.10a).
"""

import re
import statistics
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

DIAGONAL = re.compile(r"diagonal (\d+)/34")
SIGNATURES = re.compile(r"signatures/node (\d+) MB/rank (\d+)")


def form_levels(path):
    """Per kD the levels with the diagonal form: "l:classes", …"""
    table = common.find_table(common.tables(path), heading="M2L per level", first="Workload")
    found = defaultdict(list)
    for row in table.rows if table else []:
        m = DIAGONAL.search(row.get("ran", ""))
        if m:
            found[row["kD"]].append(f"{row['level']}:{m.group(1)}")
    return found


def barriers(path):
    """Per kD the barriers' seconds summed over the levels with the form (0 without the column)."""
    table = common.find_table(common.tables(path), heading="Diagonal M2L", first="Workload")
    found = defaultdict(float)
    for row in table.rows if table else []:
        found[row["kD"]] += common.number(row.get("barriers s", ""), 0.0)
    return found


def main(dirs):
    runs = defaultdict(list)
    print(
        "| pass | stage | ranks × threads | kD | form levels | signatures MB node / rank | build s "
        "| evaluate s | barriers s | φ | ∇φ | checksum |"
    )
    print("| --- | --- | --- | ---: | --- | --- | ---: | ---: | ---: | ---: | ---: | --- |")
    for out in dirs:
        name = Path(out).name
        for path in sorted(Path(out).glob("*.r*.md")):
            stage = path.stem.rsplit(".r", 1)[0].rsplit("-", 1)[0]
            levels, waits = form_levels(path), barriers(path)
            for r in common.accuracy_rows(path):
                kd = r["kD"]
                form = levels.get(kd, [])
                m = SIGNATURES.search(r["M2L"])
                sig = f"{m.group(1)} / {m.group(2)}" if m else "–"
                print(
                    f"| {name} | {stage} | {r['ranks × threads']} | {kd} | {', '.join(form) or '–'} | {sig} "
                    f"| {r['build s']} | {r['evaluate s']} | {waits.get(kd, 0.0):.3f} | {r['φ']} | {r['∇φ']} "
                    f"| {r['checksum']} |"
                )
                runs[(kd, stage)].append(
                    (common.number(r["evaluate s"]), r["checksum"], tuple(form))
                )
    ok = True
    print()
    for kd in sorted({k for k, _ in runs}, key=float):
        stages = {s: v for (k, s), v in runs.items() if k == kd}
        medians = ", ".join(
            f"{s} {statistics.median(t for t, _, _ in v):.2f} s ({len(v)})" for s, v in sorted(stages.items())
        )
        notes = [f"evaluate median {medians}"]
        node = stages.get("node", [])
        for other in ("free", "ref", "rank"):
            for _, sum_o, lev_o in stages.get(other, []):
                for _, sum_n, lev_n in node:
                    if lev_o == lev_n:
                        same = sum_o == sum_n
                        ok &= same
                        notes.append(f"node = {other} at the same levels: {'agree' if same else 'DIFFER'}")
                        break
                else:
                    continue
                break
        print(f"- kD {kd}: {'; '.join(notes)}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
