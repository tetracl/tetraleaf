#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch8-0c2b-tables.py: the tables of Helmholtz CH8.0c2b's report
(docs/helmholtz/tasks/CH8.0c2b.md) from the outputs of `tools/helmholtz/tasks/ch8-0c2b-runs.sh`.

    python3 tools/helmholtz/tasks/ch8-0c2b-tables.py <out-dir>…

Reads every `<stage>.r<ranks>.md` of each <out-dir> (one directory per pass of the A B B A order) and prints
one Markdown row per run: directory, stage, ranks × threads, kD, the levels with the diagonal form and their
classes of 34 (table "M2L per level"), the diagonal tables' MB (the column "M2L"'s `diagonal tables <MB> MB`),
the build's seconds, its "diagonal tables" part and its "operator" part (table "Build", each the slowest
rank's), the evaluation's seconds and the checksum. Then per kD: the median "diagonal tables" and build
seconds of each stage over the passes, the leader's over the node's, and the checks: every run of a kD at the
same levels gives the same checksum (the fills, and 1 × 40). Exits 1 if a pair that must agree differs.
Python 3.9 standard library only; on `tools/helmholtz/common.py` (CHA.10a).
"""

import re
import statistics
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

DIAGONAL = re.compile(r"diagonal (\d+)/34")
TABLES_MB = re.compile(r"diagonal tables (\d+) MB")


def form_levels(path):
    """Per kD the levels with the diagonal form: "l:classes", …"""
    table = common.find_table(common.tables(path), heading="M2L per level", first="Workload")
    found = defaultdict(list)
    for row in table.rows if table else []:
        m = DIAGONAL.search(row.get("ran", ""))
        if m:
            found[row["kD"]].append(f"{row['level']}:{m.group(1)}")
    return found


def build_parts(path):
    """Per kD the build's "diagonal tables" and "operator" seconds (table "Build")."""
    return {
        r["kD"]: (common.number(r.get("diagonal tables s")), common.number(r.get("operator s")))
        for r in common.build_rows(path)
    }


def main(dirs):
    runs = defaultdict(list)
    print(
        "| pass | stage | ranks × threads | kD | form levels | diagonal tables MB | build s "
        "| diagonal tables s | operator s | evaluate s | checksum |"
    )
    print("| --- | --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | --- |")
    for out in dirs:
        name = Path(out).name
        for path in sorted(Path(out).glob("*.r*.md")):
            stage = path.stem.rsplit(".r", 1)[0].rsplit("-", 1)[0]
            levels, parts = form_levels(path), build_parts(path)
            for r in common.accuracy_rows(path):
                kd = r["kD"]
                form = levels.get(kd, [])
                m = TABLES_MB.search(r["M2L"])
                diagonal, operator = parts.get(kd, (None, None))
                print(
                    f"| {name} | {stage} | {r['ranks × threads']} | {kd} | {', '.join(form) or '–'} "
                    f"| {m.group(1) if m else '–'} | {r['build s']} | {diagonal} | {operator} "
                    f"| {r['evaluate s']} | {r['checksum']} |"
                )
                runs[(kd, stage)].append(
                    (diagonal, common.number(r["build s"]), r["checksum"], tuple(form))
                )
    ok = True
    print()
    for kd in sorted({k for k, _ in runs}, key=float):
        stages = {s: v for (k, s), v in runs.items() if k == kd}
        median = {s: statistics.median(d for d, _, _, _ in v) for s, v in stages.items()}
        notes = [
            ", ".join(
                f"{s} diagonal tables {median[s]:.3f} s, build "
                f"{statistics.median(b for _, b, _, _ in v):.2f} s ({len(v)})"
                for s, v in sorted(stages.items())
            )
        ]
        if "leader" in median and "node" in median and median["node"] > 0:
            notes.append(f"leader ÷ node {median['leader'] / median['node']:.1f}×")
        by_levels = defaultdict(set)
        for v in stages.values():
            for _, _, checksum, form in v:
                by_levels[form].add(checksum)
        for form, sums in by_levels.items():
            same = len(sums) == 1
            ok &= same
            notes.append(f"{len(form)} form levels: checksums {'agree' if same else 'DIFFER'}")
        print(f"- kD {kd}: {'; '.join(notes)}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
