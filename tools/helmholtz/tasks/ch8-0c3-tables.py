#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch8-0c3-tables.py: the tables of Helmholtz CH8.0c3's report
(docs/helmholtz/tasks/CH8.0c3.md) from the outputs of `tools/helmholtz/tasks/ch8-0c3-runs.sh`.

    python3 tools/helmholtz/tasks/ch8-0c3-tables.py <out-dir>…

Reads every `<stage>.r<ranks>.md` of each <out-dir> (one directory per pass of the A B B A order) and prints
one Markdown row per run: directory, stage, ranks × threads, kD, the RCR tables' MB per level and their sum
(table "RCR tables by level", the largest rank's: per rank under `rank`, the node's one copy under `node`),
the parts built and reused (the largest rank's), the node's bytes (the sum times the ranks under `rank`, the
sum under `node`), the build's seconds and its "RCR tables" part (table "Build", the slowest rank's), the
evaluation's seconds and the checksum. Then per kD: the median "RCR tables" and evaluation seconds of each
stage over the passes with their spread (max − min), per node over per rank, and the check that every run of
a kD at the same levels gives the same checksum (at kD = 1000 `rank` runs levels 2–3 on RCR, CH8.0c2a, and is
left out; `rankmax` holds node's levels). Exits 1 if they differ.
Python 3.9 standard library only; on `tools/helmholtz/common.py` (CHA.10a).
"""

import statistics
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402


def rcr_levels(path):
    """Per kD the table "RCR tables by level"'s rows: (level, MB, built, reused)."""
    table = common.find_table(common.tables(path), heading="RCR tables by level", first="Workload")
    found = defaultdict(list)
    for row in table.rows if table else []:
        found[row["kD"]].append(
            (
                int(row["level"]),
                common.number(row["MB"], 0.0),
                int(row["built"]),
                int(row["reused"]),
            )
        )
    return found


def build_parts(path):
    """Per kD the build's "RCR tables" seconds (table "Build")."""
    return {r["kD"]: common.number(r.get("RCR tables s")) for r in common.build_rows(path)}


def spread(values):
    return max(values) - min(values) if values else 0.0


def main(dirs):
    runs = defaultdict(list)
    print(
        "| pass | stage | ranks × threads | kD | RCR MB by level | MB (largest rank) | parts built + reused "
        "| GB per node | build s | RCR tables s | evaluate s | checksum |"
    )
    print("| --- | --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |")
    for out in dirs:
        name = Path(out).name
        for path in sorted(Path(out).glob("*.r*.md")):
            stage = path.stem.rsplit(".r", 1)[0].rsplit("-", 1)[0]
            levels, parts = rcr_levels(path), build_parts(path)
            for r in common.accuracy_rows(path):
                kd = r["kD"]
                rows = levels.get(kd, [])
                total = sum(mb for _, mb, _, _ in rows)
                built = sum(b for _, _, b, _ in rows)
                reused = sum(u for _, _, _, u in rows)
                ranks = int(r["ranks × threads"].split("×")[0])
                per_node = total * (ranks if stage.startswith(("rank", "rotrank")) else 1) / 1e3
                by_level = ", ".join(f"{lvl}:{mb:.1f}" for lvl, mb, _, _ in rows if mb > 0)
                print(
                    f"| {name} | {stage} | {r['ranks × threads']} | {kd} | {by_level or '–'} | {total:.1f} "
                    f"| {built} + {reused} | {per_node:.2f} | {r['build s']} | {parts.get(kd)} "
                    f"| {r['evaluate s']} | {r['checksum']} |"
                )
                runs[(kd, stage)].append(
                    (parts.get(kd), common.number(r["evaluate s"]), r["checksum"])
                )
    ok = True
    print()
    for kd in sorted({k for k, _ in runs}, key=float):
        stages = {s: v for (k, s), v in runs.items() if k == kd}
        notes = []
        medians = {}
        for s, v in sorted(stages.items()):
            rcr = [t for t, _, _ in v if t is not None]
            evaluate = [e for _, e, _ in v if e is not None]
            if not rcr or not evaluate:
                notes.append(f"{s}: no times (a failed launch?)")
                ok = False
                continue
            medians[s] = (statistics.median(rcr), statistics.median(evaluate))
            notes.append(
                f"{s} RCR tables {medians[s][0]:.3f} s (spread {spread(rcr):.3f}), evaluate "
                f"{medians[s][1]:.2f} s (spread {spread(evaluate):.2f}) ({len(v)})"
            )
        for rank, node in (("rank", "node"), ("rotrank", "rotnode")):
            if rank in medians and node in medians and medians[rank][1] > 0:
                notes.append(
                    f"{node} ÷ {rank}: RCR tables {medians[node][0] / max(medians[rank][0], 1e-9):.2f}×, "
                    f"evaluate {medians[node][1] / medians[rank][1]:.3f}×"
                )
        # Every stage at the same levels gives one checksum: `rank` at kD = 1000 runs levels 2–3 on RCR
        # (the signature budget per rank, CH8.0c2a), so it is set apart; `rankmax` holds the levels.
        same_levels = {s: v for s, v in stages.items() if not (kd == "1000" and s == "rank")}
        sums = {c for v in same_levels.values() for _, _, c in v}
        same = len(sums) == 1
        ok &= same
        notes.append(
            f"checksums at the same levels ({', '.join(sorted(same_levels))}) "
            f"{'agree' if same else 'DIFFER'}"
        )
        print(f"- kD {kd}: {'; '.join(notes)}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
