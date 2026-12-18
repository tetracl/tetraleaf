#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch8-0d-tables.py: the tables of Helmholtz CH8.0d's report
(docs/helmholtz/tasks/CH8.0d.md) from the outputs of `tools/helmholtz/tasks/ch8-0d-runs.sh`.

    python3 tools/helmholtz/tasks/ch8-0d-tables.py <out-dir>…

Reads every `<stage>.r<ranks>t<threads>.md` (timed) and `….mem.md` (memory) of each <out-dir> (one directory per
pass of the A B B A order, the memory launches in any of them) and prints:

1. "Memory": one row per memory launch: stage, ranks × threads, kD, tables, the node's Pss before, its peak and end
   growths (table "Node memory": the node's ranks' proportional set sizes summed, shared pages once), the ranks'
   summed VmHWM (a shared page once per rank that read it), the node's used memory's peak growth (meminfo), the samples, the shared mappings,
   the M2L cell, φ, ∇φ and the checksum; then per (layout, kD) of a rank/node pair the node's peak growth over the
   rank's.
2. "Time": per (layout, stage, kD) the median "evaluate s" and "build s" (table "Build") over the passes with their spread
   (max − min), the launches, and the checksums.
3. "Reading" (the plan's, set before the runs): at the layout with the most ranks and one thread, for each kD
   and pair (rank, node; batrank, batnode), whether node's median evaluation is slower than rank's by more than
   the larger of the two spreads (at the same levels: equal checksums), and whether the node's peak growth is
   above the rank's on any memory pair (sigrank, the signatures per rank under node, is printed beside node and
   does not enter the reading); where the checksums differ the levels differ, and node's errors are
   checked within ε = 10⁻⁶ instead.
Python 3.9 standard library only; on `tools/helmholtz/common.py` (CHA.10a).
"""

import re
import statistics
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

_NAME = re.compile(r"^(?P<stage>[a-z0-9]+-[0-9]+)\.r(?P<ranks>[0-9]+)t(?P<threads>[0-9]+)(?P<mem>\.mem)?$")
EPS = 1e-6
PAIRS = (("rank", "node"), ("batrank", "batnode"), ("denrank", "dennode"), ("w3rank", "w3node"), ("w2rank", "w2node"), ("sigrank", "node"))


def launches(dirs):
    """Every launch: (pass, stage, kind, kd, ranks, threads, memory, path)."""
    found = []
    for out in dirs:
        for path in sorted(Path(out).glob("*.md")):
            m = _NAME.match(path.name[: -len(".md")])
            if not m:
                continue
            kind, kd = m["stage"].rsplit("-", 1)
            found.append(
                (Path(out).name, m["stage"], kind, kd, int(m["ranks"]), int(m["threads"]), bool(m["mem"]), path)
            )
    return found


def run_row(path):
    """The launch's one run row (first table) and "Node memory" row, or (None, None)."""
    rows = common.accuracy_rows(path)
    table = common.find_table(common.tables(path), heading="Node memory", first="Workload")
    memory = table.rows[0] if table and table.rows else None
    return (rows[0] if rows else None), memory


def gb(text):
    return common.number(text)


def spread(values):
    return max(values) - min(values) if values else 0.0


def m2l_short(cell, width=60):
    return cell if len(cell) <= width else cell[: width - 1] + "…"


def main(dirs):
    every = launches(dirs)
    ok = True
    # 1. Memory.
    print("## Memory")
    print()
    print(
        "| stage | ranks × threads | kD | tables | Pss before GB | peak growth GB | end growth GB | Σ VmHWM GB "
        "| used peak growth GB | samples | shared | M2L | φ | ∇φ | checksum |"
    )
    print("| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- | ---: | ---: | --- |")
    peaks = {}
    for _, stage, kind, kd, ranks, threads, memory, path in every:
        if not memory:
            continue
        row, m = run_row(path)
        if row is None or m is None:
            print(f"| {stage} | {ranks} × {threads} | {kd} | – | failed or no sampler ({path.name}) |")
            ok = False
            continue
        peaks[(ranks, threads, kind, kd)] = (gb(m["peak growth GB"]), row["checksum"], row)
        print(
            f"| {stage} | {ranks} × {threads} | {kd} | {m['tables']} | {m['Pss before GB']} | {m['peak growth GB']} "
            f"| {m['end growth GB']} | {m['Σ VmHWM GB']} | {m['used peak growth GB']} | {m['samples']} "
            f"| {m['shared']} | {m2l_short(row['M2L'])} | {row['φ']} | {row['∇φ']} | {row['checksum']} |"
        )
    print()
    for (ranks, threads, kind, kd), (peak, checksum, _) in sorted(peaks.items()):
        for rank, node in PAIRS:
            if kind != rank or (ranks, threads, node, kd) not in peaks:
                continue
            npeak, nsum, _ = peaks[(ranks, threads, node, kd)]
            levels = "same levels" if nsum == checksum else "other levels"
            print(
                f"- {ranks} × {threads}, kD {kd}: {node} {npeak:.3f} GB against {rank} {peak:.3f} GB peak growth "
                f"({npeak / peak if peak else float('nan'):.3f}×; {levels})"
            )
    # 2. Time.
    print()
    print("## Time")
    print()
    print(
        "| stage | ranks × threads | kD | evaluate s (median) | spread | build s (median) | spread | launches "
        "| checksums |"
    )
    print("| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |")
    timed = defaultdict(list)
    for _, stage, kind, kd, ranks, threads, memory, path in every:
        if memory:
            continue
        row, _ = run_row(path)
        if row is None:
            print(f"| {stage} | {ranks} × {threads} | {kd} | failed ({path}) |")
            ok = False
            continue
        # The table "Build"'s seconds (three decimals; the run table prints two).
        build = common.build_rows(path)[0]
        timed[(ranks, threads, kind, kd)].append(
            (common.number(build["evaluate s"]), common.number(build["build s"]), row["checksum"], row)
        )
    medians = {}
    for key in sorted(timed, key=lambda k: (k[3].zfill(5), -k[0], k[2])):
        ranks, threads, kind, kd = key
        runs = timed[key]
        evaluate = [e for e, _, _, _ in runs]
        build = [b for _, b, _, _ in runs]
        sums = sorted({c for _, _, c, _ in runs})
        medians[key] = (statistics.median(evaluate), spread(evaluate), sums, runs[0][3])
        print(
            f"| {kind}-{kd} | {ranks} × {threads} | {kd} | {statistics.median(evaluate):.3f} | {spread(evaluate):.3f} "
            f"| {statistics.median(build):.3f} | {spread(build):.3f} | {len(runs)} | {', '.join(sums)} |"
        )
        if len(sums) > 1:
            print(f"<!-- {kind}-{kd} at {ranks} × {threads}: the checksums differ across passes -->")
            ok = False
    # 3. Reading.
    print()
    print("## Reading")
    print()
    single = [k for k in medians if k[1] == 1] + [k for k in peaks if k[1] == 1]
    if not single:
        print("- no launch at one thread per rank")
        return 1
    most = max(k[0] for k in single)
    adopt = True
    for (ranks, threads, kind, kd), (median, sp, sums, row) in sorted(medians.items()):
        if (ranks, threads) != (most, 1):
            continue
        for rank, node in PAIRS:
            if kind != rank or (ranks, 1, node, kd) not in medians:
                continue
            nmedian, nsp, nsums, nrow = medians[(ranks, 1, node, kd)]
            bound = max(sp, nsp)
            counts = rank != "sigrank"
            if nsums == sums:
                slower = nmedian - median > bound
                adopt &= not (slower and counts)
                verdict = "SLOWER beyond the spread" if slower else "not slower beyond the spread"
                print(
                    f"- {most} × 1, kD {kd}, {node} against {rank} (same levels): {nmedian:.3f} against "
                    f"{median:.3f} s, spread {bound:.3f}: {verdict}"
                )
            else:
                phi, grad = common.number(nrow["φ"]), common.number(nrow["∇φ"])
                within = phi <= EPS and grad <= EPS
                adopt &= within or not counts
                print(
                    f"- {most} × 1, kD {kd}, {node} against {rank} (other levels): {nmedian:.3f} against "
                    f"{median:.3f} s; {node}'s φ {phi:.2e}, ∇φ {grad:.2e}: "
                    f"{'within' if within else 'NOT within'} ε"
                )
    for (ranks, threads, kind, kd), (peak, _, _) in sorted(peaks.items()):
        for rank, node in PAIRS:
            if kind == rank and (ranks, threads, node, kd) in peaks and rank != "sigrank":
                npeak = peaks[(ranks, threads, node, kd)][0]
                if npeak > peak:
                    adopt = False
                    print(f"- memory {ranks} × {threads}, kD {kd}: {node}'s peak growth above {rank}'s")
    print(f"- the plan's reading: {'adopt `PerNode`' if adopt else 'keep `PerRank`'} at {most} × 1")
    return 0 if ok else 1


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    sys.exit(main(sys.argv[1:]))
