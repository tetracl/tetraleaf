#!/usr/bin/env python3
"""tools/helmholtz/tasks/group-e-tables.py: the tables of Helmholtz group E's report (CH2.3e, the pruned levels' zeros
left out of the exchanges; docs/helmholtz/tasks/group-e.md) from tools/helmholtz/tasks/group-e-runs.sh's outputs.

    python3 tools/helmholtz/tasks/group-e-tables.py <out-dir>

Reads each launch's table "Pruning" (`helmholtz_accuracy --pruning default`): the levels pruned, the evaluation (the last
of three), the checksum and the values the exchanges send per evaluation, summed over the ranks. Prints:
- "Time": per rank count and κD, old (`--exchange-zeros on`) and new: the levels pruned, the values sent, each launch's
  evaluation in run order, the median, the spread (max − min) and new / old of the medians; the verdict by the plan's rule
  (new slower than old by more than old's spread: "slower", else "pass").
- "Bits": every launch's checksum per κD over the rank counts and both sides, and whether they are all one.
"""
import statistics
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402


def prune_row(path):
    """The one row of the launch's table "Pruning", or None."""
    table = common.find_table(common.tables(path), heading="Pruning")
    if table is None or not table.rows:
        return None
    return table.rows[-1]


def main(out):
    out = Path(out)
    times = defaultdict(lambda: defaultdict(list))  # (ranks, κ) -> side -> [(i, s)]
    info = {}  # (ranks, κ, side) -> (pruned, sent)
    checksums = defaultdict(dict)  # κ -> name -> checksum
    for path in sorted(out.glob("*.md")):
        parts = path.stem.split("-")
        row = prune_row(path)
        if row is None:
            print(f"<!-- {path.name}: no table Pruning -->")
            continue
        if parts[0] == "time":
            _, ranks, kappa, i, side = parts
            times[(int(ranks), int(kappa))][side].append((int(i), float(row["evaluate s"])))
            info[(int(ranks), int(kappa), side)] = (row["pruned"], row["values sent"])
        elif parts[0] != "bits":
            continue
        kappa = int(parts[2])
        checksums[kappa][path.stem] = row["checksum"]

    print("## Time")
    print()
    print("| ranks | κD | pruned | values sent old | values sent new | old s (run order) | new s (run order) "
          "| median old | median new | spread old | new ÷ old | verdict |")
    print("| ---: | ---: | ---: | ---: | ---: | --- | --- | ---: | ---: | ---: | ---: | --- |")
    for (ranks, kappa) in sorted(times):
        sides = times[(ranks, kappa)]
        old = [s for _, s in sorted(sides["old"])]
        new = [s for _, s in sorted(sides["new"])]
        if not old or not new:
            continue
        mo, mn = statistics.median(old), statistics.median(new)
        spread = max(old) - min(old)
        verdict = "slower" if mn - mo > spread else "pass"
        pruned = info.get((ranks, kappa, "new"), ("?", "?"))[0]
        print(f"| {ranks} | {kappa} | {pruned} | {info.get((ranks, kappa, 'old'), ('?', '?'))[1]} "
              f"| {info.get((ranks, kappa, 'new'), ('?', '?'))[1]} | {', '.join(f'{s:.4f}' for s in old)} "
              f"| {', '.join(f'{s:.4f}' for s in new)} | {mo:.4f} | {mn:.4f} | {spread:.4f} | {mn / mo:.3f} "
              f"| {verdict} |")
    print()
    print("## Bits")
    print()
    print("| κD | launches | checksums | one |")
    print("| ---: | ---: | --- | --- |")
    for kappa in sorted(checksums):
        values = set(checksums[kappa].values())
        print(f"| {kappa} | {len(checksums[kappa])} | {', '.join(sorted(values))} | {'yes' if len(values) == 1 else 'NO'} |")


if __name__ == "__main__":
    main(sys.argv[1])
