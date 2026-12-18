#!/usr/bin/env python3
"""tools/helmholtz/tasks/cha-7e2-tables.py: the tables of Helmholtz CHA.7e2's report
(tetraleaf-validate/results/helmholtz-cha-7e2.md) from `tools/helmholtz/tasks/cha-7e2-runs.sh`'s outputs.

    python3 tools/helmholtz/tasks/cha-7e2-tables.py <out-dir>…

1. "Launches": one row per output (<stage>.r<ranks>.<n>.md) of every directory: the cost class
   (`common.cost_class`), ranks × threads, the cut (off, on, recut; "Work model"'s last cell), the busiest
   rank's measured compute net of the diagonal form's barriers and its max over mean ("Work model": `net max
   s`, `net max / mean`), the busiest rank's modelled compute ("Work model per rank": the largest `modelled
   s`) and the model's max over mean, the evaluation, the build and its part "cut" ("Build"), the checksum;
2. "Off against on": per directory, class and ranks with both, the medians over the launches of the cut off
   and of the cut on, and on over off for the busiest rank's measured compute, its modelled compute and the
   evaluation; the reading of the plan (the default proposed where the measured compute falls by at least
   2 % and the evaluation rises by no more than the larger launch-to-launch spread of the two settings);
3. "Checksums": per checksum the outputs that gave it.

Python 3.9 standard library only; imports `common.py`.
"""

import re
import statistics
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

_NAME = re.compile(r"^(?P<stage>[a-z0-9]+-\d+)\.r(?P<ranks>\d+)\.(?P<n>\d+)\.md$")


def launch(path):
    """The values of one output, or None where it holds no "Work model" row."""
    found = common.tables(path)
    model = common.find_table(found, heading="Work model")
    per_rank = common.find_table(found, heading="Work model per rank")
    build = common.find_table(found, heading="Build")
    if not (model and model.rows and per_rank and build and build.rows):
        return None
    m, b = model.rows[0], build.rows[0]
    name = _NAME.match(Path(path).name)
    return {
        "stage": name["stage"] if name else Path(path).stem,
        "n": int(name["n"]) if name else 1,
        "class": common.cost_class(path),
        "ranks": m["ranks × threads"],
        "cut": m.get("cut", "off"),
        "net": common.number(m["net max s"]),
        "net_imbalance": common.number(m["net max / mean"]),
        "modelled": max(common.number(r["modelled s"]) for r in per_rank.rows),
        "model_imbalance": common.number(m["modelled max / mean, model"]),
        "evaluate": common.number(m["evaluate s"]),
        "build": common.number(b["build s"]),
        "cut_s": common.number(b.get("cut s"), 0.0),
        "checksum": m["checksum"],
    }


def spread(values):
    """The largest over the smallest, minus 1."""
    return max(values) / min(values) - 1.0 if values else 0.0


def main(dirs):
    rows = []
    for d in dirs:
        for path in sorted(Path(d).glob("*.r*.md")):
            got = launch(path)
            if got:
                got["dir"] = Path(d).name
                rows.append(got)
    print("### Launches\n")
    print("| directory | stage | launch | class | ranks × threads | cut | busiest net s | net max / mean "
          "| busiest modelled s | modelled max / mean | evaluate s | build s | cut s | checksum |")
    print("| --- | --- | ---: | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |")
    for r in rows:
        print(f"| {r['dir']} | {r['stage']} | {r['n']} | {r['class']} | {r['ranks']} | {r['cut']} "
              f"| {r['net']:.4f} | {r['net_imbalance']:.4f} | {r['modelled']:.4f} | {r['model_imbalance']:.4f} "
              f"| {r['evaluate']:.4f} | {r['build']:.3f} | {r['cut_s']:.3f} | {r['checksum']} |")
    print()
    print("### Off against on\n")
    print("| directory | class | ranks × threads | launches off, on | cut on | busiest net s off | on | on / off "
          "| busiest modelled s off | on | on / off | evaluate s off | on | on / off | spread off, on | reading |")
    print("| --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- |")
    groups = defaultdict(lambda: {"off": [], "on": []})
    for r in rows:
        if r["stage"].startswith("inv"):
            continue
        side = "off" if r["cut"] == "off" else "on"
        groups[(r["dir"], r["class"], r["ranks"])][side].append(r)
    for (d, cls, ranks), g in sorted(groups.items()):
        off, on = g["off"], g["on"]
        if not (off and on):
            continue

        def med(side, key):
            return statistics.median(x[key] for x in side)

        net = (med(off, "net"), med(on, "net"))
        modelled = (med(off, "modelled"), med(on, "modelled"))
        evaluate = (med(off, "evaluate"), med(on, "evaluate"))
        spreads = (spread([x["evaluate"] for x in off]), spread([x["evaluate"] for x in on]))
        cuts = ", ".join(sorted({x["cut"] for x in on}))
        gain = net[1] <= 0.98 * net[0]
        held = evaluate[1] <= evaluate[0] * (1.0 + max(spreads))
        reading = "on" if gain and held else "off"
        print(f"| {d} | {cls} | {ranks} | {len(off)}, {len(on)} | {cuts} | {net[0]:.4f} | {net[1]:.4f} "
              f"| {net[1] / net[0]:.4f} | {modelled[0]:.4f} | {modelled[1]:.4f} | {modelled[1] / modelled[0]:.4f} "
              f"| {evaluate[0]:.4f} | {evaluate[1]:.4f} | {evaluate[1] / evaluate[0]:.4f} "
              f"| {100 * spreads[0]:.1f} %, {100 * spreads[1]:.1f} % | {reading} |")
    print()
    print("### Checksums\n")
    print("| checksum | outputs |")
    print("| --- | --- |")
    by = defaultdict(list)
    for r in rows:
        by[r["checksum"]].append(f"{r['dir']}/{r['stage']}.{r['ranks'].replace(' ', '')}.{r['n']} ({r['cut']})")
    for checksum, names in by.items():
        print(f"| {checksum} | {', '.join(names)} |")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    main(sys.argv[1:])
