#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch8-1a-tables.py: the tables of Helmholtz CH8.1a's report
(tetraleaf-validate/results/helmholtz-ch8-1a.md) from `tools/helmholtz/tasks/ch8-1a-runs.sh`'s outputs.

    python3 tools/helmholtz/tasks/ch8-1a-tables.py <out-dir>…

Each <out-dir> is one machine and job (its name labels the rows). From `helmholtz_accuracy --top`'s tables
"Top and stores per rank and node" and "Top and stores per level" (MiB of f64 values):

1. "Per rank and node": one row per output (<stage>.r<ranks>.md): the stage, ranks, nodes, ranks per node, the
   cut, the replicated top's boxes, its all-gather buffer per rank (Σ over the levels of "top MiB", the same on
   every rank), the top (buffer and written slots) per rank and per node, the stores per rank and per node, the
   top over the stores per node, the node's peak Pss and the top over it, whether the top binds (the plan's
   reading), the checksum;
2. "Per level": per output the levels with a replicated top or the diagonal form: values per box, the top's
   boxes and MiB, the largest rank's stores (multipoles + locals) and received multipoles, the largest node's
   stores, on the form's levels a signature over a multipole and the received boxes as signatures, and the
   largest rank's locals of its ghost boxes;
3. "The reading" (docs/helmholtz/tasks/CH8.1a.md, "Machine runs", stated before the runs): the top binds where
   its bytes on a node exceed 10 % of the node's peak Pss or the node's stores; the cap proposed is the largest
   all-gather buffer per rank among the launches where it does not bind, rounded down to a power of two MiB,
   where some launch binds, and else the smallest power of two MiB at or above the largest buffer measured; the
   exchange of the high-frequency levels stays multipoles unless a signature's values are below a multipole's
   on some level with the form; per launch the held stores against the top, and the locals of the ghost boxes
   (held by the local store, never written; Σ over the levels of the largest rank's);
4. "Checksums": per checksum the outputs that gave it (the cut and the rank count change no bit).

Python 3.9 standard library only; imports `common.py`.
"""

import math
import re
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

_NAME = re.compile(r"^(?P<stage>[a-z0-9]+-\d+)\.r(?P<ranks>\d+)\.md$")
BINDS_PSS = 0.10


def launch(path, label):
    """The values of one output, or None where it holds no `--top` table."""
    found = common.tables(path)
    per_rank = common.find_table(found, heading="Top and stores per rank and node")
    per_level = common.find_table(found, heading="Top and stores per level")
    if not (per_rank and per_rank.rows and per_level):
        return None
    r = per_rank.rows[0]
    name = _NAME.match(Path(path).name)
    levels = []
    for row in per_level.rows:
        levels.append(
            {
                "level": int(row["level"]),
                "values": int(row["values per box"]),
                "held": int(row["held max"]),
                "top_boxes": int(row["top boxes"]),
                "top": common.number(row["top MiB"]),
                "written": common.number(row["top written MiB max"]),
                "stores": common.number(row["multipoles MiB max"])
                + common.number(row["locals MiB max"]),
                "stores_node": common.number(row["stores MiB node max"]),
                "received": common.number(row["received MiB max"]),
                "ratio": common.number(row["signature / multipole"]),
                "signatures": common.number(row["as signatures MiB max"]),
                "ghost_locals": common.number(row.get("ghost locals MiB max"), 0.0),
            }
        )
    pss = common.number(r["Pss peak GB"])
    top_node = common.number(r["top MiB node max"])
    stores_node = common.number(r["stores MiB node max"])
    binds = top_node > stores_node or (pss is not None and top_node * 2**20 > BINDS_PSS * pss * 1e9)
    return {
        "label": label,
        "stage": name["stage"] if name else Path(path).stem,
        "workload": r["Workload"],
        "kd": r["kD"],
        "ranks": r["ranks × threads"],
        "nodes": int(r["nodes"]),
        "per_node": int(r["ranks per node"]),
        "cut": r["cut"],
        "top_boxes": int(r["top boxes"]),
        "buffer": sum(level["top"] for level in levels),
        "top_rank": common.number(r["top MiB rank max"]),
        "top_node": top_node,
        "stores_rank": common.number(r["stores MiB rank max"]),
        "stores_node": stores_node,
        "pss": pss,
        "binds": binds,
        "levels": levels,
        "checksum": r["checksum"],
    }


def mib(value):
    return "–" if value is None else f"{value:.1f}"


def main(directories):
    launches = []
    for directory in directories:
        label = Path(directory).name
        for path in sorted(Path(directory).glob("*.md")):
            values = launch(path, label)
            if values:
                launches.append(values)

    print("## Per rank and node")
    print()
    print(
        "| out-dir | stage | ranks × threads | nodes | ranks per node | cut | top boxes | buffer MiB per rank "
        "| top MiB rank | top MiB node | stores MiB rank | stores MiB node | top / stores, node | Pss peak GB "
        "| top / Pss | top binds | checksum |"
    )
    print("| --- | --- | --- | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- |")
    for x in launches:
        share = "–" if x["pss"] is None else f"{x['top_node'] * 2**20 / (x['pss'] * 1e9):.4f}"
        print(
            f"| {x['label']} | {x['stage']} | {x['ranks']} | {x['nodes']} | {x['per_node']} | {x['cut']} "
            f"| {x['top_boxes']} | {mib(x['buffer'])} | {mib(x['top_rank'])} | {mib(x['top_node'])} "
            f"| {mib(x['stores_rank'])} | {mib(x['stores_node'])} "
            f"| {x['top_node'] / max(x['stores_node'], 1e-9):.3f} | {mib(x['pss'])} | {share} "
            f"| {'yes' if x['binds'] else 'no'} | {x['checksum']} |"
        )

    print()
    print("## Per level")
    print()
    print(
        "| out-dir | stage | ranks × threads | cut | level | values per box | held max | top boxes | top MiB "
        "| stores MiB rank | stores MiB node | received MiB rank | signature / multipole | as signatures MiB "
        "| ghost locals MiB rank |"
    )
    print("| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for x in launches:
        for level in x["levels"]:
            if level["top_boxes"] == 0 and level["ratio"] is None:
                continue
            ratio = "–" if level["ratio"] is None else f"{level['ratio']:.2f}"
            print(
                f"| {x['label']} | {x['stage']} | {x['ranks']} | {x['cut']} | {level['level']} "
                f"| {level['values']} | {level['held']} | {level['top_boxes']} | {mib(level['top'])} "
                f"| {mib(level['stores'])} | {mib(level['stores_node'])} | {mib(level['received'])} "
                f"| {ratio} | {mib(level['signatures'])} | {mib(level['ghost_locals'])} |"
            )

    print()
    print("## The reading")
    print()
    binding = [x for x in launches if x["binds"]]
    free = [x["buffer"] for x in launches if not x["binds"]]
    largest = max((x["buffer"] for x in launches), default=0.0)
    if binding:
        below = max(free, default=0.0)
        cap = 2 ** math.floor(math.log2(below)) if below >= 1 else None
        print(
            f"- The top binds on {len(binding)} of {len(launches)} launches "
            f"({', '.join(x['label'] + ' ' + x['stage'] + ' ' + x['ranks'] for x in binding)}); "
            f"the largest buffer per rank where it does not: {below:.1f} MiB; the cap proposed: "
            f"{'–' if cap is None else f'{cap} MiB'} per rank."
        )
    else:
        cap = 2 ** math.ceil(math.log2(largest)) if largest > 0 else None
        print(
            f"- The top binds on none of {len(launches)} launches; the largest buffer per rank {largest:.1f} MiB; "
            f"the cap proposed: {'–' if cap is None else f'{cap} MiB'} per rank (it changes nothing measured)."
        )
    ratios = [
        (x, level) for x in launches for level in x["levels"] if level["ratio"] is not None
    ]
    if ratios:
        low = min(ratios, key=lambda pair: pair[1]["ratio"])
        print(
            f"- A signature over a multipole on the form's levels: {min(l['ratio'] for _, l in ratios):.2f} to "
            f"{max(l['ratio'] for _, l in ratios):.2f} (lowest {low[0]['label']} {low[0]['stage']} level "
            f"{low[1]['level']}); multipoles stay the exchanged quantity "
            f"{'on every level' if low[1]['ratio'] >= 1 else 'except where below 1'}."
        )
    else:
        print("- No level ran the diagonal form.")

    for x in launches:
        ghost = sum(level["ghost_locals"] for level in x["levels"])
        print(
            f"- {x['label']} {x['stage']} {x['ranks']}: the held stores {x['stores_rank']:.1f} MiB per rank against the "
            f"top's {x['top_rank']:.1f}; the ghosts' locals, Σ over the levels of the largest rank's, {ghost:.1f} MiB."
        )
    print()
    print("## Checksums")
    print()
    print("| checksum | outputs |")
    print("| --- | --- |")
    groups = defaultdict(list)
    for x in launches:
        groups[x["checksum"]].append(f"{x['label']}/{x['stage']}.{x['ranks']}")
    for checksum, outputs in groups.items():
        print(f"| {checksum} | {', '.join(outputs)} |")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    main(sys.argv[1:])
