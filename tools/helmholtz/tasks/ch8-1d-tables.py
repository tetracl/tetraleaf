#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch8-1d-tables.py: the tables of Helmholtz CH8.1d's report
(tetraleaf-validate/results/helmholtz-ch8-1d.md) from `tools/helmholtz/tasks/ch8-1b-runs.sh`'s outputs of the branch, against
CH8.1b's outputs of the same stages (the default byte cap: cap-500, cap-1000, w3cap-500).

    python3 tools/helmholtz/tasks/ch8-1d-tables.py <out-dir>… --before <ch8-1b out-dir>…

Each <out-dir> is one machine and job (its name labels the rows). Every output is read as CH8.1b's
(`ch8-1b-tables.py`'s `launch`), plus CH8.1d's columns of "Top and stores per level": the locals the local store no
longer holds ("locals saved MiB max", (held − window) × local size) and the ghosts inside the local windows ("window
ghosts max"). A launch of the branch is paired with the CH8.1b launch of the same stage and rank count.

1. "Per launch": the stage, ranks, nodes, ranks per node, the stores per rank and per node, the locals saved per rank
   (Σ over the levels of the largest rank's), the ghosts inside the windows, the node's peak Pss, the checksum;
2. "Against CH8.1b": per pair the stores per rank and per node before and after, the node's stores removed, the node's
   peak Pss before and after, its fall and the fall over the stores removed;
3. "The reading" (docs/helmholtz/tasks/CH8.1d.md, "Machine runs", stated before the runs): 1. every checksum of a case
   CH8.1a's (CH8_1A); 2. no ghost inside a window (every launch 0); 3. per pair the node's peak Pss falls by at least
   half the node's stores removed, or named; the stores per rank and the locals saved reported (that the local store
   holds exactly the window's locals is the tests' `check_level_memory` and `helmholtz_accuracy`).

Python 3.9 standard library only; imports `common.py`, `ch8-1a-tables.py` and `ch8-1b-tables.py`.
"""

import importlib.util
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import common  # noqa: E402

_SPEC = importlib.util.spec_from_file_location("ch8_1b_tables", HERE / "ch8-1b-tables.py")
ch8_1b = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(ch8_1b)


def launch(path, label):
    """CH8.1b's values of one output with CH8.1d's columns (None where absent), or None."""
    values = ch8_1b.launch(path, label)
    if values is None:
        return None
    per_level = common.find_table(common.tables(path), heading="Top and stores per level")
    saved = [common.number(row.get("locals saved MiB max")) for row in per_level.rows]
    ghosts = [common.number(row.get("window ghosts max")) for row in per_level.rows]
    values["saved"] = None if None in saved else sum(saved)
    values["window_ghosts"] = None if None in ghosts else int(max(ghosts, default=0))
    return values


def read(directories):
    launches = []
    for directory in directories:
        label = Path(directory).name
        for path in sorted(Path(directory).glob("*.md")):
            values = launch(path, label)
            if values:
                launches.append(values)
    return launches


def mib(value, digits=1):
    return "–" if value is None else f"{value:.{digits}f}"


def gb(value):
    return "–" if value is None else f"{value:.3f}"


def main(arguments):
    if "--before" not in arguments:
        sys.exit(__doc__)
    split = arguments.index("--before")
    after, before = read(arguments[:split]), read(arguments[split + 1 :])

    print("## Per launch")
    print()
    print(
        "| out-dir | stage | ranks × threads | nodes | ranks per node | stores MiB rank | stores MiB node "
        "| locals saved MiB rank | window ghosts | Pss peak GB | checksum |"
    )
    print("| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |")
    for x in after:
        print(
            f"| {x['label']} | {x['stage']} | {x['ranks']} | {x['nodes']} | {x['per_node']} | {mib(x['stores_rank'])} "
            f"| {mib(x['stores_node'])} | {mib(x['saved'])} | {'–' if x['window_ghosts'] is None else x['window_ghosts']} "
            f"| {gb(x['pss'])} | {x['checksum']} |"
        )

    # Pairs: the same stage, ranks and nodes.
    key = lambda x: (x["stage"], x["ranks"], x["nodes"])  # noqa: E731
    twins = {key(x): x for x in before}
    pairs = [(x, twins[key(x)]) for x in after if key(x) in twins]
    print()
    print("## Against CH8.1b")
    print()
    print(
        "| out-dir | case | ranks × threads | stores MiB rank, CH8.1b → CH8.1d | stores MiB node, CH8.1b → CH8.1d "
        "| stores removed GiB node | Pss peak GB, CH8.1b → CH8.1d | Pss fall GB | fall / removed |"
    )
    print("| --- | --- | --- | --- | --- | ---: | --- | ---: | ---: |")
    falls = []
    for x, b in pairs:
        removed = (b["stores_node"] - x["stores_node"]) / 1024
        fall = None if x["pss"] is None or b["pss"] is None else b["pss"] - x["pss"]
        share = None if fall is None or removed <= 0 else fall / (removed * 2**30 / 1e9)
        falls.append((x, share))
        print(
            f"| {x['label']} | {x['workload']} kD = {x['kd']} | {x['ranks']} "
            f"| {mib(b['stores_rank'])} → {mib(x['stores_rank'])} | {mib(b['stores_node'])} → {mib(x['stores_node'])} "
            f"| {removed:.3f} | {gb(b['pss'])} → {gb(x['pss'])} | {gb(fall)} "
            f"| {'–' if share is None else f'{share:.2f}'} |"
        )

    print()
    print("## The reading")
    print()
    groups = {}
    for x in after:
        groups.setdefault((x["workload"], x["kd"]), set()).add(x["checksum"])
    for (workload, kd), checksums in sorted(groups.items()):
        expected = ch8_1b.CH8_1A.get((workload.split(" ")[0], kd))
        verdict = "one checksum" if len(checksums) == 1 else f"{len(checksums)} checksums: FAIL"
        if expected is not None:
            verdict += ", CH8.1a's" if checksums == {expected} else f", not CH8.1a's {expected}: FAIL"
        print(f"1. {workload} kD = {kd}: {', '.join(sorted(checksums))} ({verdict}).")
    ghosts = [x for x in after if x["window_ghosts"] != 0]
    print(
        f"2. No ghost inside a local window on {len(after) - len(ghosts)} of {len(after)} launches"
        + (
            "."
            if not ghosts
            else "; ghosts or no column on "
            + ", ".join(f"{x['label']} {x['stage']} ({x['window_ghosts']})" for x in ghosts)
            + ": FAIL."
        )
    )
    short = [(x, s) for x, s in falls if s is not None and s < 0.5]
    measured = [p for p in falls if p[1] is not None]
    print(
        f"3. The node's peak Pss falls by at least half the node's stores removed on {len(measured) - len(short)} of "
        f"{len(measured)} pairs with a sample"
        + ("." if not short else "; below on " + ", ".join(f"{x['label']} {x['stage']} {x['ranks']} ({s:.2f})" for x, s in short) + ".")
    )


if __name__ == "__main__":
    main(sys.argv[1:])
