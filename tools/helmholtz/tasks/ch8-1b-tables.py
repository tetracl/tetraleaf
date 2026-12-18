#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch8-1b-tables.py: the tables of Helmholtz CH8.1b's report
(tetraleaf-validate/results/helmholtz-ch8-1b.md) from `tools/helmholtz/tasks/ch8-1b-runs.sh`'s outputs.

    python3 tools/helmholtz/tasks/ch8-1b-tables.py <out-dir>…

Each <out-dir> is one machine and job (its name labels the rows). Every output is read as CH8.1a's
(`ch8-1a-tables.py`'s `launch`: `helmholtz_accuracy --top`'s tables "Top and stores per rank and node" and "Top and
stores per level", MiB of f64 values), plus CH8.1b's columns of the first: the top's cap and gathered buffer per rank
in bytes, its readers' threshold, and the multipole exchange's values (MiB) and messages received, summed over the ranks and levels.

1. "Per launch": the stage, ranks, nodes, ranks per node, the cap per rank, the threshold, R's boxes, the buffer per
   rank, the top (buffer and written slots) and the stores per node, the node's peak Pss, the exchange's MiB and
   messages, the evaluation's seconds (printed, no conclusion: CH8.2's campaign), the checksum;
2. "Capped against uncapped": per pair of a cap-<kd> and an off-<kd> stage (w3cap and w3off) of one out-dir and rank
   count, the buffer per rank and per node removed, the node's peak Pss under each and its fall, the exchange's
   values and messages under each and their ratio;
3. "The reading" (docs/helmholtz/tasks/CH8.1b.md, "Machine runs", stated before the runs): 1. every checksum of a
   case the same under the cap and without, and equal to CH8.1a's (CH8_1A); 2. the buffer per rank within the cap,
   in bytes; 3. per pair, the node's peak Pss under the cap at least half the node's
   buffers removed below the uncapped one, or named; 4. the traffic, reported.

Python 3.9 standard library only; imports `common.py` and `ch8-1a-tables.py`.
"""

import importlib.util
import re
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import common  # noqa: E402

_SPEC = importlib.util.spec_from_file_location("ch8_1a_tables", HERE / "ch8-1a-tables.py")
ch8_1a = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(ch8_1a)

# CH8.1a's checksums on Kathleen (its report §5), by (workload, kD).
CH8_1A = {
    ("W1", "500"): "43c84381e23db8ea",
    ("W1", "1000"): "674f1ef4da0032c2",
    ("W3", "500"): "90a8b29d243bb93b",
}
_STAGE = re.compile(r"^(?P<kind>[a-z0-9]+?)-(?P<kd>\d+)$")


def launch(path, label):
    """CH8.1a's values of one output with CH8.1b's columns, or None."""
    values = ch8_1a.launch(path, label)
    if values is None:
        return None
    found = common.tables(path)
    row = common.find_table(found, heading="Top and stores per rank and node").rows[0]
    # The cap and the buffer per rank in bytes: the columns where printed, else (outputs of the
    # harness before those columns, which printed "top cap MiB rank") the buffer exactly from the
    # per-level table (top boxes × values per box × 8) and a cap read as the default's, 1 GiB over the
    # ranks per node.
    cap = common.number(row.get("top cap bytes rank"))
    if cap is None and common.number(row.get("top cap MiB rank")) is not None:
        cap = 2**30 // values["per_node"]
    values["cap"] = None if cap is None else cap / 2**20
    values["cap_bytes"] = cap
    buffer = common.number(row.get("top buffer bytes rank"))
    if buffer is None:
        buffer = sum(level["top_boxes"] * level["values"] * 8 for level in values["levels"])
    values["buffer_bytes"] = buffer
    values["threshold"] = row.get("top threshold", "–")
    values["exchange"] = common.number(row.get("exchange MiB received"))
    values["messages"] = common.number(row.get("exchange messages received"))
    values["evaluate"] = row.get("evaluate s", "–")
    stage = _STAGE.match(values["stage"])
    values["kind"] = stage["kind"] if stage else values["stage"]
    values["kd_stage"] = stage["kd"] if stage else ""
    return values


def mib(value, digits=1):
    return "–" if value is None else f"{value:.{digits}f}"


def gb(value):
    return "–" if value is None else f"{value:.3f}"


def main(directories):
    launches = []
    for directory in directories:
        label = Path(directory).name
        for path in sorted(Path(directory).glob("*.md")):
            values = launch(path, label)
            if values:
                launches.append(values)

    print("## Per launch")
    print()
    print(
        "| out-dir | stage | ranks × threads | nodes | ranks per node | cap MiB per rank | threshold | top boxes "
        "| buffer MiB per rank | top MiB node | stores MiB node | Pss peak GB | exchange MiB | exchange messages "
        "| evaluate s | checksum |"
    )
    print("| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |")
    for x in launches:
        print(
            f"| {x['label']} | {x['stage']} | {x['ranks']} | {x['nodes']} | {x['per_node']} | {mib(x['cap'], 3)} "
            f"| {x['threshold']} | {x['top_boxes']} | {mib(x['buffer'], 2)} | {mib(x['top_node'])} "
            f"| {mib(x['stores_node'])} | {gb(x['pss'])} | {mib(x['exchange'])} "
            f"| {'–' if x['messages'] is None else int(x['messages'])} | {x['evaluate']} | {x['checksum']} |"
        )

    # Pairs: a capped stage and its uncapped twin, same out-dir and ranks.
    by_key = {(x["label"], x["ranks"], x["kind"], x["kd_stage"]): x for x in launches}
    pairs = []
    for (label, ranks, kind, kd), capped in by_key.items():
        twin = {"cap": "off", "w3cap": "w3off"}.get(kind)
        if twin and (label, ranks, twin, kd) in by_key:
            pairs.append((capped, by_key[(label, ranks, twin, kd)]))

    print()
    print("## Capped against uncapped")
    print()
    print(
        "| out-dir | case | ranks × threads | buffer MiB per rank, off → cap | buffers removed GiB per node "
        "| Pss peak GB, off → cap | Pss fall GB | fall / removed | exchange MiB, off → cap | exchange ratio "
        "| messages, off → cap | messages ratio |"
    )
    print("| --- | --- | --- | --- | ---: | --- | ---: | ---: | --- | ---: | --- | ---: |")
    falls = []
    for capped, off in pairs:
        removed = (off["buffer"] - capped["buffer"]) * capped["per_node"] / 1024
        fall = None if capped["pss"] is None or off["pss"] is None else off["pss"] - capped["pss"]
        share = None if fall is None or removed <= 0 else fall / (removed * 2**30 / 1e9)
        falls.append((capped, off, removed, fall, share))
        ratio = (capped["exchange"] or 0) / max(off["exchange"] or 0, 1e-9)
        messages = (capped["messages"] or 0) / max(off["messages"] or 0, 1e-9)
        case = f"{capped['workload']} kD = {capped['kd']}"
        print(
            f"| {capped['label']} | {case} | {capped['ranks']} | {mib(off['buffer'], 2)} → {mib(capped['buffer'], 2)} "
            f"| {removed:.3f} | {gb(off['pss'])} → {gb(capped['pss'])} | {gb(fall)} "
            f"| {'–' if share is None else f'{share:.2f}'} | {mib(off['exchange'])} → {mib(capped['exchange'])} "
            f"| {ratio:.2f} | {int(off['messages'] or 0)} → {int(capped['messages'] or 0)} | {messages:.2f} |"
        )

    print()
    print("## The reading")
    print()
    groups = defaultdict(set)
    for x in launches:
        groups[(x["workload"], x["kd"])].add(x["checksum"])
    for (workload, kd), checksums in sorted(groups.items()):
        expected = CH8_1A.get((workload.split(" ")[0], kd))
        verdict = "one checksum" if len(checksums) == 1 else f"{len(checksums)} checksums: FAIL"
        if expected is not None:
            verdict += ", CH8.1a's" if checksums == {expected} else f", not CH8.1a's {expected}: FAIL"
        print(f"1. {workload} kD = {kd}: {', '.join(sorted(checksums))} ({verdict}).")
    over = [x for x in launches if x["cap_bytes"] is not None and x["buffer_bytes"] > x["cap_bytes"]]
    capped = [x for x in launches if x["cap"] is not None]
    print(
        f"2. The buffer per rank within the cap (bytes, exact) on {len(capped) - len(over)} of {len(capped)} capped launches"
        + ("." if not over else f"; over on {', '.join(x['label'] + ' ' + x['stage'] for x in over)}: FAIL.")
    )
    short = [p for p in falls if p[4] is not None and p[4] < 0.5]
    measured = [p for p in falls if p[4] is not None]
    print(
        f"3. The node's peak Pss falls by at least half the buffers removed on {len(measured) - len(short)} of "
        f"{len(measured)} pairs with a sample"
        + (
            "."
            if not short
            else "; below on "
            + ", ".join(f"{c['label']} {c['stage']} {c['ranks']} ({s:.2f})" for c, _, _, _, s in short)
            + "."
        )
    )
    print("4. The traffic: the table above (for CH8.2).")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    main(sys.argv[1:])
