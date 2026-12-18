#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch8-0b-tables.py: the tables of Helmholtz CH8.0b's report
(docs/helmholtz/tasks/CH8.0b.md) from the outputs of `tools/helmholtz/tasks/ch8-0b-runs.sh`.

    python3 tools/helmholtz/tasks/ch8-0b-tables.py <out-dir>

Reads every `<stage>.r<ranks>.md` of <out-dir> and prints one Markdown row per run row (stage, ranks ×
threads, kD, ε, the column "M2L": the levels with tables and their MB, and under the tables per node the
largest rank's MB of them, the errors φ and ∇φ, the checksum). Then per group (the defaults' stages, and
those prefixed `batched-`), rank count, kD and ε: whether the checksums of `levels-node`, `bits-rank`
and `bits-node` (those present) agree, the acceptance's bit identity (`levels-rank` may differ where the
node budget over the ranks per node admits fewer levels), and whether a matrix family ran on some level
per node (without one no window was made and the agreement says nothing: "vacuous"). Exits 1 if any
group's checksums differ, or if no group with all three stages ran a matrix level. Python 3.9 standard library only; on `tools/helmholtz/common.py` (CHA.10a).
"""

import re
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

SAME = ("levels-node", "bits-rank", "bits-node")  # within a group
# A matrix family's levels in the column "M2L" (`batched 3,4 (…)`, `dense 2`, …).
MATRIX = re.compile(r"\b(batched|batched-fused|dense|classes) \d")


def main(out):
    rows = []
    for path in sorted(Path(out).glob("*.r*.md")):
        stage, ranks = path.stem.rsplit(".r", 1)
        for r in common.accuracy_rows(path):
            rows.append((stage, ranks, r))
    rows.sort(key=lambda row: (row[0], row[1]))
    print("| stage | ranks × threads | kD | ε | M2L | φ | ∇φ | checksum |")
    print("| --- | --- | ---: | --- | --- | ---: | ---: | --- |")
    sums = defaultdict(dict)
    for stage, ranks, r in rows:
        print(
            f"| {stage} | {r['ranks × threads']} | {r['kD']} | {r['ε']} | {r['M2L']} | {r['φ']} "
            f"| {r['∇φ']} | {r['checksum']} |"
        )
        group, kind = ("batched", stage[len("batched-") :]) if stage.startswith("batched-") else ("defaults", stage)
        key = (group, ranks, r["kD"], r["ε"])
        sums[key][kind] = r["checksum"]
        if MATRIX.search(r["M2L"]):
            sums[key].setdefault("matrix", set()).add(kind)
    ok = True
    exercised = False
    print()
    for (group, ranks, kd, eps), by_kind in sorted(sums.items()):
        present = [k for k in SAME if k in by_kind]
        seen = {by_kind[k] for k in present}
        label = f"- {group}, {ranks} ranks, kD {kd}, ε {eps}"
        if not present:
            print(f"{label}: {', '.join(k for k in by_kind if k != 'matrix')} alone")
            continue
        agree = len(seen) == 1
        matrix = "levels-node" in by_kind.get("matrix", set()) or "bits-node" in by_kind.get(
            "matrix", set()
        )
        ok &= agree
        exercised |= agree and matrix and len(present) == len(SAME)
        rank = by_kind.get("levels-rank")
        print(
            f"{label}: {', '.join(present)} {'agree' if agree else 'DIFFER'}"
            f"{'' if matrix else ' (vacuous: no matrix level per node)'}; levels-rank "
            f"{'–' if rank is None else 'the same' if rank in seen else 'different (other levels)'}"
        )
    ok &= exercised
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
