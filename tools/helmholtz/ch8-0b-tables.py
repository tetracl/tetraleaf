#!/usr/bin/env python3
"""tools/helmholtz/ch8-0b-tables.py: the tables of Helmholtz CH8.0b's report
(docs/helmholtz/tasks/CH8.0b.md) from the outputs of `tools/helmholtz/ch8-0b-runs.sh`.

    python3 tools/helmholtz/ch8-0b-tables.py <out-dir>

Reads every `<stage>.r<ranks>.md` of <out-dir> and prints one Markdown row per run row (stage, ranks ×
threads, kD, ε, the column "M2L": the levels with tables and their MB, and under the tables per node the
largest rank's MB of them, the errors φ and ∇φ, the checksum), then per (kD, ε) whether the checksums
of `levels-node`, `bits-rank` and `bits-node` at each rank count agree (the acceptance's bit identity;
`levels-rank` may differ where the node budget over the ranks per node admits fewer levels), and that
a matrix family ran on some level there (else the agreement says nothing: no window was made). Exits 1
if they do not agree or no matrix level ran. Python 3.9 standard library only; on `tools/helmholtz/common.py` (CHA.10a).
"""

import re
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common  # noqa: E402

SAME = ("levels-node", "bits-rank", "bits-node")
# A matrix family's levels in the column "M2L" (`batched 3,4 (…)`, `dense 2`, …).
MATRIX = re.compile(r"\b(batched|batched-fused|dense|classes) \d")


def main(out):
    rows = []
    for path in sorted(Path(out).glob("*.r*.md")):
        stage, ranks = path.stem.rsplit(".r", 1)
        for r in common.accuracy_rows(path):
            rows.append((stage, ranks, r))
    print("| stage | ranks × threads | kD | ε | M2L | φ | ∇φ | checksum |")
    print("| --- | --- | ---: | --- | --- | ---: | ---: | --- |")
    sums = defaultdict(dict)
    for stage, ranks, r in rows:
        print(
            f"| {stage} | {r['ranks × threads']} | {r['kD']} | {r['ε']} | {r['M2L']} | {r['φ']} "
            f"| {r['∇φ']} | {r['checksum']} |"
        )
        sums[(ranks, r["kD"], r["ε"])][stage] = r["checksum"]
        if MATRIX.search(r["M2L"]):
            sums[(ranks, r["kD"], r["ε"])].setdefault("matrix", set()).add(stage)
    ok = True
    print()
    for (ranks, kd, eps), by_stage in sorted(sums.items()):
        seen = {by_stage[s] for s in SAME if s in by_stage}
        present = [s for s in SAME if s in by_stage]
        if not present:
            print(f"- {ranks} ranks, kD {kd}, ε {eps}: levels-rank alone")
            continue
        agree = len(seen) == 1 and len(present) == len(SAME)
        matrix = "bits-node" in by_stage.get("matrix", set())
        ok &= agree and matrix
        same_rank = by_stage.get("levels-rank") in seen
        print(
            f"- {ranks} ranks, kD {kd}, ε {eps}: {', '.join(present)} "
            f"{'agree' if agree else 'DIFFER'}"
            f"{'' if matrix else ' (VACUOUS: no matrix level per node)'}; levels-rank "
            f"{'the same' if same_rank else 'different (other levels)'}"
        )
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
