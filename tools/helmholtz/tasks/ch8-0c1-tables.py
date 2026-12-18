#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch8-0c1-tables.py: the tables of Helmholtz CH8.0c1's report
(docs/helmholtz/tasks/CH8.0c1.md) from the outputs of `tools/helmholtz/tasks/ch8-0c1-runs.sh`.

    python3 tools/helmholtz/tasks/ch8-0c1-tables.py <out-dir>…

Reads every `<stage>.r<ranks>.md` of each <out-dir> and prints one Markdown row per run row (directory,
stage, ranks × threads, kD, ε, the levels that take the diagonal form with their classes of 34 from the
table "M2L per level", the column "M2L", whose part `; diagonal tables <MB> MB` gives the diagonal tables' MB and
under the tables per node `/node <MB>` the largest rank's MB of them, the errors φ and ∇φ, the checksum).
Then per directory, rank count, kD and ε: whether `bits-rank` and `bits-node` agree (the acceptance's
bit identity, at the same levels), and whether some level took the form in them (without one no window
was made and the agreement says nothing: "vacuous"); and whether `levels-node` takes the levels of
`levels-rank` (where it does, their checksums must agree too). Exits 1 if any pair that must agree
differs, or if no `bits` pair took the form. Python 3.9 standard library only; on
`tools/helmholtz/common.py` (CHA.10a).
"""

import re
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

DIAGONAL = re.compile(r"diagonal (\d+)/34")


def form_levels(path):
    """Per (kD, ε token of the degrees cell) the levels with the diagonal form: "l:classes", …"""
    table = common.find_table(common.tables(path), heading="M2L per level", first="Workload")
    found = defaultdict(list)
    for row in table.rows if table else []:
        m = DIAGONAL.search(row.get("ran", ""))
        if m:
            found[(row["kD"], row["degrees"])].append(f"{row['level']}:{m.group(1)}")
    return found


def main(dirs):
    groups = defaultdict(dict)
    print("| run | stage | ranks × threads | kD | ε | form levels | M2L | φ | ∇φ | checksum |")
    print("| --- | --- | --- | ---: | --- | --- | --- | ---: | ---: | --- |")
    for out in dirs:
        name = Path(out).name
        for path in sorted(Path(out).glob("*.r*.md")):
            stage, ranks = path.stem.rsplit(".r", 1)
            levels = form_levels(path)
            for r in common.accuracy_rows(path):
                form = levels.get((r["kD"], r["degrees"]), [])
                print(
                    f"| {name} | {stage} | {r['ranks × threads']} | {r['kD']} | {r['ε']} "
                    f"| {', '.join(form) or '–'} | {r['M2L']} | {r['φ']} | {r['∇φ']} | {r['checksum']} |"
                )
                groups[(name, ranks, r["kD"], r["ε"])][stage] = (r["checksum"], tuple(form))
    ok, exercised = True, False
    print()
    for (name, ranks, kd, eps), by in sorted(groups.items()):
        label = f"- {name}, {ranks} ranks, kD {kd}, ε {eps}"
        notes = []
        if "bits-rank" in by and "bits-node" in by:
            agree = by["bits-rank"] == by["bits-node"]
            form = bool(by["bits-node"][1])
            ok &= agree
            exercised |= agree and form
            notes.append(f"bits {'agree' if agree else 'DIFFER'}{'' if form else ' (vacuous: no form level)'}")
        if "levels-rank" in by and "levels-node" in by:
            (sr, lr), (sn, ln) = by["levels-rank"], by["levels-node"]
            if lr == ln:
                ok &= sr == sn
                notes.append(f"levels the same, checksums {'agree' if sr == sn else 'DIFFER'}")
            else:
                notes.append(f"levels per rank {', '.join(lr) or '–'}, per node {', '.join(ln) or '–'}")
        print(f"{label}: {'; '.join(notes) or ', '.join(by)}")
    return 0 if ok and exercised else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
