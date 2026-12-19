#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch9-2-tables.py: the tables of Helmholtz CH9.2's report
(tetraleaf-validate/results/helmholtz-ch9-2.md) from the outputs of `ch9-2-runs.sh`.

    python3 tools/helmholtz/tasks/ch9-2-tables.py levels <out-dir>
    python3 tools/helmholtz/tasks/ch9-2-tables.py groups <out-dir>…

`levels`: per binary and vector count (the launches `<binary>-<m>-<round>.md`), the medians over the rounds of the
evaluation, the RCR levels' M2L, M2M + L2L over the levels and P2P (seconds, `compare`'s "Levels", each the slowest
rank's), the launches' evaluations and their checksums (one per binary and m, or the cell says "differ").

`groups`: from `groups-<vg>-<vgg>-<isa>.md` (`p2p_blocks`, one core), per ISA, precision, kernel (`helmholtz cq 8`
beside the one-vector `helmholtz cq`, `yukawa 8` beside `yukawa`), outputs and sources, the ns per pair of the one-vector
kernel (the first setting's run) and of 8 vectors under each group setting, and the one-vector kernel's ns ÷ the
fastest setting's; bits equal across the settings, or the cell says "differ".
"""
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402


def levels(out):
    groups = {}
    for path in sorted(Path(out).glob("*-*-*.md")):
        binary, m, _ = path.stem.rsplit("-", 2)
        rows = [r for r in common.compare_rows(path) if r.code.startswith("ours")]
        if not rows:
            continue
        lv = common.compare_levels(path)
        groups.setdefault((binary, int(m)), []).append((rows[0], lv))
    rcr = sorted({x.level for runs in groups.values() for _, lv in runs for x in lv if x.m2l == "RCR"})
    head = ["binary", "vectors", "evaluation"] + [f"RCR level {l}" for l in rcr] + ["M2M + L2L", "P2P", "launches", "checksum"]
    print("| " + " | ".join(head) + " |")
    print("| --- | ---: | ---: |" + " ---: |" * (len(rcr) + 2) + " --- | --- |")
    for (binary, m), runs in sorted(groups.items(), key=lambda kv: (-kv[0][1], kv[0][0] != "main")):
        med = lambda f: statistics.median(f(r, lv) for r, lv in runs)
        cells = [binary, str(m), f"{med(lambda r, lv: r.run):.2f}"]
        for level in rcr:
            cells.append(f"{med(lambda r, lv: sum(x.seconds['M2L'] for x in lv if x.level == level)):.3f}")
        cells.append(f"{med(lambda r, lv: sum(x.seconds['M2M'] + x.seconds['L2L'] for x in lv)):.3f}")
        cells.append(f"{med(lambda r, lv: sum(x.seconds['P2P'] for x in lv)):.3f}")
        cells.append(", ".join(f"{r.run:.2f}" for r, _ in runs))
        checksums = {r.checksum for r, _ in runs}
        cells.append(checksums.pop() if len(checksums) == 1 else "differ")
        print("| " + " | ".join(cells) + " |")


def groups(dirs):
    one = {"helmholtz cq 8": "helmholtz cq", "yukawa 8": "yukawa"}
    cell = {}
    settings = []
    for directory in dirs:
        for path in sorted(Path(directory).glob("groups-*.md")):
            _, vg, vgg, isa = path.stem.split("-")
            setting = f"{vg},{vgg}"
            if setting not in settings:
                settings.append(setting)
            for table in common.tables(path):
                for row in table.rows:
                    kind = row.get("kind")
                    if kind not in one and kind not in one.values():
                        continue
                    key = (isa, row["precision"], row["outputs"], row["sources"])
                    cell.setdefault(key, {}).setdefault(kind, {})[setting] = (
                        float(row["ns per pair"]),
                        row["bits"],
                    )
    print("| ISA | precision | kernel | outputs | sources | one vector | "
          + " | ".join(f"8 vectors, groups {g}" for g in settings) + " | one ÷ best | bits |")
    print("| --- | --- | --- | --- | ---: | ---: |" + " ---: |" * len(settings) + " ---: | --- |")
    for key in sorted(cell, key=lambda k: (k[0], k[1], k[2], int(k[3]))):
        isa, precision, outputs, sources = key
        for many, single in one.items():
            runs = cell[key].get(many, {})
            base = cell[key].get(single, {})
            if not runs or not base:
                continue
            first = base[settings[0]][0] if settings[0] in base else next(iter(base.values()))[0]
            times = [runs[g][0] if g in runs else None for g in settings]
            best = min(t for t in times if t is not None)
            bits = {b for _, b in runs.values()}
            print(f"| {isa} | {precision} | {single} | {outputs} | {sources} | {first:.3f} | "
                  + " | ".join("–" if t is None else common.bold(f"{t:.3f}", t == best) for t in times)
                  + f" | {first / best:.2f} | {'same' if len(bits) == 1 else 'differ'} |")


if __name__ == "__main__":
    if len(sys.argv) < 3 or sys.argv[1] not in ("levels", "groups"):
        sys.exit(__doc__)
    if sys.argv[1] == "levels":
        levels(sys.argv[2])
    else:
        groups(sys.argv[2:])
