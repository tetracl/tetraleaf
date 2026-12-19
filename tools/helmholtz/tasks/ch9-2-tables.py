#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch9-2-tables.py: the tables of Helmholtz CH9.2's report
(tetraleaf-validate/results/helmholtz-ch9-2.md) from the outputs of `ch9-2-runs.sh`.

    python3 tools/helmholtz/tasks/ch9-2-tables.py levels <out-dir>
    python3 tools/helmholtz/tasks/ch9-2-tables.py groups <out-dir>…
    python3 tools/helmholtz/tasks/ch9-2-tables.py kinds <old out-dir> <new out-dir> <split> [<one out-dir>]

`levels`: per binary and vector count (the launches `<binary>-<m>-<round>.md`), the medians over the rounds of the
evaluation, the RCR levels' M2L, M2M + L2L over the levels and P2P (seconds, `compare`'s "Levels", each the slowest
rank's), the launches' evaluations and their checksums (one per binary and m, or the cell says "differ").

`groups`: from `groups-<vg>-<vgg>-<isa>.md` (`p2p_blocks`, one core), per ISA, precision, kernel (`helmholtz cq 8`
beside the one-vector `helmholtz cq`, `yukawa 8` beside `yukawa`), outputs and sources, the ns per pair of the one-vector
kernel (the first setting's run) and of 8 vectors under each group setting, and the one-vector kernel's ns ÷ the
fastest setting's; bits equal across the settings, or the cell says "differ".

`kinds`: per `v8-*` row and ε at <split>, the campaign's (old) and the rerun's (new) evaluation, P2P and RCR M2L seconds
(`compare`'s "Levels", summed over the levels, each the slowest rank's), the faster of launches a and b by evaluation;
with <one out-dir> (the stage `one`: the m = 1 rows on the rerun's build) also the one-vector evaluation and new ÷ one.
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


def kinds(old_dir, new_dir, split, one_dir=None):
    def best(directory, row, eps):
        found = []
        for launch in "ab":
            path = Path(directory) / f"ours-{row}-{eps}-{split}-{launch}.md"
            if not path.exists():
                continue
            rows = [r for r in common.compare_rows(path) if r.code.startswith("ours")]
            if rows:
                found.append((rows[0].run, common.compare_levels(path)))
        if not found:
            return None
        run, lv = min(found, key=lambda x: x[0])
        p2p = sum(x.seconds["P2P"] for x in lv)
        rcr = sum(x.seconds["M2L"] for x in lv if x.m2l == "RCR")
        return run, p2p, rcr

    head = ["row", "ε", "old evaluation", "new evaluation", "old P2P", "new P2P", "old RCR", "new RCR"]
    if one_dir:
        head += ["one vector", "new ÷ one"]
    print("| " + " | ".join(head) + " |")
    print("| --- | --- |" + " ---: |" * (len(head) - 2))
    for row in ("v8-w1-100", "v8-w1-500", "v8-w3-100"):
        for eps in ("1e-3", "1e-6", "1e-8"):
            old, new = best(old_dir, row, eps), best(new_dir, row, eps)
            if not old or not new:
                continue
            cells = [row, eps, f"{old[0]:.3f}", f"{new[0]:.3f}", f"{old[1]:.3f}", f"{new[1]:.3f}",
                     f"{old[2]:.3f}", f"{new[2]:.3f}"]
            if one_dir:
                one = best(one_dir, row[3:], eps)
                cells += ["–", "–"] if not one else [f"{one[0]:.3f}", f"{new[0] / one[0]:.2f}"]
            print("| " + " | ".join(cells) + " |")


if __name__ == "__main__":
    if len(sys.argv) < 3 or sys.argv[1] not in ("levels", "groups", "kinds"):
        sys.exit(__doc__)
    if sys.argv[1] == "levels":
        levels(sys.argv[2])
    elif sys.argv[1] == "groups":
        groups(sys.argv[2:])
    else:
        if len(sys.argv) not in (5, 6):
            sys.exit(__doc__)
        kinds(*sys.argv[2:])
