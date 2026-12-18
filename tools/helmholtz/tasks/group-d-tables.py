#!/usr/bin/env python3
"""tools/helmholtz/tasks/group-d-tables.py: the report tables of Helmholtz group D (docs/helmholtz/tasks/group-d.md,
"Machine runs"; tools/helmholtz/tasks/group-d-runs.sh's outputs).

    python3 tools/helmholtz/tasks/group-d-tables.py errors <dir>… [--prefix P …]
    python3 tools/helmholtz/tasks/group-d-tables.py halve <dir>…
    python3 tools/helmholtz/tasks/group-d-tables.py time <dir> <prefix> <setting>…
    python3 tools/helmholtz/tasks/group-d-tables.py selftest

- `errors`: per directory (a machine class) and launch prefix (`degy`, `degyb`, `degc`, `degcb`, `norm`, `prune`,
  `pruneb`, …; every prefix found unless named) the launches, the runs, the worst φ / ε and ∇φ / ε at §9.1's samples
  (`helmholtz_accuracy`'s φ and ∇φ columns, `helmholtz_boxes`' §9.1 cells), the worst box of φ and of ∇φ over ε
  (`helmholtz_boxes`), the runs above ε (the samples) and above 100 ε (the worst box, §9.1's bound), each worst with
  its launch and ε. The measures as the decision rules read them (D-1, D-2, D-3): φ alone for the potentials-only
  launches (`degy`, `degc`; their boxes `degyb`, `degcb` read φ's columns), φ and ∇φ elsewhere.
- `halve`: per directory the `halve-on-*` launch against its `halve-off-*` twin, run by run (the same ε): the ratio of
  the errors at the samples (φ and ∇φ), the worst ratio and the runs above 1.01 (D-4).
- `time`: one directory and prefix of a time stage, its settings in order (the first the reference): per case the
  median over its launches (`-a`, `-b`, `-c`) of the build (the "Build" table), of one evaluation (the mean of the run's
  evaluations, the "M2L per level" Σ row) and of build plus one evaluation, each setting over the reference, and each
  setting's levels with waves; the geometric means and the largest, over every case and over the cases where some
  setting runs waves (D-4, D-5).

Python 3.9 standard library only; imports tools/helmholtz/common.py.
"""

import re
import statistics
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

# The prefixes whose launches build without gradients (or read φ's columns): φ alone is the measure.
POTENTIALS = ("degy", "degyb", "degc", "degcb")
NAME = re.compile(r"^([a-z]+)")


def prefix_of(path):
    """A launch's prefix, its name up to the first `-` (`degy-w1-…` → `degy`)."""
    m = NAME.match(Path(path).stem)
    return m.group(1) if m else ""


def is_boxes(path):
    """Whether an output is `helmholtz_boxes`'."""
    text = Path(path).read_text(encoding="utf-8", errors="replace")
    return text.startswith("# The box study")


def runs_of(path):
    """A launch's runs as (ε, φ, ∇φ at the samples, φ box / ε, ∇φ box / ε): ∇φ None without gradients, the boxes
    None for `helmholtz_accuracy`."""
    out = []
    if is_boxes(path):
        for r in common.boxes_runs(path):
            out.append((r.eps, r.s91[0], r.s91[1], r.worst[0], r.worst[1]))
        return out
    for r in common.accuracy_rows(path):
        out.append((r["ε"], common.number(r.get("φ")), common.number(r.get("∇φ")), None, None))
    return out


def errors(dirs, prefixes):
    """The `errors` table (module documentation)."""
    print("| class | prefix | launches | runs | worst φ / ε | worst ∇φ / ε | worst box φ / ε | worst box ∇φ / ε "
          "| runs > ε | boxes > 100 ε |")
    print("| --- | --- | ---: | ---: | --- | --- | --- | --- | ---: | ---: |")
    for d in dirs:
        groups = defaultdict(list)
        for f in sorted(Path(d).glob("*.md")):
            groups[prefix_of(f)].append(f)
        for prefix in sorted(groups):
            if prefixes and prefix not in prefixes:
                continue
            potentials = prefix in POTENTIALS
            worst = {"φ": (0.0, ""), "∇φ": (0.0, ""), "bφ": (0.0, ""), "b∇φ": (0.0, "")}
            runs = over = boxes_over = 0
            for f in groups[prefix]:
                for eps, phi, grad, bphi, bgrad in runs_of(f):
                    e = common.number(eps)
                    if e is None:
                        continue
                    runs += 1
                    where = f"{f.stem} at {eps}"
                    values = {"φ": phi, "∇φ": None if potentials else grad, "bφ": bphi,
                              "b∇φ": None if potentials else bgrad}
                    for key, v in values.items():
                        if v is None:
                            continue
                        ratio = v / e if key in ("φ", "∇φ") else v
                        if ratio > worst[key][0]:
                            worst[key] = (ratio, where)
                    if any(v is not None and v > e for v in (values["φ"], values["∇φ"])):
                        over += 1
                    if any(v is not None and v > 100 for v in (values["bφ"], values["b∇φ"])):
                        boxes_over += 1

            def cell(key):
                v, where = worst[key]
                return f"{v:.3g} ({where})" if where else "–"

            print(f"| {Path(d).name} | {prefix} | {len(groups[prefix])} | {runs} | {cell('φ')} | {cell('∇φ')} "
                  f"| {cell('bφ')} | {cell('b∇φ')} | {over} | {boxes_over} |")


def halve(dirs):
    """The `halve` table (module documentation)."""
    print("| class | pairs | runs | worst φ ratio | worst ∇φ ratio | runs above 1.01 |")
    print("| --- | ---: | ---: | --- | --- | --- |")
    for d in dirs:
        pairs = runs = 0
        worst = {"φ": (0.0, ""), "∇φ": (0.0, "")}
        above = []
        for on in sorted(Path(d).glob("halve-on-*.md")):
            off = on.with_name(on.name.replace("halve-on-", "halve-off-", 1))
            if not off.exists():
                continue
            pairs += 1
            base = {r[0]: r for r in runs_of(off)}
            for eps, phi, grad, _, _ in runs_of(on):
                b = base.get(eps)
                if b is None:
                    continue
                runs += 1
                for key, v, w in (("φ", phi, b[1]), ("∇φ", grad, b[2])):
                    if v is None or w is None or w == 0:
                        continue
                    ratio = v / w
                    if ratio > worst[key][0]:
                        worst[key] = (ratio, f"{on.stem} at {eps}")
                    if ratio > 1.01:
                        above.append(f"{on.stem} at {eps} {key} {ratio:.4f}")
        cells = [f"{v:.4f} ({w})" if w else "–" for v, w in worst.values()]
        print(f"| {Path(d).name} | {pairs} | {runs} | {cells[0]} | {cells[1]} | {'; '.join(above) or 'none'} |")


LAUNCH = re.compile(r"^(?P<case>.+)-(?P<setting>[a-z]+)-(?P<order>[abc])$")


def seconds(path):
    """A time launch's build (the "Build" table's `build s`, to the millisecond and below) and one evaluation (the
    "M2L per level" table's Σ row, `evaluate <s> s (of n; …)`, the mean of its evaluations, to 0.1 ms), and its
    levels whose M2L ran the waves (the `ran` cells holding `planewave`)."""
    build = None
    for r in common.build_rows(path):
        build = common.number(r.get("build s"))
        break
    t = common.find_table(common.tables(path), heading="M2L per level")
    evaluate, waves = None, 0
    for r in t.rows if t else []:
        ran = r.get("ran", "")
        m = re.match(r"evaluate ([0-9.e+-]+) s", ran)
        if r.get("level") == "Σ" and m:
            evaluate = float(m.group(1))
        elif "planewave" in ran:
            waves += 1
    if build is None or evaluate is None:
        return None
    return build, evaluate, waves


def time(d, prefix, settings):
    """The `time` table (module documentation)."""
    data = defaultdict(lambda: defaultdict(list))
    for f in Path(d).glob(f"{prefix}-*.md"):
        m = LAUNCH.match(f.stem[len(prefix) + 1:])
        if not m or m["setting"] not in settings:
            continue
        s = seconds(f)
        if s is not None:
            data[m["case"]][m["setting"]].append(s)
    ref = settings[0]
    head = " | ".join(f"{s} ÷ {ref} build, eval, sum" for s in settings[1:])
    print(f"| case | {ref} build, eval s | {head} |")
    print("| --- | --- |" + " --- |" * (len(settings) - 1))
    ratios = defaultdict(list)
    with_waves = defaultdict(list)
    for case in sorted(data):
        if any(len(data[case][s]) == 0 for s in settings):
            continue
        med = {s: (statistics.median(x[0] for x in data[case][s]), statistics.median(x[1] for x in data[case][s]))
               for s in settings}
        waves = {s: max(x[2] for x in data[case][s]) for s in settings}
        b0, e0 = med[ref]
        out = [f"{b0:.4g}, {e0:.4g} ({'/'.join(str(waves[s]) for s in settings)} waves levels)"]
        for s in settings[1:]:
            b, e = med[s]
            r = (b / b0, e / e0, (b + e) / (b0 + e0))
            ratios[s].append(r)
            if any(waves[x] for x in settings):
                with_waves[s].append(r)
            out.append(f"{r[0]:.3f}, {r[1]:.3f}, {r[2]:.3f}")
        print(f"| {case} | " + " | ".join(out) + " |")
    for s in settings[1:]:
        for label, rs in (("every case", ratios[s]), ("cases with waves", with_waves[s])):
            if not rs:
                continue
            g = [common.gmean(x[i] for x in rs) for i in range(3)]
            mx = [max(x[i] for x in rs) for i in range(3)]
            print(f"| **{s} ÷ {ref}, {label} ({len(rs)}): geometric mean** | build {g[0]:.3f}, eval {g[1]:.3f}, "
                  f"sum {g[2]:.3f}; largest {mx[0]:.3f}, {mx[1]:.3f}, {mx[2]:.3f} |")


def selftest():
    """The launch-name parser and the prefix."""
    m = LAUNCH.match("w1-1000000-10-1e-3-plateau-b")
    assert m and m["case"] == "w1-1000000-10-1e-3" and m["setting"] == "plateau" and m["order"] == "b"
    assert prefix_of("degyb-w1-100000-n16-3-constant.md") == "degyb"
    print("selftest passed")


def main():
    args = sys.argv[1:]
    if not args:
        sys.exit(__doc__)
    cmd, rest = args[0], args[1:]
    if cmd == "errors":
        prefixes = [rest[i + 1] for i, a in enumerate(rest) if a == "--prefix"]
        dirs = [a for i, a in enumerate(rest) if a != "--prefix" and (i == 0 or rest[i - 1] != "--prefix")]
        errors(dirs, prefixes)
    elif cmd == "halve":
        halve(rest)
    elif cmd == "time":
        time(rest[0], rest[1], rest[2:])
    elif cmd == "selftest":
        selftest()
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
