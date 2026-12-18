#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch5-1c2-tables.py: the tables of Helmholtz CH5.1c2's report
(tetraleaf-validate/results/helmholtz-ch5-1c2.md) from the outputs of tools/helmholtz/tasks/ch5-1c2-runs.sh.

    python3 tools/helmholtz/tasks/ch5-1c2-tables.py summary <dir…>  # per class, tree and form: misses, ratios
    python3 tools/helmholtz/tasks/ch5-1c2-tables.py classes <dir…>  # the classes each form takes, per tree
    python3 tools/helmholtz/tasks/ch5-1c2-tables.py cases <dir…>    # per case: classes and worst ratio per form
    python3 tools/helmholtz/tasks/ch5-1c2-tables.py ratios <dir…>   # every run above the 1.1 ratio
    python3 tools/helmholtz/tasks/ch5-1c2-tables.py misses <dir…>   # every run outside ε or the 100 ε box
    python3 tools/helmholtz/tasks/ch5-1c2-tables.py real <dir…>     # the real-k cases: the form on and off
    python3 tools/helmholtz/tasks/ch5-1c2-tables.py also <dir…>     # CH5.1c's second Also: ε/100 and ε/1000
    python3 tools/helmholtz/tasks/ch5-1c2-tables.py times <dir…>    # the times stage: radii over S6

Each <dir> holds one machine class's outputs and is named after it (`avx512`, `avx2`, `neon`: the root's
`runs/ch5-1c2/<class>` and its archive copy). Launches `<stage>-<tree>-<re>-<im>-<density>-<class>`
(stages `w1`, `grid`, `real`), `also-…` and `times-…` are read; each launch holds one run per (ε, form)
(`--diagonal`, the column "run" ending `, form <name>`). ℓ2 is §9.1's relative ℓ2 at the samples over ε,
the box the worst box of the deepest level over ε; within target: ℓ2 ≤ 1 and box ≤ 100 (proposal §9.1,
D1). The ratio is a form's ℓ2 over the form off's in the same launch and ε, the larger of φ's and ∇φ's
(the 1.1 ratio, `DIAGONAL_RATIO`, read strictly); "added" is the form's ℓ2 less the form off's over ε, the
larger of φ's and ∇φ's. The classes are each run's diagonal classes summed over its levels (`boxes_classes`).
Python 3.9 standard library only.
"""

import re
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

_CASE = re.compile(r"^(w1|grid|real)-(w1|w1-100000-n16|w2-100000)-([0-9.]+)-([0-9.]+)-(random|constant)-(.+)$")
_ALSO = re.compile(r"^also-w1-([0-9.]+)-([0-9.]+)-([0-9e.-]+)-f([0-9]+)-(.+)$")
_TIMES = re.compile(r"^times-(w1|w1-100000-n16|w2-100000)-([0-9.]+)-([0-9.]+)-([0-9e.-]+)-([0-9])-(s6|radii)-(.+)$")
_FORM = re.compile(r", form (\S+)")
_PRUNED = re.compile(r"\s*\(\d+ pruned\)$")
TREES = {"w1": "W1", "w1-100000-n16": "W1@16", "w2-100000": "W2"}
TREE_ORDER = ["W1", "W1@16", "W2"]
FORMS = ["s6", "0.5:1", "radii"]
EPS = ["1e-3", "1e-4", "1e-5", "1e-6", "1e-7", "1e-8"]
RATIO = 1.1


def class_of(d):
    """The class of a directory, from its name (`runs/ch5-1c2/<class>`: `avx512`, `avx2`, `neon`)."""
    return {"avx512": "AVX-512", "avx2": "AVX2", "neon": "NEON"}.get(Path(d).name, Path(d).name)


def form_of(label):
    """The run's diagonal setting from its label (`, form radii`), `default` where none is named."""
    m = _FORM.search(_PRUNED.sub("", label))
    return m.group(1) if m else "default"


class Run:
    """One run of a launch: its ε, form, ℓ2 and box over ε, classes by level and degrees."""

    def __init__(self, r, classes):
        self.eps = r.eps
        self.form = form_of(r.label)
        e = float(r.eps)
        self.l2 = [x / e for x in r.s91]
        self.box = r.worst
        self.classes = classes.get(_PRUNED.sub("", r.label), [])
        self.degrees = r.p
        self.build, self.evaluate = r.build, r.evaluate

    def within(self):
        return max(self.l2) <= 1.0 and max(self.box) <= 100.0


def launch_runs(path):
    """{(ε, form): Run} of one launch."""
    classes = common.boxes_classes(path)
    return {(r.eps, form_of(r.label)): Run(r, classes) for r in common.boxes_runs(path)}


def launches(dirs, stages=("w1", "grid")):
    """[(class, stage, tree, density, re, im, {(ε, form): Run})], in order."""
    out = []
    for d in dirs:
        cls = class_of(d)
        for f in sorted(Path(d).glob("*.md")):
            m = _CASE.match(f.stem)
            if m and m.group(1) in stages:
                out.append((cls, m.group(1), TREES[m.group(2)], m.group(5), float(m.group(3)),
                            float(m.group(4)), launch_runs(f)))
    return sorted(out, key=lambda c: (c[0], TREE_ORDER.index(c[2]), c[3], c[4], c[5]))


def ratio(run, off):
    """(the larger ratio of φ and ∇φ over the form off, the larger added error over ε)."""
    ratios = [a / b if b > 0 else float("inf") for a, b in zip(run.l2, off.l2)]
    return max(ratios), max(a - b for a, b in zip(run.l2, off.l2))


def summary(dirs):
    rows = defaultdict(lambda: {"runs": 0, "out": 0, "l2": 0.0, "box": 0.0, "above": 0, "ratio": 0.0,
                                "added": 0.0, "classes": 0})
    for cls, _stage, tree, _d, _re, _im, rs in launches(dirs):
        for (eps, form), run in rs.items():
            off = rs.get((eps, "off"))
            row = rows[(cls, tree, form)]
            row["runs"] += 1
            row["out"] += 0 if run.within() else 1
            row["l2"] = max(row["l2"], max(run.l2))
            row["box"] = max(row["box"], max(run.box))
            row["classes"] += sum(run.classes)
            if off is not None and form != "off":
                q, added = ratio(run, off)
                row["above"] += 1 if q > RATIO else 0
                row["ratio"] = max(row["ratio"], q)
                row["added"] = max(row["added"], added)
    print("| class | tree | form | runs | outside target | worst ℓ2 / ε | worst box / ε | above 1.1× off "
          "| largest ratio | largest added / ε | classes |")
    print("| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    order = ["off"] + FORMS
    for key in sorted(rows, key=lambda k: (k[0], TREE_ORDER.index(k[1]),
                                           order.index(k[2]) if k[2] in order else 9)):
        r = rows[key]
        q = "–" if key[2] == "off" else f"{r['above']}"
        print(f"| {key[0]} | {key[1]} | {key[2]} | {r['runs']} | {r['out']} | {r['l2']:.3g} | {r['box']:.3g} "
              f"| {q} | {'–' if key[2] == 'off' else format(r['ratio'], '.3f')} "
              f"| {'–' if key[2] == 'off' else format(r['added'], '.2g')} | {r['classes']:,} |")


def classes(dirs):
    """The classes per form summed over the launches, per class and tree, and per ε."""
    totals = defaultdict(int)
    for cls, _stage, tree, _d, _re, _im, rs in launches(dirs):
        for (eps, form), run in rs.items():
            totals[(cls, tree, form)] += sum(run.classes)
            totals[(cls, eps, form)] += sum(run.classes)
    print("| class | tree or ε | S6 | 0.5:1 | radii | radii ÷ S6 |")
    print("| --- | --- | ---: | ---: | ---: | ---: |")
    for cls in sorted({k[0] for k in totals}):
        for part in TREE_ORDER + EPS:
            vals = [totals.get((cls, part, f), 0) for f in FORMS]
            if not any(vals):
                continue
            q = f"{vals[2] / vals[0]:.2f}" if vals[0] else "–"
            print(f"| {cls} | {part} | {vals[0]:,} | {vals[1]:,} | {vals[2]:,} | {q} |")


def cases(dirs):
    """Per case (summed over ε and the densities): each form's classes, and its worst ratio."""
    acc = defaultdict(lambda: [0, 0.0])
    keys = []
    for cls, _stage, tree, _d, re_, im, rs in launches(dirs):
        key = (cls, tree, re_, im)
        if key not in keys:
            keys.append(key)
        for (eps, form), run in rs.items():
            off = rs.get((eps, "off"))
            a = acc[key + (form,)]
            a[0] += sum(run.classes)
            if off is not None and form != "off":
                a[1] = max(a[1], ratio(run, off)[0])
    print("| class | tree | Re kD | Im kD | classes S6 | 0.5:1 | radii | ratio S6 | 0.5:1 | radii |")
    print("| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for key in keys:
        c = [acc[key + (f,)][0] for f in FORMS]
        q = [acc[key + (f,)][1] for f in FORMS]
        print(f"| {key[0]} | {key[1]} | {key[2]:g} | {key[3]:g} | {c[0]} | {c[1]} | {c[2]} | "
              + " | ".join(common.bold(f"{x:.3f}", x > RATIO) for x in q) + " |")


def ratios(dirs):
    """Every run above the 1.1 ratio: its errors and the form off's over ε, the classes by level."""
    print("| class | tree | density | Re kD | Im kD | ε | form | ℓ2 φ, ∇φ / ε | off | ratio | added / ε "
          "| classes by level |")
    print("| --- | --- | --- | ---: | ---: | --- | --- | --- | --- | ---: | ---: | --- |")
    for cls, _stage, tree, d, re_, im, rs in launches(dirs):
        for eps in EPS:
            off = rs.get((eps, "off"))
            if off is None:
                continue
            for form in FORMS:
                run = rs.get((eps, form))
                if run is None:
                    continue
                q, added = ratio(run, off)
                if q > RATIO:
                    print(f"| {cls} | {tree} | {d} | {re_:g} | {im:g} | {eps} | {form} | "
                          f"{run.l2[0]:.3g}, {run.l2[1]:.3g} | {off.l2[0]:.3g}, {off.l2[1]:.3g} | {q:.3f} | "
                          f"{added:.2g} | {' '.join(map(str, run.classes))} |")


def misses(dirs):
    """Every run outside ε or the 100 ε box."""
    print("| class | tree | density | Re kD | Im kD | ε | form | ℓ2 φ, ∇φ / ε | box φ, ∇φ / ε |")
    print("| --- | --- | --- | ---: | ---: | --- | --- | --- | --- |")
    for cls, _stage, tree, d, re_, im, rs in launches(dirs, ("w1", "grid", "real")):
        for (eps, form), run in sorted(rs.items()):
            if not run.within():
                print(f"| {cls} | {tree} | {d} | {re_:g} | {im:g} | {eps} | {form} | "
                      f"{run.l2[0]:.3g}, {run.l2[1]:.3g} | {run.box[0]:.3g}, {run.box[1]:.3g} |")


def real(dirs):
    """The real-k cases: per class and tree, the form on (the default) against off."""
    rows = defaultdict(lambda: {"runs": 0, "out": 0, "l2": 0.0, "box": 0.0, "above": 0, "ratio": 0.0,
                                "low": float("inf"), "classes": 0})
    for cls, _stage, tree, _d, _re, _im, rs in launches(dirs, ("real",)):
        for eps in EPS:
            on, off = rs.get((eps, "default")), rs.get((eps, "off"))
            if on is None or off is None:
                continue
            row = rows[(cls, tree)]
            q, _ = ratio(on, off)
            row["runs"] += 1
            row["out"] += 0 if on.within() else 1
            row["l2"] = max(row["l2"], max(on.l2))
            row["box"] = max(row["box"], max(on.box))
            row["above"] += 1 if q > RATIO else 0
            row["ratio"] = max(row["ratio"], q)
            row["low"] = min(row["low"], q)
            row["classes"] += sum(on.classes)
    print("| class | tree | runs | outside target | worst ℓ2 / ε | worst box / ε | above 1.1× off | ratio range "
          "| classes |")
    print("| --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |")
    for key in sorted(rows, key=lambda k: (k[0], TREE_ORDER.index(k[1]))):
        r = rows[key]
        print(f"| {key[0]} | {key[1]} | {r['runs']} | {r['out']} | {r['l2']:.3g} | {r['box']:.3g} | "
              f"{r['above']} | {r['low']:.3f}–{r['ratio']:.3f} | {r['classes']:,} |")


def also(dirs):
    """CH5.1c's second Also: W1 at ε/f per form, ℓ2 and box over ε."""
    print("| class | case | f | form | ℓ2 φ, ∇φ / ε | box φ, ∇φ / ε | classes by level |")
    print("| --- | --- | ---: | --- | --- | --- | --- |")
    for d in dirs:
        cls = class_of(d)
        for f in sorted(Path(d).glob("also-w1-*.md")):
            m = _ALSO.match(f.stem)
            if not m:
                continue
            for (eps, form), run in sorted(launch_runs(f).items(), key=lambda x: (["off"] + FORMS).index(x[0][1])
                                           if x[0][1] in ["off"] + FORMS else 9):
                print(f"| {cls} | W1 {m.group(1)} + {m.group(2)}i, {eps} | {m.group(4)} | {form} | "
                      f"{run.l2[0]:.3g}, {run.l2[1]:.3g} | {run.box[0]:.3g}, {run.box[1]:.3g} | "
                      f"{' '.join(map(str, run.classes))} |")


def times(dirs):
    """The times stage: per case, the build and evaluation of each launch, and radii over S6 (medians of two)."""
    acc = defaultdict(list)
    for d in dirs:
        cls = class_of(d)
        for f in sorted(Path(d).glob("times-*.md")):
            m = _TIMES.match(f.stem)
            if not m:
                continue
            run = next(iter(launch_runs(f).values()), None)
            if run is None:
                continue
            key = (cls, TREES[m.group(1)], float(m.group(2)), float(m.group(3)), m.group(4))
            acc[key + (m.group(6),)].append((run.build, run.evaluate, sum(run.classes)))
    print("| class | tree | k D | ε | classes S6, radii | build S6, radii s | evaluate S6, radii s | build ÷ | "
          "evaluate ÷ | sum ÷ |")
    print("| --- | --- | --- | --- | --- | --- | --- | ---: | ---: | ---: |")
    for key in sorted({k[:5] for k in acc}):
        s6, radii = acc.get(key + ("s6",), []), acc.get(key + ("radii",), [])
        if not s6 or not radii:
            continue

        def med(xs, i):
            v = sorted(x[i] for x in xs)
            return (v[(len(v) - 1) // 2] + v[len(v) // 2]) / 2

        b = (med(s6, 0), med(radii, 0))
        e = (med(s6, 1), med(radii, 1))
        print(f"| {key[0]} | {key[1]} | {key[2]:g} + {key[3]:g}i | {key[4]} | {s6[0][2]}, {radii[0][2]} | "
              f"{b[0]:.2f}, {b[1]:.2f} | {e[0]:.2f}, {e[1]:.2f} | {b[1] / b[0]:.3f} | {e[1] / e[0]:.3f} | "
              f"{(b[1] + e[1]) / (b[0] + e[0]):.3f} |")


def main():
    if len(sys.argv) < 3:
        print(__doc__)
        sys.exit(2)
    mode, dirs = sys.argv[1], sys.argv[2:]
    {"summary": summary, "classes": classes, "cases": cases, "ratios": ratios, "misses": misses,
     "real": real, "also": also, "times": times}[mode](dirs)


if __name__ == "__main__":
    main()
