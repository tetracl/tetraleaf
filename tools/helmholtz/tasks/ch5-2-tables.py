#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch5-2-tables.py: the tables of Helmholtz CH5.2's report
(tetraleaf-validate/results/helmholtz-ch5-2.md) from the outputs of tools/helmholtz/tasks/ch5-2-runs.sh.

    python3 tools/helmholtz/tasks/ch5-2-tables.py check <dir…>    # every launch read back: runs, reference
    python3 tools/helmholtz/tasks/ch5-2-tables.py summary <dir…>  # per class and tree: misses, worst, ratio
    python3 tools/helmholtz/tasks/ch5-2-tables.py ramp <dir…>     # the worst per Im kD (the term's ramp)
    python3 tools/helmholtz/tasks/ch5-2-tables.py density <dir…>  # the worst per tree and density, φ and ∇φ
    python3 tools/helmholtz/tasks/ch5-2-tables.py misses <dir…>   # every run outside ε or the 100 ε box
    python3 tools/helmholtz/tasks/ch5-2-tables.py worst <dir…>    # per class the three worst by ℓ2 and by box
    python3 tools/helmholtz/tasks/ch5-2-tables.py ratios <dir…>   # every run above the 1.1 ratio
    python3 tools/helmholtz/tasks/ch5-2-tables.py regimes <dir…>  # per case: the H levels and the classes
    python3 tools/helmholtz/tasks/ch5-2-tables.py all <dir…>      # the all-target ℓ2 beside the samples

Each <dir> holds one machine class's outputs and is named after it (`avx512`, `avx2`, `neon`: the root's
`runs/ch5-2/<class>` and its archive copy). Launches `weak-<tree>-<re>-<im>-<density>-<class>` and
`all-<tree>-<re>-<im>-constant-<class>` are read; each holds one run per (ε, form), the form `off` (the
diagonal form off, the ratio's reference) and `default` (the library's, S6's factor). ℓ2 is §9.1's relative
ℓ2 at the samples over ε, "all" the relative ℓ2 over the reference's targets over ε (every point where the
reference line says so: N ≤ 200,000, or the `all` stage), the box the worst box of the deepest level over
ε; within target: ℓ2 ≤ 1 and box ≤ 100 (proposal §9.1, D1). The ratio is the default's ℓ2 over the form
off's in the same launch and ε, the larger of φ's and ∇φ's; "added" the default's ℓ2 less the form off's
over ε, the larger of φ's and ∇φ's (the 1.1 ratio read with the added error ≤ 0.1 ε, as signed off at
CH5.1c2). Python 3.9 standard library only.
"""

import re
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

_CASE = re.compile(r"^(weak|all)-(w1|w2|w1-100000-n16|w2-100000|w3-1000000)-([0-9.]+)-([0-9.]+)-"
                   r"(random|constant)-(.+)$")
_FORM = re.compile(r", form (\S+)")
_PRUNED = re.compile(r"\s*\(\d+ pruned\)$")
_REFERENCE = re.compile(r"^Reference: the direct sum at (\d+) of (\d+) targets")
TREES = {"w1": "W1", "w2": "W2", "w1-100000-n16": "W1@16", "w2-100000": "W2 (10⁵)", "w3-1000000": "W3 (10⁶)"}
TREE_ORDER = ["W1", "W2", "W1@16", "W2 (10⁵)", "W3 (10⁶)"]
CLASS_ORDER = ["AVX-512", "AVX2", "NEON"]
EPS = ["1e-3", "1e-4", "1e-5", "1e-6", "1e-7", "1e-8"]
RATIO = 1.1
ADDED = 0.1


def class_of(d):
    """The class of a directory, from its name (`runs/ch5-2/<class>`: `avx512`, `avx2`, `neon`)."""
    return {"avx512": "AVX-512", "avx2": "AVX2", "neon": "NEON"}.get(Path(d).name, Path(d).name)


def form_of(label):
    """The run's diagonal setting from its label (`, form off`), `default` where none is named."""
    m = _FORM.search(_PRUNED.sub("", label))
    return m.group(1) if m else "default"


def reference(path):
    """(targets of the reference, N) from the output's reference line, or None."""
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        m = _REFERENCE.match(line)
        if m:
            return int(m.group(1)), int(m.group(2))
    return None


class Run:
    """One run of a launch: its ε, form, ℓ2, all-target ℓ2 and box over ε, regimes and classes."""

    def __init__(self, r, regimes, classes):
        self.eps = r.eps
        self.form = form_of(r.label)
        e = float(r.eps)
        self.l2 = [x / e for x in r.s91]
        self.all = [None if x is None else x / e for x in r.all]
        self.box = r.worst
        label = _PRUNED.sub("", r.label)
        self.regimes = regimes.get(label, "")
        self.classes = classes.get(label, [])
        self.degrees = r.p

    def within(self):
        return max(self.l2) <= 1.0 and max(self.box) <= 100.0


class Launch:
    """One launch: its class, stage, tree, density, k, reference and runs {(ε, form): Run}."""

    def __init__(self, cls, path, m):
        self.cls = cls
        self.path = path
        self.stage = m.group(1)
        self.tree = TREES[m.group(2)]
        self.re = float(m.group(3))
        self.im = float(m.group(4))
        self.im_text = m.group(4)
        self.density = m.group(5)
        self.reference = reference(path)
        regimes = common.boxes_regimes(path)
        classes = common.boxes_classes(path)
        self.runs = {(r.eps, form_of(r.label)): Run(r, regimes, classes) for r in common.boxes_runs(path)}

    def full(self):
        """Whether the reference covers every point (the all-target ℓ2)."""
        return self.reference is not None and self.reference[0] == self.reference[1]

    def k(self):
        return f"{self.re:g} + {self.im_text}i"


def launches(dirs, stages=("weak",)):
    out = []
    for d in dirs:
        cls = class_of(d)
        for f in sorted(Path(d).glob("*.md")):
            m = _CASE.match(f.stem)
            if m and m.group(1) in stages:
                out.append(Launch(cls, f, m))
    return sorted(out, key=lambda x: (CLASS_ORDER.index(x.cls) if x.cls in CLASS_ORDER else 9,
                                      TREE_ORDER.index(x.tree), x.density, x.re, x.im))


def ratio(run, off):
    """(the larger ratio of φ and ∇φ over the form off, the larger added error over ε)."""
    ratios = [a / b if b > 0 else float("inf") for a, b in zip(run.l2, off.l2)]
    return max(ratios), max(a - b for a, b in zip(run.l2, off.l2))


def check(dirs):
    """Every launch read back: 12 runs (six ε, two forms), a reference line, regimes per run."""
    bad = 0
    count = defaultdict(int)
    for d in dirs:
        for f in sorted(Path(d).glob("*.md")):
            if not _CASE.match(f.stem):
                if not f.stem.startswith("smoke"):
                    print(f"unread: {f}")
                continue
    for x in launches(dirs, ("weak", "all")):
        count[(x.cls, x.stage)] += 1
        problems = []
        if len(x.runs) != 12:
            problems.append(f"{len(x.runs)} runs")
        if x.reference is None:
            problems.append("no reference line")
        if any(not r.regimes for r in x.runs.values()):
            problems.append("a run without regimes")
        if x.stage == "all" and not x.full():
            problems.append("reference not at every point")
        if problems:
            bad += 1
            print(f"{x.path}: {', '.join(problems)}")
    for key in sorted(count):
        print(f"{key[0]} {key[1]}: {count[key]} launches")
    print(f"{bad} launches with problems")
    return bad


def summary(dirs):
    rows = defaultdict(lambda: {"runs": 0, "out": 0, "l2": 0.0, "box": 0.0, "above": 0, "ratio": 0.0,
                                "added": 0.0, "h": 0, "classes": 0})
    for x in launches(dirs):
        for (eps, form), run in x.runs.items():
            if form != "default":
                continue
            row = rows[(x.cls, x.tree)]
            row["runs"] += 1
            row["out"] += 0 if run.within() else 1
            row["l2"] = max(row["l2"], max(run.l2))
            row["box"] = max(row["box"], max(run.box))
            row["h"] += 1 if "H" in run.regimes else 0
            row["classes"] += sum(run.classes)
            off = x.runs.get((eps, "off"))
            if off is not None:
                q, added = ratio(run, off)
                row["above"] += 1 if q > RATIO and added > ADDED else 0
                row["ratio"] = max(row["ratio"], q)
                row["added"] = max(row["added"], added)
    print("| class | tree | runs | outside target | worst ℓ2 / ε | worst box / ε | runs with an H level "
          "| classes | largest ratio to off | largest added / ε | above 1.1× and 0.1 ε |")
    print("| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for key in sorted(rows, key=lambda k: (CLASS_ORDER.index(k[0]), TREE_ORDER.index(k[1]))):
        r = rows[key]
        print(f"| {key[0]} | {key[1]} | {r['runs']} | {r['out']} | {r['l2']:.3g} | {r['box']:.3g} | {r['h']} "
              f"| {r['classes']:,} | {r['ratio']:.3f} | {r['added']:.2g} | {r['above']} |")


def ramp(dirs):
    """The default's worst ℓ2 and box per class and Im kD, over every tree, Re kD, density and ε."""
    rows = defaultdict(lambda: {"runs": 0, "out": 0, "l2": 0.0, "box": 0.0, "where": ""})
    for x in launches(dirs):
        for (eps, form), run in x.runs.items():
            if form != "default":
                continue
            row = rows[(x.cls, x.im)]
            row["runs"] += 1
            row["out"] += 0 if run.within() else 1
            if max(run.l2) > row["l2"]:
                row["l2"] = max(run.l2)
                row["where"] = f"{x.tree} {x.k()}, {x.density}, {eps}"
            row["box"] = max(row["box"], max(run.box))
    print("| class | Im kD | runs | outside target | worst ℓ2 / ε | where | worst box / ε |")
    print("| --- | ---: | ---: | ---: | ---: | --- | ---: |")
    for key in sorted(rows, key=lambda k: (CLASS_ORDER.index(k[0]), k[1])):
        r = rows[key]
        print(f"| {key[0]} | {key[1]:g} | {r['runs']} | {r['out']} | {r['l2']:.3g} | {r['where']} "
              f"| {r['box']:.3g} |")


def density(dirs):
    """The default's worst φ and ∇φ (ℓ2 over ε) and box per tree and density, over the classes."""
    rows = defaultdict(lambda: [0.0, 0.0, 0.0, 0])
    for x in launches(dirs):
        for (_eps, form), run in x.runs.items():
            if form != "default":
                continue
            r = rows[(x.tree, x.density)]
            r[0] = max(r[0], run.l2[0])
            r[1] = max(r[1], run.l2[1])
            r[2] = max(r[2], max(run.box))
            r[3] += 1
    print("| tree | density | runs | worst φ ℓ2 / ε | worst ∇φ ℓ2 / ε | worst box / ε |")
    print("| --- | --- | ---: | ---: | ---: | ---: |")
    for key in sorted(rows, key=lambda k: (TREE_ORDER.index(k[0]), k[1])):
        r = rows[key]
        print(f"| {key[0]} | {key[1]} | {r[3]} | {r[0]:.3g} | {r[1]:.3g} | {r[2]:.3g} |")


def misses(dirs):
    print("| class | tree | k | density | ε | form | ℓ2 / ε (φ, ∇φ) | box / ε (φ, ∇φ) | regimes |")
    print("| --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    n = 0
    for x in launches(dirs, ("weak", "all")):
        for (eps, form), run in sorted(x.runs.items()):
            if run.within():
                continue
            n += 1
            print(f"| {x.cls} | {x.tree} | {x.k()} | {x.density} | {eps} | {form} "
                  f"| {run.l2[0]:.3g}, {run.l2[1]:.3g} | {run.box[0]:.3g}, {run.box[1]:.3g} | {run.regimes} |")
    print(f"\n{n} runs outside target")


def worst(dirs, top=3):
    """Per class the default's `top` worst runs by ℓ2 and by box, over every tree, k, density and ε."""
    rows = defaultdict(list)
    for x in launches(dirs):
        for (eps, form), run in x.runs.items():
            if form == "default":
                rows[x.cls].append((x, eps, run))
    print("| class | by | tree | k | density | ε | ℓ2 / ε (φ, ∇φ) | box / ε (φ, ∇φ) | regimes |")
    print("| --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    for cls in sorted(rows, key=lambda c: CLASS_ORDER.index(c) if c in CLASS_ORDER else 9):
        for by, key in (("ℓ2", lambda t: max(t[2].l2)), ("box", lambda t: max(t[2].box))):
            for x, eps, run in sorted(rows[cls], key=key, reverse=True)[:top]:
                print(f"| {cls} | {by} | {x.tree} | {x.k()} | {x.density} | {eps} "
                      f"| {run.l2[0]:.3g}, {run.l2[1]:.3g} | {run.box[0]:.3g}, {run.box[1]:.3g} | {run.regimes} |")


def ratios(dirs):
    print("| class | tree | k | density | ε | ratio | added / ε | ℓ2 / ε | off ℓ2 / ε | classes |")
    print("| --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: |")
    n = above = 0
    for x in launches(dirs):
        for eps in EPS:
            run, off = x.runs.get((eps, "default")), x.runs.get((eps, "off"))
            if run is None or off is None:
                continue
            q, added = ratio(run, off)
            if q <= RATIO:
                continue
            n += 1
            above += 1 if added > ADDED else 0
            print(f"| {x.cls} | {x.tree} | {x.k()} | {x.density} | {eps} | {q:.3f} | {added:.2g} "
                  f"| {max(run.l2):.3g} | {max(off.l2):.3g} | {sum(run.classes)} |")
    print(f"\n{n} runs above 1.1× the form off; {above} of them add more than {ADDED} ε")


def regimes(dirs):
    """Per tree and k (the random density, the first class): the default's regimes and classes at 10⁻³,
    10⁻⁶ and 10⁻⁸."""
    shown = set()
    print("| tree | k | 1e-3 regimes, classes | 1e-6 regimes, classes | 1e-8 regimes, classes |")
    print("| --- | --- | --- | --- | --- |")
    for x in launches(dirs):
        if x.density != "random" or (x.tree, x.re, x.im) in shown:
            continue
        shown.add((x.tree, x.re, x.im))
        cells = []
        for eps in ("1e-3", "1e-6", "1e-8"):
            run = x.runs.get((eps, "default"))
            cells.append("–" if run is None else f"{run.regimes}, {sum(run.classes)}")
        print(f"| {x.tree} | {x.k()} | " + " | ".join(cells) + " |")


def all_targets(dirs):
    """The constant density's all-target ℓ2 beside the samples, where the reference covers every point."""
    print("| class | stage | tree | k | ε | samples φ, ∇φ / ε | all φ, ∇φ / ε | all ÷ samples (∇φ) |")
    print("| --- | --- | --- | --- | --- | --- | --- | ---: |")
    worst = defaultdict(lambda: [0.0, 0.0, 0.0])
    for x in launches(dirs, ("weak", "all")):
        if x.density != "constant" or not x.full():
            continue
        for eps in EPS:
            run = x.runs.get((eps, "default"))
            if run is None or None in run.all:
                continue
            q = run.all[1] / run.l2[1] if run.l2[1] > 0 else float("inf")
            w = worst[(x.cls, x.tree)]
            w[0] = max(w[0], max(run.l2))
            w[1] = max(w[1], max(run.all))
            w[2] = max(w[2], q)
            if x.stage == "all" or max(run.all) > 0.5:
                print(f"| {x.cls} | {x.stage} | {x.tree} | {x.k()} | {eps} | {run.l2[0]:.3g}, {run.l2[1]:.3g} "
                      f"| {run.all[0]:.3g}, {run.all[1]:.3g} | {q:.2f} |")
    print("\n| class | tree | worst samples / ε | worst all / ε | largest all ÷ samples (∇φ) |")
    print("| --- | --- | ---: | ---: | ---: |")
    for key in sorted(worst, key=lambda k: (CLASS_ORDER.index(k[0]), TREE_ORDER.index(k[1]))):
        w = worst[key]
        print(f"| {key[0]} | {key[1]} | {w[0]:.3g} | {w[1]:.3g} | {w[2]:.2f} |")


MODES = {"summary": summary, "ramp": ramp, "density": density, "misses": misses, "worst": worst,
         "ratios": ratios, "regimes": regimes, "all": all_targets}


def main(argv):
    if len(argv) < 3 or (argv[1] not in MODES and argv[1] != "check"):
        print(__doc__)
        return 2
    if argv[1] == "check":
        return 1 if check(argv[2:]) else 0
    MODES[argv[1]](argv[2:])
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
