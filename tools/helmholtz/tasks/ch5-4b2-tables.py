#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch5-4b2-tables.py: the tables of Helmholtz CH5.4b2's report
(tetraleaf-validate/results/helmholtz-ch5-4b2.md) from the outputs of tools/helmholtz/tasks/ch5-4-runs.sh's
stages `window`, `ends`, `random`, `ch51b`, `weak` and `time` (docs/helmholtz/tasks/CH5.4b2.md).

    python3 tools/helmholtz/tasks/ch5-4b2-tables.py summary <dir…>   # per class, stage, tree, density, rule, form
    python3 tools/helmholtz/tasks/ch5-4b2-tables.py misses <dir…>    # every run outside target at the samples
    python3 tools/helmholtz/tasks/ch5-4b2-tables.py alltargets <dir…>  # runs whose all-target ℓ2 exceeds ε
    python3 tools/helmholtz/tasks/ch5-4b2-tables.py form <dir…>      # the form's added error (off, then at ε_l)
    python3 tools/helmholtz/tasks/ch5-4b2-tables.py byim <dir…>      # per Im kD: the candidate's worst (the range)
    python3 tools/helmholtz/tasks/ch5-4b2-tables.py pairs <dir…>     # per case: OLD against CAND, worst and degrees
    python3 tools/helmholtz/tasks/ch5-4b2-tables.py time <dir…>      # A B B A: CAND over OLD, build and evaluate
    python3 tools/helmholtz/tasks/ch5-4b2-tables.py selftest

Each <dir> holds one machine class's outputs and is named after it (`avx512`, `avx2`, `neon`). A launch
is `<stage>-<tree>-<re>-<im>[-<density>]-<rule>[-<form>][-<ε>-<a|b>]-<class>`: the tree a tag of
ch5-4-runs.sh (`w1`, `w1-100000-n16`, `w2`, `w2-100000`, `w2-100000x100`, `w3-1000000`), the density
`random` where it is not the constant one, the rule a `--complex` value with `:` and `,` as `_` (OLD
`scaled_12_0.1_100`, CAND `norm_12_0.1_100_<s>_<n>`), the form the launch's `--diagonal` (`fmm`, `level`,
`off_level`). Each run row is one form, from its label: `off`, `level`, `fmm` (", form …") or `own` (none:
the binary's). ℓ2 is §9.1's relative ℓ2 at the samples over ε (the larger of φ's and ∇φ's), the box the
worst box of the deepest level over ε; within target: ℓ2 ≤ 1 and box ≤ 100 (proposal §9.1, D1's range).
"all" is the ℓ2 over all the reference's targets (B19's measure, reported, not gated). Python 3.9
standard library only.
"""

import math
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

_LAUNCH = re.compile(
    r"^(window|ends|random|ch51b|weak|time)-(w1-100000-n16|w2-100000x100|w2-100000|w3-1000000|w1|w2)-"
    r"([0-9.]+)-([0-9.]+)(?:-(random|constant))?-((?:scaled|norm|default)[^-]*)"
    r"(?:-(fmm|level|off_level))?(?:-(1e-[0-9]+)-([ab]))?-([^-]+)$")
TREES = {"w1": "W1", "w1-100000-n16": "W1@16", "w2": "W2", "w2-100000": "W2 10⁵", "w2-100000x100": "W2x100 10⁵",
         "w3-1000000": "W3 10⁶"}
CLASSES = {"avx512": "AVX-512", "avx2": "AVX2", "neon": "NEON"}


class Launch:
    """One launch's name, parsed."""

    def __init__(self, m, cls, path):
        self.stage, self.tree = m.group(1), TREES[m.group(2)]
        self.re, self.im = float(m.group(3)), float(m.group(4))
        self.density = m.group(5) or "constant"
        self.rule = rule_name(m.group(6))
        self.form = m.group(7) or ""
        self.eps, self.order = m.group(8), m.group(9)
        self.cls, self.path = cls, path


def rule_name(tag):
    """`OLD` (CH5_1B_COMPLEX), `CAND` (the model's term) or the tag itself."""
    if tag == "scaled_12_0.1_100":
        return "OLD"
    if tag.startswith("norm_12_0.1_100_1.1547005"):
        return "CAND"
    return tag


def parse(name, cls="native", path=None):
    """The launch of a file stem, or None."""
    m = _LAUNCH.match(name)
    return Launch(m, cls, path) if m else None


def launches(dirs, stages=None):
    out = []
    for d in dirs:
        cls = CLASSES.get(Path(d).name, Path(d).name)
        for f in sorted(Path(d).glob("*.md")):
            launch = parse(f.stem, cls, f)
            if launch and (stages is None or launch.stage in stages):
                out.append(launch)
    return out


def form_of(label):
    for form in ("off", "level", "fmm"):
        if f", form {form}" in label:
            return form
    return "own"


def rows(launch):
    """[(form, ε, ℓ2 / ε, box / ε, all / ε, degrees, build + evaluate)] of a launch's runs."""
    out = []
    for r in common.boxes_runs(launch.path):
        if r.eps is None:
            continue
        e = float(r.eps)
        alls = [x for x in r.all if x is not None]
        out.append((form_of(r.label), r.eps, max(r.s91) / e, max(r.worst), max(alls) / e if alls else math.nan,
                    r.p, r.build + r.evaluate))
    return out


def within(l2, box):
    return l2 <= 1 and box <= 100


def summary(dirs):
    """Per class, stage, tree, density, rule and form: launches, runs, runs outside target, the worst ℓ2
    and box, the worst all-target ℓ2 and how many runs exceed ε over all targets."""
    groups = {}
    for launch in launches(dirs):
        if launch.stage == "time":
            continue
        for form, e, l2, box, alle, _, _ in rows(launch):
            g = groups.setdefault((launch.cls, launch.stage, launch.tree, launch.density, launch.rule, form),
                                  [set(), 0, 0, 0.0, 0.0, 0.0, 0])
            g[0].add(launch.path)
            g[1] += 1
            g[2] += not within(l2, box)
            g[3], g[4] = max(g[3], l2), max(g[4], box)
            if not math.isnan(alle):
                g[5] = max(g[5], alle)
                g[6] += alle > 1
    print("| class | stage | tree | density | rule | form | launches | runs | outside | worst ℓ2 / ε | "
          "worst box / ε | worst all / ε | all > ε |")
    print("| --- | --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for (cls, stage, tree, dens, rule, form), g in sorted(groups.items()):
        print(f"| {cls} | {stage} | {tree} | {dens} | {rule} | {form} | {len(g[0])} | {g[1]} | "
              f"{common.bold(str(g[2]), g[2] > 0)} | {common.bold(f'{g[3]:.3g}', g[3] > 1)} | "
              f"{common.bold(f'{g[4]:.3g}', g[4] > 100)} | {g[5]:.3g} | {g[6]} |")


def misses(dirs, all_targets=False):
    """Every run outside target at the samples (or, with `all_targets`, above ε over all targets)."""
    print("| class | stage | tree | density | Re kD | Im kD | rule | form | ε | ℓ2 / ε | box / ε | all / ε | p |")
    print("| --- | --- | --- | --- | ---: | ---: | --- | --- | --- | ---: | ---: | ---: | --- |")
    for launch in launches(dirs):
        if launch.stage == "time":
            continue
        for form, e, l2, box, alle, p, _ in rows(launch):
            if (alle > 1) if all_targets else not within(l2, box):
                print(f"| {launch.cls} | {launch.stage} | {launch.tree} | {launch.density} | {launch.re:g} | "
                      f"{launch.im:g} | {launch.rule} | {form} | {e} | {l2:.3g} | {box:.3g} | {alle:.3g} | {p} |")


def form(dirs):
    """The diagonal form's added error (review A19) per launch that ran the form off and at ε_l: per class,
    stage, tree and rule, the runs, those above both of CH5.1c2's readings of the 1.1 ratio (ratio > 1.1 and
    added > 0.1 ε), the worst added ℓ2 / ε and ratio."""
    groups = {}
    for launch in launches(dirs):
        if launch.form != "off_level":
            continue
        by = {}
        for f, e, l2, _, _, _, _ in rows(launch):
            by.setdefault(e, {})[f] = l2
        g = groups.setdefault((launch.cls, launch.stage, launch.tree, launch.rule), [0, 0, -math.inf, 0.0])
        for v in by.values():
            if "off" not in v or "level" not in v:
                continue
            added = v["level"] - v["off"]
            ratio = v["level"] / v["off"] if v["off"] > 0 else math.inf
            g[0] += 1
            g[1] += ratio > 1.1 and added > 0.1
            g[2], g[3] = max(g[2], added), max(g[3], ratio)
    print("| class | stage | tree | rule | runs | above 1.1× and 0.1 ε | worst added / ε | worst ratio |")
    print("| --- | --- | --- | --- | ---: | ---: | ---: | ---: |")
    for (cls, stage, tree, rule), g in sorted(groups.items()):
        print(f"| {cls} | {stage} | {tree} | {rule} | {g[0]} | {common.bold(str(g[1]), g[1] > 0)} | "
              f"{common.bold(f'{g[2]:.3g}', g[2] > 0.1)} | {g[3]:.3g} |")


def byim(dirs):
    """Per Im kD: the candidate's runs (its form at ε_l, or `level` rows of `off_level` launches) over every
    stage, tree and class, those outside target, the worst ℓ2 and box, and where."""
    groups = {}
    for launch in launches(dirs):
        if launch.stage == "time" or launch.rule != "CAND":
            continue
        for f, e, l2, box, _, _, _ in rows(launch):
            if f != "level":
                continue
            g = groups.setdefault(launch.im, [0, 0, 0.0, 0.0, ""])
            g[0] += 1
            g[1] += not within(l2, box)
            if l2 > g[2]:
                g[2] = l2
                g[4] = f"{launch.cls} {launch.stage} {launch.tree} {launch.density} {launch.re:g}, {e}"
            g[3] = max(g[3], box)
    print("| Im kD | runs | outside | worst ℓ2 / ε | at | worst box / ε |")
    print("| ---: | ---: | ---: | ---: | --- | ---: |")
    for im, g in sorted(groups.items()):
        print(f"| {im:g} | {g[0]} | {common.bold(str(g[1]), g[1] > 0)} | {common.bold(f'{g[2]:.3g}', g[2] > 1)} | "
              f"{g[4]} | {common.bold(f'{g[3]:.3g}', g[3] > 100)} |")


def pairs(dirs):
    """Per class, stage, tree and density: OLD (the form at ε) against CAND (at ε_l) case by case, the
    worst ℓ2 and box of each over the six ε, and the cases where CAND's worst ℓ2 is the larger by more than
    10 % and 0.1 ε."""
    by = {}
    for launch in launches(dirs, ("ends", "random")):
        w = [(l2, box) for _, _, l2, box, _, _, _ in rows(launch)]
        if w:
            key = (launch.cls, launch.stage, launch.tree, launch.density, launch.re, launch.im)
            by.setdefault(key, {})[launch.rule] = (max(x[0] for x in w), max(x[1] for x in w))
    groups = {}
    for (cls, stage, tree, dens, re_, im), v in by.items():
        if "OLD" not in v or "CAND" not in v:
            continue
        g = groups.setdefault((cls, stage, tree, dens), [0, 0.0, 0.0, 0.0, 0.0, []])
        g[0] += 1
        g[1], g[2] = max(g[1], v["OLD"][0]), max(g[2], v["OLD"][1])
        g[3], g[4] = max(g[3], v["CAND"][0]), max(g[4], v["CAND"][1])
        if v["CAND"][0] > 1.1 * v["OLD"][0] and v["CAND"][0] - v["OLD"][0] > 0.1:
            g[5].append(f"{re_:g} + {im:g}i")
    print("| class | stage | tree | density | cases | OLD worst ℓ2 / ε | box | CAND worst ℓ2 / ε | box | "
          "CAND larger |")
    print("| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- |")
    for (cls, stage, tree, dens), g in sorted(groups.items()):
        print(f"| {cls} | {stage} | {tree} | {dens} | {g[0]} | {common.bold(f'{g[1]:.3g}', g[1] > 1)} | "
              f"{common.bold(f'{g[2]:.3g}', g[2] > 100)} | {common.bold(f'{g[3]:.3g}', g[3] > 1)} | "
              f"{common.bold(f'{g[4]:.3g}', g[4] > 100)} | {', '.join(g[5]) or '–'} |")


def time(dirs):
    """The cost (B26): per class, case and ε, build plus one evaluation of CAND over OLD from the A B B A
    launches (each the mean of its two), then the geometric mean per class and ε; and the build and the
    evaluation apart."""
    t = {}
    for launch in launches(dirs, ("time",)):
        r = common.boxes_run(launch.path)
        if r is None:
            continue
        key = (launch.cls, launch.re, launch.im, launch.eps)
        t.setdefault(key, {}).setdefault(launch.rule, []).append((r.build, r.evaluate))
    ratios = {}
    print("| class | Re kD | Im kD | ε | OLD build, evaluate s | CAND build, evaluate s | CAND / OLD |")
    print("| --- | ---: | ---: | --- | --- | --- | ---: |")
    for (cls, re_, im, e), v in sorted(t.items()):
        if len(v.get("OLD", [])) != 2 or len(v.get("CAND", [])) != 2:
            continue
        o = [sum(x[i] for x in v["OLD"]) / 2 for i in (0, 1)]
        c = [sum(x[i] for x in v["CAND"]) / 2 for i in (0, 1)]
        ratio = (c[0] + c[1]) / (o[0] + o[1])
        ratios.setdefault((cls, e), []).append((ratio, c[0] / o[0], c[1] / o[1]))
        print(f"| {cls} | {re_:g} | {im:g} | {e} | {o[0]:.2f}, {o[1]:.2f} | {c[0]:.2f}, {c[1]:.2f} | {ratio:.3f} |")
    print()
    print("| class | ε | cases | CAND / OLD: geometric mean | smallest | largest | build | evaluate |")
    print("| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |")
    for (cls, e), g in sorted(ratios.items()):
        tot = [x[0] for x in g]
        print(f"| {cls} | {e} | {len(g)} | {common.gmean(tot):.3f} | {min(tot):.3f} | {max(tot):.3f} | "
              f"{common.gmean([x[1] for x in g]):.3f} | {common.gmean([x[2] for x in g]):.3f} |")


def selftest():
    cand = "norm_12_0.1_100_1.1547005383792515_0.5773502691896258"
    a = parse(f"ends-w1-100000-n16-500-2.5-{cand}-level-avx2")
    assert (a.stage, a.tree, a.re, a.im, a.density, a.rule, a.form, a.eps) == \
        ("ends", "W1@16", 500.0, 2.5, "constant", "CAND", "level", None)
    b = parse("time-w1-100-5-random-scaled_12_0.1_100-fmm-1e-3-a-neon")
    assert (b.stage, b.density, b.rule, b.form, b.eps, b.order) == ("time", "random", "OLD", "fmm", "1e-3", "a")
    c = parse(f"weak-w3-1000000-30-0.1-constant-{cand}-off_level-avx512")
    assert (c.tree, c.density, c.form, c.re, c.im) == ("W3 10⁶", "constant", "off_level", 30.0, 0.1)
    d = parse(f"ch51b-w2-100000x100-300-30-{cand}-level-neon")
    assert (d.tree, d.rule) == ("W2x100 10⁵", "CAND")
    e = parse(f"window-w1-200-10-{cand}-off_level-avx2")
    assert (e.stage, e.form) == ("window", "off_level")
    assert parse("need-w1-100-3-default-avx512") is None
    assert form_of("ε = 1e-5, defaults, complex norm 1, form level") == "level"
    assert form_of("ε = 1e-5, defaults, complex norm 1, form fmm") == "fmm"
    assert form_of("ε = 1e-5, defaults") == "own"
    assert within(1.0, 100.0) and not within(1.01, 1.0) and not within(0.1, 101.0)
    print("ch5-4b2-tables.py selftest: ok")


def main():
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit(2)
    mode, args = sys.argv[1], sys.argv[2:]
    if mode == "selftest":
        selftest()
    elif mode == "summary":
        summary(args)
    elif mode == "misses":
        misses(args)
    elif mode == "alltargets":
        misses(args, all_targets=True)
    elif mode == "form":
        form(args)
    elif mode == "byim":
        byim(args)
    elif mode == "pairs":
        pairs(args)
    elif mode == "time":
        time(args)
    else:
        print(__doc__)
        sys.exit(2)


if __name__ == "__main__":
    main()
