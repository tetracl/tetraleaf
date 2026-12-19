#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch5-4-tables.py: the tables of Helmholtz CH5.4's reports
(tetraleaf-validate/results/helmholtz-ch5-4a.md) from the outputs of tools/helmholtz/tasks/ch5-4-runs.sh.

    python3 tools/helmholtz/tasks/ch5-4-tables.py need [--candidate <rule>] <dir…>  # least f per case
    python3 tools/helmholtz/tasks/ch5-4-tables.py summary <dir…>   # per class, tree and rule: misses, worst
    python3 tools/helmholtz/tasks/ch5-4-tables.py window <rule> <dir…>  # per case: the default and <rule>
    python3 tools/helmholtz/tasks/ch5-4-tables.py misses <dir…>    # every run outside ε or the 100 ε box
    python3 tools/helmholtz/tasks/ch5-4-tables.py degrees <rule> <dir…>  # degrees at 10⁻⁵, default and <rule>
    python3 tools/helmholtz/tasks/ch5-4-tables.py scans <rule> <dir…>    # the scans' needed − p per level
    python3 tools/helmholtz/tasks/ch5-4-tables.py cost <base> <rule> <dir…>  # build + evaluate, indicative
    python3 tools/helmholtz/tasks/ch5-4-tables.py form <dir…>      # the diagonal form's added error (CH5.4b1)
    python3 tools/helmholtz/tasks/ch5-4-tables.py classes <dir…>   # the form's classes by level, at ε and ε_l
    python3 tools/helmholtz/tasks/ch5-4-tables.py alltargets <dir…>  # ℓ2 over all the reference's targets
    python3 tools/helmholtz/tasks/ch5-4-tables.py formcost <dir…>  # build + evaluate, the form on over off

Helmholtz CH5.4b1: a launch name may end its rule part with the form's runs (`-level`: the form's classes
at ε_l; `-off_level`: the form off, then at ε_l; `-offon`: the form off, then the setting's own, at ε), and
the stages `form` and `f1000` are read too. Each run row is one form: `off` (", form off" in its label),
`level` (", form level") or `eps` (neither: the classes at the FMM's ε). `--form off|eps|level` before the
directories (default `eps`) makes `need`, `summary`, `window`, `misses`, `degrees` and `cost` read that form's
rows only, from the launches that ran it.

Each <dir> holds one machine class's outputs and is named after it (`avx512`, `avx2`, `neon`). Launches
are `<stage>-<tree>-<re>-<im>-<rule>-<class>`: the rule `default`, `f<f>` (every level and the waves at
ε / f) or a `--complex` value with `:` and `,` as `_` (`norm_12_0.1_100_1.1547005_0.57735027`). ℓ2 is
§9.1's relative ℓ2 at the samples over ε (the larger of φ's and ∇φ's), the box the worst box of the
deepest level over ε. Within target: ℓ2 ≤ 1 and box ≤ 100 (proposal §9.1, D1's range). <rule> is a
launch-name rule part. Python 3.9 standard library only.
"""

import math
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

_LAUNCH = re.compile(r"^(need|window|smoke|form|f1000)-(w1-100000-n16|w1)-([0-9.]+)-([0-9.]+)-([^-]+)"
                     r"(?:-(level|off_level|offon))?-([^-]+)$")
FORMS = {None: ("eps",), "level": ("level",), "off_level": ("off", "level"), "offon": ("off", "eps")}
_SCAN = re.compile(r"^scans-w1-100000-n16-([0-9.]+)-([0-9.]+)-")
TREES = {"w1": "W1", "w1-100000-n16": "W1@16"}
EPS = ["1e-3", "1e-4", "1e-5", "1e-6", "1e-7", "1e-8"]
A0 = math.sqrt(3) / 2  # a₀ / D: the domain's circumradius over its side


def class_of(d):
    """The class of a directory, from its name (`avx512`, `avx2`, `neon`)."""
    return {"avx512": "AVX-512", "avx2": "AVX2", "neon": "NEON"}.get(Path(d).name, Path(d).name)


def scale(rule, re_kd, im_kd):
    """The tightening S of a rule at (Re kD, Im kD), on the coarsest damping (c₂ not applied): the
    default's ramp min(100, max(1, 12 Im(k) a₀)), f for `f<f>`, and `ComplexTerm::scale_at` for a
    `scaled_…` or `norm_…` rule."""
    im_a0, abs_a0 = im_kd * A0, math.hypot(re_kd, im_kd) * A0
    if rule == "default":
        c, cap, norm = 12.0, 100.0, None
    elif rule.startswith("f"):
        return float(rule[1:])
    else:
        kind, *v = rule.split("_")
        v = [float(x) for x in v]
        c, cap = v[0], v[2]
        norm = (v[3], v[4]) if kind == "norm" else None
    s = min(max(1.0, c * im_a0), max(cap, 1.0))
    if norm:
        s = max(s, max(1.0, min(math.exp(norm[0] * im_a0), norm[1] * abs_a0)))
    return s


def model(re_kd, im_kd):
    """The model's need min(e^{Im kD}, |k|D/2) (review 2026-12-06, M28)."""
    return min(math.exp(im_kd), math.hypot(re_kd, im_kd) / 2)


FORM = "eps"  # the form whose rows the modes read (`--form`)


def form_of(label):
    """The form of a run row from its label: `off`, `level` or `eps`."""
    if ", form off" in label:
        return "off"
    if ", form level" in label:
        return "level"
    return "eps"


def launches(dirs, stages=("need", "window"), form=None):
    """[(class, tree, re, im, rule, path)]: every launch of the stages in the directories that ran
    `form`'s rows (default FORM)."""
    form = form or FORM
    out = []
    for d in dirs:
        cls = class_of(d)
        for f in sorted(Path(d).glob("*.md")):
            m = _LAUNCH.match(f.stem)
            if m and m.group(1) in stages and form in FORMS[m.group(6)]:
                out.append((cls, TREES[m.group(2)], float(m.group(3)), float(m.group(4)), m.group(5), f))
    return out


def runs(path, form=None):
    """{ε: (ℓ2 φ / ε, ℓ2 ∇φ / ε, box φ / ε, box ∇φ / ε, degrees, label)} of one launch's rows of `form`
    (default FORM)."""
    form = form or FORM
    out = {}
    for r in common.boxes_runs(path):
        if form_of(r.label) != form:
            continue
        e = float(r.eps)
        out[r.eps] = (r.s91[0] / e, r.s91[1] / e, r.worst[0], r.worst[1], r.p, r.label)
    return out


def within(v, margin=1.0):
    """Within target (ℓ2 ≤ 1, box ≤ 100), or within `margin` of it (ℓ2 ≤ margin, box ≤ 100 margin)."""
    return max(v[0], v[1]) <= margin and max(v[2], v[3]) <= 100 * margin


def worst(rs):
    """(ℓ2, box, the ε of the largest of ℓ2 and box / 100) over a launch's runs, or None."""
    if not rs:
        return None
    l2 = max(max(v[0], v[1]) for v in rs.values())
    bx = max(max(v[2], v[3]) for v in rs.values())
    at = max(rs, key=lambda e: max(rs[e][0], rs[e][1], rs[e][2] / 100, rs[e][3] / 100))
    return l2, bx, at, len(rs)


def cell(w):
    if w is None:
        return "–"
    l2, bx, at, n = w
    short = "" if n == len(EPS) else f" [{n} ε]"
    return f"{common.bold(f'{l2:.3g}', l2 > 1)}, {common.bold(f'{bx:.3g}', bx > 100)} ({at}){short}"


def need(args):
    """Per class, tree and case: the worst ℓ2 / ε and box / ε under the default and each f, the least f
    within target at every ε, against the default's S, the model's need and a candidate's S; then per
    case over every class and tree the largest least f, and whether the candidate covers it."""
    candidate = None
    if args and args[0] == "--candidate":
        candidate, args = args[1], args[2:]
    cases = {}
    for cls, tree, re_, im, rule, f in launches(args, ("need",)):
        cases.setdefault((cls, tree, re_, im), {})[rule] = runs(f)
    facs = sorted({int(r[1:]) for c in cases.values() for r in c if r.startswith("f")})
    head = ["default"] + [f"f{x}" for x in facs]
    print("| class | tree | Re kD | Im kD | " + " | ".join(f"{h}: ℓ2, box / ε (at ε)" for h in head)
          + " | least f | least f, ε/2 | default S | model | " + ("candidate S |" if candidate else ""))
    print("| --- | --- | ---: | ---: | " + " | ".join("---" for _ in head) + " | ---: | ---: | ---: | ---: | "
          + ("---: |" if candidate else ""))
    least = {}
    for (cls, tree, re_, im), by in sorted(cases.items()):
        def least_f(margin):
            ok = [x for x in facs if f"f{x}" in by and len(by[f"f{x}"]) == len(EPS)
                  and all(within(v, margin) for v in by[f"f{x}"].values())]
            return ok[0] if ok else math.inf

        lf, lf_half = least_f(1.0), least_f(0.5)
        # The least scale within target counting the default at its own S (CH5.4b1): where the default
        # passes below the least f, the need lies at or below its S.
        d_ok = "default" in by and len(by["default"]) == len(EPS) and all(
            within(v) for v in by["default"].values())
        ls = min(lf, scale("default", re_, im)) if d_ok else lf
        key = (re_, im)
        prev = least.get(key, (0, 0, 0))
        least[key] = (max(prev[0], lf), max(prev[1], lf_half), max(prev[2], ls))
        row = [cell(worst(by.get(h))) for h in head]
        tail = f" {scale(candidate, re_, im):.3g} |" if candidate else ""
        print(f"| {cls} | {tree} | {re_:g} | {im:g} | " + " | ".join(row)
              + f" | {_f(lf, facs)} | {_f(lf_half, facs)} | {scale('default', re_, im):.3g} | "
              f"{model(re_, im):.3g} |" + tail)
    print()
    print("| Re kD | Im kD | largest least f (over classes and trees) | the same within ε/2 | largest least S "
          "(the default counted) | default S | model | model covers | "
          + ("candidate S | covers least f | covers ε/2's |" if candidate else ""))
    print("| ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | " + ("---: | --- | --- |" if candidate else ""))
    for (re_, im), (lf, lf_half, ls) in sorted(least.items()):
        tail = ""
        if candidate:
            s = scale(candidate, re_, im)
            tail = (f" {s:.3g} | {'yes' if s >= lf else common.bold('no', True)} | "
                    f"{'yes' if s >= lf_half else common.bold('no', True)} |")
        m = model(re_, im)
        print(f"| {re_:g} | {im:g} | {_f(lf, facs)} | {_f(lf_half, facs)} | "
              f"{'> ' + str(facs[-1]) if math.isinf(ls) else f'{ls:.3g}'} | {scale('default', re_, im):.3g} | "
              f"{m:.3g} | {'yes' if m >= ls else common.bold('no', True)} |" + tail)


def _f(lf, facs):
    """A least f's cell: `> <largest f>` where none is within."""
    return "> " + str(facs[-1]) if math.isinf(lf) else f"{lf:g}"


def summary(dirs):
    print("| class | tree | rule | launches | runs | runs outside | worst ℓ2 / ε | worst box / ε |")
    print("| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |")
    groups = {}
    for cls, tree, re_, im, rule, f in launches(dirs):
        if rule.startswith("f"):
            continue
        g = groups.setdefault((cls, tree, rule), [0, 0, 0, 0.0, 0.0])
        rs = runs(f)
        g[0] += 1
        g[1] += len(rs)
        for v in rs.values():
            g[2] += not within(v)
            g[3] = max(g[3], v[0], v[1])
            g[4] = max(g[4], v[2], v[3])
    for (cls, tree, rule), g in sorted(groups.items()):
        print(f"| {cls} | {tree} | {rule} | {g[0]} | {g[1]} | {g[2]} | "
              f"{common.bold(f'{g[3]:.3g}', g[3] > 1)} | {common.bold(f'{g[4]:.3g}', g[4] > 100)} |")


def window(args):
    rule, dirs = args[0], args[1:]
    cases = {}
    for cls, tree, re_, im, r, f in launches(dirs):
        if r in ("default", rule):
            cases.setdefault((cls, tree, re_, im), {})[r] = worst(runs(f))
    print(f"| class | tree | Re kD | Im kD | default: ℓ2, box / ε (at ε) | {rule}: ℓ2, box / ε (at ε) | "
          f"default S | candidate S |")
    print("| --- | --- | ---: | ---: | --- | --- | ---: | ---: |")
    for (cls, tree, re_, im), by in sorted(cases.items()):
        print(f"| {cls} | {tree} | {re_:g} | {im:g} | {cell(by.get('default'))} | {cell(by.get(rule))} | "
              f"{scale('default', re_, im):.3g} | {scale(rule, re_, im):.3g} |")


def misses(dirs):
    print("| class | tree | Re kD | Im kD | rule | ε | degrees | ℓ2 / ε φ, ∇φ | box / ε φ, ∇φ |")
    print("| --- | --- | ---: | ---: | --- | --- | --- | --- | --- |")
    for cls, tree, re_, im, rule, f in sorted(launches(dirs), key=lambda c: c[:5]):
        if rule.startswith("f"):
            continue
        for e, v in sorted(runs(f).items(), key=lambda x: -float(x[0])):
            if not within(v):
                print(f"| {cls} | {tree} | {re_:g} | {im:g} | {rule} | {e} | {v[4]} "
                      f"| {v[0]:.3g}, {v[1]:.3g} | {v[2]:.3g}, {v[3]:.3g} |")


def _expand(cells):
    """`0×2, 35, 22` → [0, 0, 35, 22] (the column "p by level")."""
    out = []
    for t in cells.split(","):
        m = re.match(r"\s*(\d+)×(\d+)\s*$", t)
        out += [int(m.group(1))] * int(m.group(2)) if m else [int(t)]
    return out


def _degrees(path):
    """{ε: [p of level 0, 1, …]} of one launch."""
    return {e: _expand(v[4]) for e, v in runs(path).items()}


def degrees(args):
    rule, dirs = args[0], args[1:]
    cases = {}
    for cls, tree, re_, im, r, f in launches(dirs):
        if r in ("default", rule):
            d = _degrees(f).get("1e-5")
            if d:
                cases.setdefault((tree, re_, im), {})[r] = d
    print(f"| tree | Re kD | Im kD | default at 10⁻⁵ | {rule} at 10⁻⁵ |")
    print("| --- | ---: | ---: | --- | --- |")
    for (tree, re_, im), by in sorted(cases.items()):
        cells = [", ".join(map(str, by[r])) if r in by else "–" for r in ("default", rule)]
        print(f"| {tree} | {re_:g} | {im:g} | " + " | ".join(cells) + " |")


def scans(args):
    """The stage `scans` (`helmholtz_calibrate --scan levels`, W1@16): per case and level the least
    degree within ε against the default's and <rule>'s degree on that level (from a need or window launch
    of the same case and directory), as needed − the rule's, worst over the six ε (positive: short), then
    the counts short at ε and at ε/2."""
    rule, dirs = args[0], args[1:]
    rows, short, total = {}, {"default": [0, 0], rule: [0, 0]}, 0
    for d in dirs:
        launch = {}
        for cls, tree, re_, im, r, f in launches([d]):
            if tree == "W1@16" and r in ("default", rule):
                launch[(re_, im, r)] = _degrees(f)
        for f in sorted(Path(d).glob("scans-w1-100000-n16-*.md")):
            re_, im = (float(x) for x in _SCAN.match(f.name).groups())
            by = {r: launch[(re_, im, r)] for r in ("default", rule) if (re_, im, r) in launch}
            for line in open(f):
                if not line.startswith("point:"):
                    continue
                p = line.split()
                level, x, e, at_half, at_eps = int(p[4]), float(p[5]), p[6], int(p[7]), int(p[8])
                total += 1
                for r, levels in by.items():
                    q = levels[e][level]
                    short[r][0] += q < at_eps
                    short[r][1] += q < at_half
                    row = rows.setdefault((re_, im, level), {"x": x})
                    row[r] = max(row.get(r, -99), at_eps - q)
    print(f"| Re kD | Im kD | level | k a | default: needed − p | {rule}: needed − p |")
    print("| ---: | ---: | ---: | ---: | ---: | ---: |")
    for (re_, im, level), row in sorted(rows.items(), key=lambda c: (-c[0][0], c[0][1], c[0][2])):
        cells = [common.bold(f"{row[r]:+d}", row[r] > 0) if r in row else "–" for r in ("default", rule)]
        print(f"| {re_:g} | {im:g} | {level} | {row['x']:.3g} | " + " | ".join(cells) + " |")
    print()
    for r, (at_eps, at_half) in short.items():
        print(f"- {r}: short at ε on {at_eps} of {total} (level, ε) points, at ε/2 on {at_half}")


def cost(args):
    """Per class and tree: the build plus one evaluation under <rule> over <base>, per (case, ε) present
    under both: the geometric mean and the largest ratio. Wall times of accuracy launches, never a
    decision's (CH5.4b times the term A B B A)."""
    base, rule, dirs = args[0], args[1], args[2:]
    times = {}
    for cls, tree, re_, im, r, f in launches(dirs):
        if r in (base, rule):
            for run in common.boxes_runs(f):
                if form_of(run.label) == FORM:
                    times.setdefault((cls, tree, re_, im, run.eps), {})[r] = run.build + run.evaluate
    groups = {}
    for (cls, tree, re_, im, e), by in times.items():
        if base in by and rule in by and by[base] > 0:
            groups.setdefault((cls, tree), []).append(by[rule] / by[base])
    print(f"| class | tree | runs | {rule} / {base}: geometric mean | largest |")
    print("| --- | --- | ---: | ---: | ---: |")
    for (cls, tree), ratios in sorted(groups.items()):
        print(f"| {cls} | {tree} | {len(ratios)} | {common.gmean(ratios):.2f} | {max(ratios):.2f} |")


def form(dirs):
    """The diagonal form's added error (Helmholtz CH5.4b1; review A19): per launch that ran the form off
    and on (stages `form`, `f1000`, `window` with `off,level`), per ε the larger of φ's and ∇φ's ℓ2 / ε
    with the form on less the form off (the added error) and their ratio. First per class, tree, rule and
    form on (`eps` or `level`): the runs, those above both of CH5.1c2's readings of the 1.1 ratio (ratio
    > 1.1 and added > 0.1 ε), the worst added error and ratio; then each such run."""
    groups, rows = {}, []
    for d in dirs:
        cls = class_of(d)
        for f in sorted(Path(d).glob("*.md")):
            m = _LAUNCH.match(f.stem)
            if not m or m.group(6) not in ("offon", "off_level"):
                continue
            tree, re_, im, rule = TREES[m.group(2)], float(m.group(3)), float(m.group(4)), m.group(5)
            stage = m.group(1)
            on = "level" if m.group(6) == "off_level" else "eps"
            off, at = runs(f, "off"), runs(f, on)
            for e in sorted(set(off) & set(at), key=lambda x: -float(x)):
                l_off = max(off[e][0], off[e][1])
                l_on = max(at[e][0], at[e][1])
                added, ratio = l_on - l_off, (l_on / l_off if l_off > 0 else math.inf)
                # The worst box beside the ℓ2 (review 2026-12-08, A22; Helmholtz CH9.1d): the larger of φ's and ∇φ's
                # worst box / ε with the form on over off.
                b_off, b_on = max(off[e][2], off[e][3]), max(at[e][2], at[e][3])
                box_ratio = b_on / b_off if b_off > 0 else math.inf
                g = groups.setdefault((stage, cls, tree, rule, on), [0, 0, -math.inf, 0.0, 0.0])
                g[0] += 1
                over = ratio > 1.1 and added > 0.1
                g[1] += over
                g[2] = max(g[2], added)
                g[3] = max(g[3], ratio)
                g[4] = max(g[4], box_ratio)
                if over or box_ratio > 2:
                    rows.append((stage, cls, tree, re_, im, rule, on, e, l_off, l_on, ratio, b_off, b_on, box_ratio))
    print("| stage | class | tree | rule | form on | runs | above 1.1× and 0.1 ε | worst added / ε | worst ratio "
          "| worst box ratio |")
    print("| --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: |")
    for (stage, cls, tree, rule, on), g in sorted(groups.items()):
        print(f"| {stage} | {cls} | {tree} | {rule} | {'at ε_l' if on == 'level' else 'at ε'} | {g[0]} | {g[1]} | "
              f"{common.bold(f'{g[2]:.3g}', g[2] > 0.1)} | {g[3]:.3g} | {g[4]:.3g} |")
    if rows:
        print()
        print("Each run above both readings of the 1.1 ratio, or whose worst box with the form on is above twice the "
              "form off's:")
        print()
        print("| stage | class | tree | Re kD | Im kD | rule | form on | ε | ℓ2 / ε form off | form on | ratio "
              "| box / ε form off | form on | box ratio |")
        print("| --- | --- | --- | ---: | ---: | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |")
        for stage, cls, tree, re_, im, rule, on, e, l_off, l_on, ratio, b_off, b_on, box_ratio in sorted(rows):
            print(f"| {stage} | {cls} | {tree} | {re_:g} | {im:g} | {rule} | {'at ε_l' if on == 'level' else 'at ε'} | "
                  f"{e} | {l_off:.3g} | {common.bold(f'{l_on:.3g}', l_on > 1)} | {ratio:.3g} | {b_off:.3g} | "
                  f"{b_on:.3g} | {box_ratio:.3g} |")


def classes(dirs):
    """The diagonal form's classes by level (`- classes, …` lines, Helmholtz CH5.1c2) of each launch that
    ran the form both at ε and at ε_l or off (stages `form`, `f1000`, `window`), per ε and form."""
    print("| class | tree | Re kD | Im kD | rule | ε | form | classes by level |")
    print("| --- | --- | ---: | ---: | --- | --- | --- | --- |")
    for d in dirs:
        cls = class_of(d)
        for f in sorted(Path(d).glob("*.md")):
            m = _LAUNCH.match(f.stem)
            if not m or m.group(6) is None:
                continue
            for label, counts in common.boxes_classes(f).items():
                e = common.eps_token(label)
                print(f"| {cls} | {TREES[m.group(2)]} | {float(m.group(3)):g} | {float(m.group(4)):g} | "
                      f"{m.group(5)} | {e} | {form_of(label)} | {' '.join(map(str, counts))} |")


def alltargets(dirs):
    """Per class, tree and rule (of FORM's rows): the worst ℓ2 / ε at §9.1's samples and over all the
    reference's targets (every point where N ≤ 200,000, else the samples and two targets per box; B19's
    measure, reported, not gated), the runs whose all-target ℓ2 exceeds ε, and the worst such case."""
    groups = {}
    for cls, tree, re_, im, rule, f in launches(dirs):
        g = groups.setdefault((cls, tree, rule), [0, 0.0, 0.0, 0, None])
        for r in common.boxes_runs(f):
            if form_of(r.label) != FORM or r.eps is None:
                continue
            e = float(r.eps)
            g[0] += 1
            g[1] = max(g[1], max(r.s91) / e)
            a = max(x for x in r.all if x is not None) / e
            if a > g[2]:
                g[2], g[4] = a, f"{re_:g} + {im:g}i, {r.eps}"
            g[3] += a > 1
    print("| class | tree | rule | runs | worst ℓ2 / ε, samples | worst ℓ2 / ε, all targets | all targets > ε | "
          "at |")
    print("| --- | --- | --- | ---: | ---: | ---: | ---: | --- |")
    for (cls, tree, rule), g in sorted(groups.items()):
        print(f"| {cls} | {tree} | {rule} | {g[0]} | {common.bold(f'{g[1]:.3g}', g[1] > 1)} | "
              f"{common.bold(f'{g[2]:.3g}', g[2] > 1)} | {g[3]} | {g[4]} |")


def formcost(dirs):
    """Per stage, class, tree, rule and form on (`eps` or `level`): the build plus one evaluation with the
    form on over the form off, per run pair of one launch (`offon`, `off_level`): the geometric mean and
    the range. Wall times of accuracy launches, both runs in one process (the second may run faster or
    slower: CH4.3b2c's run-order drift), never a decision's."""
    groups = {}
    for d in dirs:
        cls = class_of(d)
        for f in sorted(Path(d).glob("*.md")):
            m = _LAUNCH.match(f.stem)
            if not m or m.group(6) not in ("offon", "off_level"):
                continue
            on = "level" if m.group(6) == "off_level" else "eps"
            t = {}
            for r in common.boxes_runs(f):
                t.setdefault(r.eps, {})[form_of(r.label)] = r.build + r.evaluate
            g = groups.setdefault((m.group(1), cls, TREES[m.group(2)], m.group(5), on), [])
            g += [v[on] / v["off"] for v in t.values() if "off" in v and on in v and v["off"] > 0]
    print("| stage | class | tree | rule | form on | runs | on / off: geometric mean | smallest | largest |")
    print("| --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: |")
    for (stage, cls, tree, rule, on), g in sorted(groups.items()):
        if g:
            print(f"| {stage} | {cls} | {tree} | {rule} | {'at ε_l' if on == 'level' else 'at ε'} | {len(g)} | "
                  f"{common.gmean(g):.2f} | {min(g):.2f} | {max(g):.2f} |")


def selftest():
    """The rule parsers and scales on known values; raises AssertionError on a failure."""
    assert _LAUNCH.match("need-w1-100000-n16-500-7-f100-native").groups() == (
        "need", "w1-100000-n16", "500", "7", "f100", None, "native")
    m = _LAUNCH.match("window-w1-300-4-norm_12_0.1_100_1.1547005_0.57735027-avx2")
    assert m and m.group(5) == "norm_12_0.1_100_1.1547005_0.57735027" and m.group(7) == "avx2"
    assert _LAUNCH.match("need-w1-500-2.5-default-level-neon").group(6, 7) == ("level", "neon")
    m = _LAUNCH.match("window-w1-100000-n16-500-7-norm_12_0.1_100_1.7320508_0.8660254-off_level-avx512")
    assert m and m.group(5).startswith("norm_") and m.group(6) == "off_level" and m.group(7) == "avx512"
    assert _LAUNCH.match("f1000-w1-500-6-f1000-offon-neon").group(1, 5, 6) == ("f1000", "f1000", "offon")
    assert form_of("ε = 1e-3, defaults, pruning default, complex scaled 1,0,1000, form off") == "off"
    assert form_of("ε = 1e-3, defaults, pruning default, complex scaled 1,0,1000, form level") == "level"
    assert form_of("ε = 1e-3, defaults, pruning default, complex scaled 1,0,1000") == "eps"
    assert abs(scale("default", 500, 7) - 12 * 7 * A0) < 1e-9
    assert scale("default", 500, 10) == 100
    assert scale("f300", 500, 7) == 300
    s = scale("norm_12_0.1_100_1.1547005_0.57735027", 500, 7)
    assert abs(s - math.hypot(500, 7) / 2) < 1e-4 * s, s
    assert abs(scale("norm_12_0.1_100_1.1547005_0.57735027", 500, 4) - math.exp(4)) < 1e-4 * math.exp(4)
    assert scale("scaled_12_0.1_100", 500, 7) == scale("default", 500, 7)
    assert abs(model(500, 7) - math.hypot(500, 7) / 2) < 1e-12


if __name__ == "__main__":
    modes = {"need": need, "summary": summary, "window": window, "misses": misses, "degrees": degrees,
             "scans": scans, "cost": cost, "form": form, "classes": classes, "alltargets": alltargets,
             "formcost": formcost}
    argv = sys.argv[1:]
    if "--form" in argv:
        i = argv.index("--form")
        FORM = argv[i + 1]
        if FORM not in ("off", "eps", "level"):
            sys.exit(__doc__)
        del argv[i:i + 2]
    if argv == ["selftest"]:
        selftest()
        print("selftest passed")
    elif len(argv) < 2 or argv[0] not in modes:
        sys.exit(__doc__)
    else:
        modes[argv[0]](argv[1:])
