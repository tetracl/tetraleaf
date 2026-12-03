#!/usr/bin/env python3
"""tools/helmholtz/ch2-1d3c2-tables.py: the tables of Helmholtz CH2.1d3c2's report (the V rule on Yukawa
priced by the M2L the operator runs; docs/helmholtz/tasks/CH2.1d3c2.md), from the outputs of
`ch2-1d3c2-runs.sh` (one `helmholtz_accuracy` launch per file, its `--levels` tables).

    python3 tools/helmholtz/ch2-1d3c2-tables.py time <dir>
    python3 tools/helmholtz/ch2-1d3c2-tables.py sweep <dir>
    python3 tools/helmholtz/ch2-1d3c2-tables.py accuracy <dir>
    python3 tools/helmholtz/ch2-1d3c2-tables.py fixed <dir>
    python3 tools/helmholtz/ch2-1d3c2-tables.py raised <dir>
    python3 tools/helmholtz/ch2-1d3c2-tables.py worst <before-dir> <dir>

- `time` (the `time` and `sweep-large` stages): per case `chosen` over `before`, the evaluation and the
  build plus one evaluation, each the mean of the a and b launches; whether `chosen` built a second plan
  (`/vchosen2`) and the build's part "replan"; geometric means by ε, apart where a second plan was built
  and where not (the launches' noise); the cases above `TIME_NAMED` in bold; then the errors under
  `chosen` over `before`.
- `sweep` (the `sweep` stage, and `sweep-large` where its launches are in the directory): per case each
  setting's evaluation (the mean of a and b) over the best of the settings run; `chosen` over `before`
  and over Auto without waves (`auto`), the evaluation, the build and the build plus one evaluation, and
  `chosen`'s part "replan" over its build; every case where `chosen` lies above `SWEEP_NAMED` the best,
  named with the settings' times; geometric means per stage.
- `accuracy`: CH2.1b's 114 cases, the near rules of the cost model under `before` and `chosen` against
  the rules off: within ε, the ratio of the errors (φ and ∇φ), whether the M2L per level is the rules
  off's, above `NEAR_ERROR_BOUND` named.
- `fixed`: the same under named Rotation and PlaneWave (the M2L per level fixed): the rules on against
  off. A PlaneWave run without a level with waves (κD = 1000) reports Rotation and counts once.
- `raised` (the `raised` stage): named PlaneWave on Yukawa below 10⁻⁶, this branch (`planewave`: the
  raised levels priced per box by Yukawa's own model) over `main` (`pwmain`: the complex path's per-box
  cost): the evaluation and the build plus one evaluation, whether the output differs (checksums), the
  errors' ratio.
- `worst`: `helmholtz_boxes --m2l defaults` before (an earlier task's `worst`) and after (`--yukawa-v
  chosen`): the errors over ε and the worst box.

On `tools/helmholtz/common.py`; Python 3.9 standard library only.
"""

import re
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common  # noqa: E402

LAUNCH = re.compile(
    r"(?P<stage>time|sweep|large|raised)-(?P<p2p>[a-z0-9]+)-(?P<tree>.+)-(?P<kappa>[0-9.]+)-(?P<eps>1e-\d+)-"
    r"(?P<setting>chosen|before|auto|planewave|pwmain)-(?P<order>[ab])\.md"
)

TIME_NAMED = 1.05
SWEEP_NAMED = 1.10
NEAR_ERROR_BOUND = 1.1


def launches(directory, stages):
    """Every launch of `stages` in `directory`: (match dict, path)."""
    out = []
    for path in sorted(Path(directory).glob("*.md")):
        m = LAUNCH.fullmatch(path.name)
        if m and m["stage"] in stages:
            out.append((m.groupdict(), path))
    return out


def mean(values):
    return sum(values) / len(values)


def run_times(path):
    """(evaluate s, build s, replan s, second plan, φ, ∇φ, ε) of a launch's one run: the times from the
    "Build" table (to the ms)."""
    rows, build = common.accuracy_rows(path), common.build_rows(path)
    if not rows or not build:
        return None
    r = rows[0]
    replan = common.number(build[0].get("replan s"), 0.0)
    return (common.number(build[0]["evaluate s"]), common.number(build[0]["build s"]), replan,
            "/vchosen2" in r["M2L"], common.number(r["φ"]), common.number(r["∇φ"]), float(r["ε"]))


def cases_of(directory, stages):
    """Per (stage, tree, κD, ε) the launches' times per setting."""
    cases = defaultdict(lambda: defaultdict(list))
    for m, path in launches(directory, stages):
        t = run_times(path)
        if t:
            stage = "large" if m["stage"] == "large" else m["stage"]
            cases[(stage, m["tree"], float(m["kappa"]), m["eps"])][m["setting"]].append(t)
    return cases


def time(directory):
    """`time`: `chosen` over `before`, per case."""
    cases = cases_of(directory, {"time", "large"})
    print("| tree | κD | ε | evaluate s (chosen) | (before) | ratio | build + evaluate ratio | second plan | replan s |")
    print("| --- | ---: | --- | ---: | ---: | ---: | ---: | --- | ---: |")
    by_eps, ratios, totals, moved, unmoved, errors = defaultdict(list), [], [], [], [], []
    for (stage, tree, kappa, eps), by in sorted(cases.items()):
        if not by["chosen"] or not by["before"]:
            continue
        e_c, e_b = mean([t[0] for t in by["chosen"]]), mean([t[0] for t in by["before"]])
        b_c, b_b = mean([t[1] for t in by["chosen"]]), mean([t[1] for t in by["before"]])
        replan, again = mean([t[2] for t in by["chosen"]]), by["chosen"][0][3]
        ratio, total = e_c / e_b, (b_c + e_c) / (b_b + e_b)
        (moved if again else unmoved).append(ratio)
        by_eps[eps].append(ratio)
        ratios.append(ratio)
        totals.append(total)
        print(f"| {tree} | {kappa:g} | {eps} | {e_c:.4f} | {e_b:.4f} | "
              f"{common.bold(f'{ratio:.3f}', ratio > TIME_NAMED)} | {total:.3f} | {'yes' if again else '–'} "
              f"| {replan:.4f} |")
        a, b = by["chosen"][0], by["before"][0]
        pairs = [x / y for x, y in ((a[4], b[4]), (a[5], b[5])) if x is not None and y]
        worst_over_eps = max(x for x in (*a[4:6], *b[4:6]) if x is not None) / a[6]
        errors.append((max(pairs), tree, kappa, eps, worst_over_eps))
    if not ratios:
        return
    print()
    print("Geometric means of the evaluation's ratio: " + ", ".join(
        f"ε = {e}: {common.gmean(v):.3f} ({len(v)})" for e, v in sorted(by_eps.items())) +
          f"; all {common.gmean(ratios):.3f} ({len(ratios)}), largest {max(ratios):.3f}; build plus "
          f"evaluation {common.gmean(totals):.3f}, largest {max(totals):.3f}." +
          (f" With a second plan: {common.gmean(moved):.3f} ({len(moved)}, {min(moved):.3f}–{max(moved):.3f})."
           if moved else "") +
          (f" Without (the launches' noise): {common.gmean(unmoved):.3f} ({len(unmoved)}, "
           f"{min(unmoved):.3f}–{max(unmoved):.3f})." if unmoved else ""))
    errors.sort(reverse=True)
    print()
    print("Errors under `chosen` over `before` (the larger of φ and ∇φ): largest " +
          "; ".join(f"{t} κD = {k:g} ε = {e}: {r:.3f}" for r, t, k, e, w in errors[:5]) +
          f"; geometric mean {common.gmean([e[0] for e in errors]):.3f}; within ε under both: "
          f"{all(e[4] <= 1 for e in errors)} (the largest error over ε of either "
          f"{max(e[4] for e in errors):.3f}).")


def sweep(directory):
    """`sweep`: each setting over the best per case; `chosen` named where above `SWEEP_NAMED`."""
    cases = cases_of(directory, {"sweep", "large"})
    stats = defaultdict(lambda: defaultdict(list))
    named = []
    for (stage, tree, kappa, eps), by in sorted(cases.items()):
        times = {s: mean([t[0] for t in v]) for s, v in by.items() if v}
        if "chosen" not in times or "before" not in times:
            continue
        best = min(times.values())
        for s, t in times.items():
            stats[stage][f"{s} ÷ best"].append(t / best)
        stats[stage]["chosen ÷ before"].append(times["chosen"] / times["before"])
        builds = {k: mean([t[1] for t in v]) for k, v in by.items() if v}
        replans = mean([t[2] for t in by["chosen"]])
        stats[stage]["chosen ÷ before (build)"].append(builds["chosen"] / builds["before"])
        stats[stage]["chosen ÷ before (build + evaluate)"].append(
            (builds["chosen"] + times["chosen"]) / (builds["before"] + times["before"]))
        stats[stage]["chosen's replan ÷ its build"].append(replans / builds["chosen"])
        if "auto" in times:
            stats[stage]["chosen ÷ auto"].append(times["chosen"] / times["auto"])
        if times["chosen"] / best > SWEEP_NAMED:
            named.append((stage, tree, kappa, eps, times, best, by["chosen"][0][3]))
    for stage, s in sorted(stats.items()):
        print(f"### {stage}")
        print()
        print("| measure | cases | geometric mean | range | above 1.10 |")
        print("| --- | ---: | ---: | --- | ---: |")
        for measure, v in sorted(s.items()):
            print(f"| {measure} | {len(v)} | {common.gmean(v):.3f} | {min(v):.3f}–{max(v):.3f} | "
                  f"{sum(x > 1.10 for x in v)} |")
        print()
    if named:
        print(f"Cases where `chosen` lies above {SWEEP_NAMED} the best:")
        print()
        print("| stage | tree | κD | ε | chosen ÷ best | chosen ÷ before | times s | second plan |")
        print("| --- | --- | ---: | --- | ---: | ---: | --- | --- |")
        for stage, tree, kappa, eps, times, best, again in named:
            listed = ", ".join(f"{s} {t:.3f}" for s, t in sorted(times.items()))
            print(f"| {stage} | {tree} | {kappa:g} | {eps} | {times['chosen'] / best:.3f} | "
                  f"{times['chosen'] / times['before']:.3f} | {listed} | {'yes' if again else '–'} |")


def m2l_levels(m2l):
    """The M2L per level of a row's "M2L" column: before the rules' suffixes and the waves' sizes
    and counts (which the near rules change)."""
    return m2l.split("/")[0].split(" (")[0]


def raised(directory):
    """`raised`: named PlaneWave, this branch over `main`, per case."""
    cases = defaultdict(lambda: defaultdict(list))
    for m, path in launches(directory, {"raised"}):
        rows = common.accuracy_rows(path)
        t = run_times(path)
        if t and rows:
            cases[(m["tree"], float(m["kappa"]), m["eps"])][m["setting"]].append((t, rows[0]["checksum"]))
    print("| tree | κD | ε | evaluate s (branch) | (main) | ratio | build + evaluate ratio | output | error ratio |")
    print("| --- | ---: | --- | ---: | ---: | ---: | ---: | --- | ---: |")
    changed, unchanged, errors = [], [], []
    for (tree, kappa, eps), by in sorted(cases.items()):
        if not by["planewave"] or not by["pwmain"]:
            continue
        b, m = [x[0] for x in by["planewave"]], [x[0] for x in by["pwmain"]]
        e_b, e_m = mean([x[0] for x in b]), mean([x[0] for x in m])
        total = (e_b + mean([x[1] for x in b])) / (e_m + mean([x[1] for x in m]))
        same = by["planewave"][0][1] == by["pwmain"][0][1]
        ratio = e_b / e_m
        err = [x / y for x, y in ((b[0][4], m[0][4]), (b[0][5], m[0][5])) if x is not None and y]
        (unchanged if same else changed).append(ratio)
        if not same and err:
            errors.append(max(err))
        print(f"| {tree} | {kappa:g} | {eps} | {e_b:.4f} | {e_m:.4f} | {ratio:.3f} | {total:.3f} | "
              f"{'same' if same else 'differs'} | {max(err) if err else 1.0:.3f} |")
    print()
    if changed:
        print(f"Where the output differs ({len(changed)}): evaluation {common.gmean(changed):.3f} "
              f"({min(changed):.3f}–{max(changed):.3f}), errors at most {max(errors):.3f}× main's.")
    if unchanged:
        print(f"Where it is the same ({len(unchanged)}, the launches' noise): {common.gmean(unchanged):.3f} "
              f"({min(unchanged):.3f}–{max(unchanged):.3f}).")


def pairs_by_eps(path, keep):
    """The rows of a launch by ε and kind: `off` (no near rule), and the rows `keep` names."""
    by = defaultdict(dict)
    for r in common.accuracy_rows(path):
        m2l = r["M2L"]
        on = "/vcost" in m2l and "/wxcost" in m2l
        off = "/v" not in m2l.replace("/vafter", "") and "/wx" not in m2l
        if off:
            by[(r["ε"], m2l_levels(m2l).split(":")[0].split(" ")[0])]["off"] = r
        elif on:
            kind = keep(m2l)
            if kind:
                by[(r["ε"], m2l_levels(m2l).split(":")[0].split(" ")[0])][kind] = r
    return by


def ratio_of(on, off):
    """(φ ratio, ∇φ ratio, the larger, φ, ∇φ) of the rules on over off."""
    phi, grad = common.number(on["φ"]), common.number(on["∇φ"])
    off_phi, off_grad = common.number(off["φ"]), common.number(off["∇φ"])
    r_phi = phi / off_phi if off_phi else None
    r_grad = grad / off_grad if grad and off_grad else None
    known = [x for x in (r_phi, r_grad) if x is not None]
    return r_phi, r_grad, max(known) if known else 1.0, phi, grad


def compare(directory, prefix, kinds, keep):
    """The rules on (each of `kinds`) against off per case of `prefix`."""
    head = " | ".join(f"{k}: φ, ∇φ ratio, M2L" for k in kinds)
    print(f"| tree | κD | ε | setting | {head} |")
    print("| --- | ---: | --- | --- |" + " --- |" * len(kinds))
    summary = {k: dict(n=0, worst=0.0, same_n=0, same_worst=0.0, within=True, above=[]) for k in kinds}
    for path in sorted(Path(directory).glob(f"{prefix}-*.md")):
        m = re.fullmatch(prefix + r"-(?P<tree>.+)-(?P<kappa>[0-9.]+)\.md", path.name)
        if not m:
            continue
        for (eps, setting), pair in sorted(pairs_by_eps(path, keep).items()):
            if "off" not in pair:
                continue
            e, off, cells = float(eps), pair["off"], []
            for k in kinds:
                if k not in pair:
                    cells.append("–")
                    continue
                r_phi, r_grad, ratio, phi, grad = ratio_of(pair[k], off)
                same = m2l_levels(pair[k]["M2L"]) == m2l_levels(off["M2L"])
                s = summary[k]
                s["n"] += 1
                s["within"] &= phi <= e and (grad is None or grad <= e)
                s["worst"] = max(s["worst"], ratio)
                if same:
                    s["same_n"] += 1
                    s["same_worst"] = max(s["same_worst"], ratio)
                if ratio > NEAR_ERROR_BOUND:
                    s["above"].append(f"{m['tree']} κD = {m['kappa']} ε = {eps} {setting}: {ratio:.3f} "
                                      f"({max(phi, grad or 0.0) / e:.2e} ε)" + ("" if same else ", M2L differs"))
                cells.append(f"{'–' if r_phi is None else f'{r_phi:.3f}'}, "
                             f"{'–' if r_grad is None else f'{r_grad:.3f}'}, "
                             f"{'same' if same else 'differs'}")
            print(f"| {m['tree']} | {m['kappa']} | {eps} | {setting} | " + " | ".join(cells) + " |")
    print()
    for k, s in summary.items():
        print(f"- {k}: {s['n']} cases; within ε: {s['within']}; the largest ratio {s['worst']:.3f}; on the "
              f"{s['same_n']} cases whose M2L per level is the rules off's {s['same_worst']:.3f}; above "
              f"{NEAR_ERROR_BOUND}: {len(s['above'])}" + ("" if not s["above"] else " (" + "; ".join(s["above"]) + ")"))


def accuracy(directory):
    """`accuracy`: `before` and `chosen` against the rules off."""
    def keep(m2l):
        return "chosen" if "/vchosen" in m2l else "before"
    compare(directory, "acc", ["before", "chosen"], keep)


def fixed(directory):
    """`fixed`: named Rotation and PlaneWave, the rules on against off (`--yukawa-v` does not apply)."""
    def keep(m2l):
        return None if "/vchosen" in m2l else "on"
    compare(directory, "fixed", ["on"], keep)


def worst(before, after):
    """`worst`: the box measure before and after."""
    print("| case | ε | before: φ ÷ ε, worst box ÷ ε | after |")
    print("| --- | --- | --- | --- |")
    largest, over_eps = [0.0, 0.0], 0.0
    for path in sorted(Path(after).glob("worst-*.md")):
        prior = Path(before) / path.name
        runs_after = common.boxes_runs(path)
        runs_before = {r.eps: r for r in common.boxes_runs(prior)} if prior.exists() else {}
        for r in runs_after:
            b = runs_before.get(r.eps)
            largest[1] = max(largest[1], max(r.worst))
            over_eps = max(over_eps, max(r.s91) / float(r.eps))
            if b:
                largest[0] = max(largest[0], max(b.worst))
            cell = lambda x: "–" if x is None else (  # noqa: E731
                f"{max(x.s91) / float(x.eps):.3f}, {max(x.worst):.2f}")
            print(f"| {path.stem[6:]} | {r.eps} | {cell(b)} | {cell(r)} |")
    print()
    print(f"The worst box over ε: before {largest[0]:.2f}, after {largest[1]:.2f}; §9.1's largest error "
          f"after {over_eps:.3f} ε (within ε: {over_eps <= 1}).")


def main(argv):
    commands = {"time": time, "sweep": sweep, "accuracy": accuracy, "fixed": fixed, "raised": raised}
    if argv and argv[0] in commands and len(argv) == 2:
        commands[argv[0]](argv[1])
    elif argv and argv[0] == "worst" and len(argv) == 3:
        worst(argv[1], argv[2])
    else:
        print(__doc__)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
