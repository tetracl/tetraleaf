#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch2-3c-tables.py: the tables of Helmholtz CH2.3c's report
(tetraleaf-validate/results/helmholtz-ch2-3c.md) from the outputs of tools/helmholtz/tasks/ch2-3c-runs.sh.

    python3 tools/helmholtz/tasks/ch2-3c-tables.py theta <dir…>      # the calibration (theta, large, deep)
    python3 tools/helmholtz/tasks/ch2-3c-tables.py cases <dir…>      # per workload, density and κD
    python3 tools/helmholtz/tasks/ch2-3c-tables.py boxes <dir>       # the box measure
    python3 tools/helmholtz/tasks/ch2-3c-tables.py time <dir>        # time, memory, tables
    python3 tools/helmholtz/tasks/ch2-3c-tables.py ranks <dir> <time dir>  # the exchanges' zeros

A case is (tree, κD, density, ε), the tree a launch's workload and leaf size; its runs differ only
in θ_D. A run passes where both errors (φ, ∇φ) are within ε and each at most the larger of RATIO
times the case's run with pruning off and that run's plus ADD ε (pruning adds at most 10 % of the
FMM's error or a tenth of ε, whichever is larger: where the unpruned error lies far below ε, a
ratio alone would refuse a change no tolerance sees). `theta` gives per
θ_D (and density) the cases, those where a level with V pairs is pruned (n ≥ 3), the misses of
each criterion and the failing cases (`passes`, error by error: one above ε with pruning off, the
degrees', fails where pruning raises it by more than RATIO) and the worst ratio; `cases` the largest
θ_D of the grid passing at every ε of a
(tree, density, κD), with the levels it prunes at 10⁻³ and 10⁻⁸. The density is the launch
name's last part (`…-random.md`, `…-constant.md`).

Python 3.9 standard library only; the shared parsers of tools/helmholtz/common.py.
"""

import re
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

RATIO = 1.1
ADD = 0.1
# Levels 0 and 1 hold no V pairs: pruning changes the output only from n = 3 (level 2 pruned).
FIRST_EFFECTIVE = 3


def theta_value(text):
    """θ_D of a "Pruning" row's cell (`off` → None)."""
    return None if text == "off" else float(text)


def density_of(path):
    """The density of a launch, its name's last part."""
    return Path(path).stem.rsplit("-", 1)[-1]


def tree_of(path):
    """A launch's workload and tree: its name without the stage, κD and density
    (`deep-w3-100000-n16-30-constant` → `w3-100000-n16`)."""
    return "-".join(Path(path).stem.split("-")[1:-2])


def pruning_rows(dirs):
    """Every "Pruning" row of the launches `theta-*`, `large-*`, `deep-*` and `transition-*` in
    `dirs`: (case,
    θ_D, row), the case (tree, κD, density, ε)."""
    out = []
    for d in dirs:
        for path in sorted(Path(d).glob("*.md")):
            if not path.stem.startswith(("theta-", "large-", "deep-", "transition-")):
                continue
            t = common.find_table(common.tables(path), heading="Pruning")
            if t is None:
                continue
            density = density_of(path)
            for r in t.rows:
                eps = common.eps_token(r["degrees"])
                case = (tree_of(path), r["kD"], density, eps)
                out.append((case, theta_value(r["θ_D"]), r))
    return out


def by_case(rows):
    """The runs of each case: {case: {θ_D: row}} (θ_D None for off)."""
    cases = defaultdict(dict)
    for case, theta, r in rows:
        cases[case][theta] = r
    return cases


def judge(case, off, run):
    """(within ε, ratio over off, pruned levels, passes) of a run (module documentation)."""
    eps = float(case[3])
    e = [common.number(run["φ"]), common.number(run["∇φ"])]
    e0 = [common.number(off["φ"]), common.number(off["∇φ"])]
    within = max(e) <= eps
    ratio = max(a / b if b > 0 else (1.0 if a == 0 else float("inf")) for a, b in zip(e, e0))
    added = all(a <= max(RATIO * b, b + ADD * eps) for a, b in zip(e, e0))
    return within, ratio, int(run["pruned"]), within and added


def passes(case, off, run):
    """Whether a run passes, error by error (φ, ∇φ): an error within ε with pruning off stays
    within ε and at most max(RATIO × off, off + ADD ε) (`judge`'s rule); one above ε with pruning
    off (the degrees', CH2.3d) may grow by at most RATIO."""
    eps = float(case[3])
    for key in ("φ", "∇φ"):
        a, b = common.number(run[key]), common.number(off[key])
        if b <= eps:
            if a > eps or a > max(RATIO * b, b + ADD * eps):
                return False
        elif a > RATIO * b:
            return False
    return True


def kappa(kd):
    """κ of a `kD` cell `0 + κi`."""
    m = re.search(r"\+ ([0-9.e+-]+)i", kd)
    return float(m.group(1)) if m else 0.0


def theta_table(dirs):
    cases = by_case(pruning_rows(dirs))
    thetas = sorted({t for runs in cases.values() for t in runs if t is not None})
    densities = sorted({c[2] for c in cases})
    print("| density | θ_D | cases | pruned (n ≥ 3) | above ε | adds more | failing | worst ratio "
          "| at |")
    print("| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |")
    for density in densities:
        for theta in thetas:
            total = pruned = above = over = failing = 0
            worst, where = 0.0, ""
            for case, runs in sorted(cases.items()):
                if case[2] != density or theta not in runs or None not in runs:
                    continue
                within, ratio, n, ok = judge(case, runs[None], runs[theta])
                total += 1
                pruned += n >= FIRST_EFFECTIVE
                above += not within
                over += within and not ok
                failing += not passes(case, runs[None], runs[theta])
                if ratio > worst:
                    worst, where = ratio, f"{case[0]}, κD {kappa(case[1]):g}, {case[3]} (n = {n})"
            print(f"| {density} | {theta:g} | {total} | {pruned} | {above} | {over} "
                  f"| {common.bold(failing, failing)} | {worst:.3f} | {where} |")


def cases_table(dirs):
    cases = by_case(pruning_rows(dirs))
    groups = defaultdict(dict)
    for case, runs in cases.items():
        groups[(case[0], case[2], kappa(case[1]))][case[3]] = runs
    print("| tree | density | κD | largest θ_D passing | pruned at 1e-3, 1e-8 | worst ratio there "
          "| off: max error / ε |")
    print("| --- | --- | ---: | ---: | --- | ---: | ---: |")
    for (workload, density, k), by_eps in sorted(groups.items()):
        thetas = sorted({t for runs in by_eps.values() for t in runs if t is not None})
        best, best_ratio = None, None
        for theta in thetas:
            # A case already above ε with pruning off is the degrees' (CH2.3d), not pruning's:
            # there pruning must only add no more than the rule allows.
            judged = []
            for e, runs in by_eps.items():
                if theta not in runs or None not in runs:
                    continue
                case = (workload, "", density, e)
                ratio = judge(case, runs[None], runs[theta])[1]
                judged.append((passes(case, runs[None], runs[theta]), ratio))
            if judged and all(ok for ok, _ in judged):
                best, best_ratio = theta, max(r for _, r in judged)
        pruned = []
        for e in ("1e-3", "1e-8"):
            runs = by_eps.get(e, {})
            pruned.append(runs[best]["pruned"] if best in runs else "–")
        off = max(max(common.number(runs[None]["φ"]), common.number(runs[None]["∇φ"])) / float(e)
                  for e, runs in by_eps.items() if None in runs)
        print(f"| {workload} | {density} | {k:g} | {'–' if best is None else f'{best:g}'} "
              f"| {', '.join(pruned)} | {'–' if best_ratio is None else f'{best_ratio:.3f}'} "
              f"| {off:.3f} |")


_BOX_LABEL = re.compile(r"θ_D = ([0-9.e+-]+) \((\d+) pruned\)")


def boxes_table(directory):
    print("| workload | κD | density | ε | θ_D | pruned | worst box φ, ∇φ / ε | ÷ off | §9.1 φ, ∇φ "
          "| ÷ off |")
    print("| --- | ---: | --- | ---: | ---: | ---: | --- | --- | --- | --- |")
    for path in sorted(Path(directory).glob("boxes-*.md")):
        parts = path.stem.split("-")
        workload, k, density = f"{parts[1]}:{parts[2]}", parts[3], parts[4]
        runs = common.boxes_runs(path)
        off = {r.eps: r for r in runs if "θ_D" not in r.label}
        for r in runs:
            m = _BOX_LABEL.search(r.label)
            if not m or r.eps not in off:
                continue
            o = off[r.eps]
            wr = [a / b if b > 0 else 1.0 for a, b in zip(r.worst, o.worst)]
            sr = [a / b if b > 0 else 1.0 for a, b in zip(r.s91, o.s91)]
            flag = max(r.worst) > 100 or max(wr) > RATIO
            print(f"| {workload} | {k} | {density} | {r.eps} | {m.group(1)} | {m.group(2)} "
                  f"| {common.bold(f'{r.worst[0]:.2f}, {r.worst[1]:.2f}', flag)} "
                  f"| {wr[0]:.3f}, {wr[1]:.3f} | {r.s91[0]:.2e}, {r.s91[1]:.2e} "
                  f"| {sr[0]:.3f}, {sr[1]:.3f} |")


_PEAK = re.compile(r"Rank 0: (\d+) MB peak resident")


def launch(path):
    """A one-run launch's "Pruning" row and rank 0's peak MB (None off Linux)."""
    t = common.find_table(common.tables(path), heading="Pruning")
    peak = _PEAK.search(Path(path).read_text(encoding="utf-8"))
    return (t.rows[-1] if t and t.rows else None), (int(peak.group(1)) if peak else None)


def time_table(directory):
    groups = defaultdict(lambda: defaultdict(list))
    for path in sorted(Path(directory).glob("time-*.md")):
        stem = path.stem  # time-w3-1000000-100-1e-6-off-a
        parts = stem.split("-")
        key = (f"{parts[1]}:{parts[2]}", parts[3], "-".join(parts[4:-2]))
        row, peak = launch(path)
        if row is not None:
            groups[key][parts[-2] == "off"].append((row, peak))
    print("| workload | κD | ε | pruned | build s off, on | ÷ | evaluate s off, on | ÷ "
          "| peak MB off, on | pruned tables MB | pruned tables thread-s / all | φ, ∇φ on ÷ off |")
    print("| --- | ---: | ---: | ---: | --- | ---: | --- | ---: | --- | ---: | ---: | --- |")

    def median(xs):
        xs = sorted(xs)
        n = len(xs)
        return (xs[n // 2] + xs[(n - 1) // 2]) / 2 if n else float("nan")

    for key, sides in sorted(groups.items(),
                             key=lambda kv: (kv[0][0], float(kv[0][1]), -float(kv[0][2]))):
        off, on = sides.get(True, []), sides.get(False, [])
        if not off or not on:
            continue
        b = [median([common.number(r["build s"]) for r, _ in s]) for s in (off, on)]
        e = [median([common.number(r["evaluate s"]) for r, _ in s]) for s in (off, on)]
        p = [median([pk for _, pk in s if pk is not None] or [float("nan")]) for s in (off, on)]
        r_on, r_off = on[0][0], off[0][0]
        tables_share = common.number(r_on["pruned tables thread-s"]) / max(
            common.number(r_on["tables thread-s"]), 1e-12)
        err = [common.number(r_on[f]) / common.number(r_off[f]) for f in ("φ", "∇φ")]
        print(f"| {key[0]} | {key[1]} | {key[2]} | {r_on['pruned']} | {b[0]:.3f}, {b[1]:.3f} "
              f"| {b[1] / b[0]:.3f} | {e[0]:.3f}, {e[1]:.3f} | {e[1] / e[0]:.3f} "
              f"| {p[0]:.0f}, {p[1]:.0f} | {r_on['pruned tables MB']} | {tables_share:.3f} "
              f"| {err[0]:.3f}, {err[1]:.3f} |")


def ranks_table(directory, time_directory):
    checks = {}
    for path in Path(time_directory).glob("time-w3-1000000-*-1e-6-*-a.md"):
        row, _ = launch(path)
        parts = path.stem.split("-")
        if row is not None:
            checks[(parts[3], parts[-2] == "off")] = row["checksum"]
    print("| κD | θ_D | pruned | remote multipoles | on pruned levels | share | evaluate s | build s |")
    print("| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for path in sorted(Path(directory).glob("ranks-40-*.md")):
        row, _ = launch(path)
        if row is None:
            continue
        print(f"| {kappa(row['kD']):g} | {row['θ_D']} | {row['pruned']} | {row['remote multipoles']} "
              f"| {row['on pruned levels']} | {row['share']} | {row['evaluate s']} | {row['build s']} |")
    print()
    print("| κD | θ_D | 4 × 10 checksum | 1 × 40 checksum (time) | equal |")
    print("| ---: | ---: | --- | --- | --- |")
    for path in sorted(Path(directory).glob("ranks-4-*.md")):
        t = common.find_table(common.tables(path), heading="Pruning")
        for r in t.rows if t else []:
            k = f"{kappa(r['kD']):g}"
            one = checks.get((k, r["θ_D"] == "off"), "–")
            print(f"| {k} | {r['θ_D']} | {r['checksum']} | {one} | {r['checksum'] == one} |")


def main(argv):
    if len(argv) < 3:
        print(__doc__)
        return 2
    mode, rest = argv[1], argv[2:]
    if mode == "theta":
        theta_table(rest)
    elif mode == "cases":
        cases_table(rest)
    elif mode == "boxes":
        boxes_table(rest[0])
    elif mode == "time":
        time_table(rest[0])
    elif mode == "ranks":
        ranks_table(rest[0], rest[1])
    else:
        print(__doc__)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
