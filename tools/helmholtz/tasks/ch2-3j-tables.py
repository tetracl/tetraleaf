#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch2-3j-tables.py: the report tables of Helmholtz CH2.3j (docs/helmholtz/tasks/CH2.3j.md,
"Machine runs"; tools/helmholtz/tasks/ch2-3j-runs.sh's outputs).

    python3 tools/helmholtz/tasks/ch2-3j-tables.py compare <dir> <stage>
    python3 tools/helmholtz/tasks/ch2-3j-tables.py selftest

- `compare`: each case of `<stage>` (`verify`, `dense`, `avx2`) under `--wave-floor default` (`<stage>-default-<case>`)
  against the same case under `--wave-floor kept` (`<stage>-kept-<case>`), per ε: whether the degrees by level and every
  printed error (the samples, every point, the worst box) are the same; then a row per run that differs: ∇φ at §9.1's
  samples over ε, ∇φ over every point over ε and the worst box of ∇φ over ε, default / kept, and the evaluation's seconds
  default over kept (one launch each: reported, not a decision); then, under the default, the worst at the samples and the
  worst box, the runs above ε at the samples (φ or ∇φ) and above 100 ε in the box (§9.1's bound, gated at κD ≤ 500 and
  reported above), each with its case and ε.

Python 3.9 standard library only; imports tools/helmholtz/common.py.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

BOUND = 100.0
GATED = 500.0


def launches(directory, prefix):
    """{case: runs} of the launches `<prefix>-*.md` in `directory`, by name."""
    out = {}
    for path in sorted(Path(directory).glob(f"{prefix}-*.md")):
        runs = common.boxes_runs(path)
        if runs:
            out[path.stem[len(prefix) + 1:]] = runs
    return out


def kappa_of(case):
    """κD of a case name `<workload>-<N>-n<leaf>-<κD>-<density>`: the second field from the end."""
    return float(case.split("-")[-2])


def same_run(a, b):
    """Whether two runs print the same degrees and errors."""
    return a.p == b.p and a.s91 == b.s91 and a.all == b.all and a.worst == b.worst


def compare(directory, stage):
    default, kept = launches(directory, f"{stage}-default"), launches(directory, f"{stage}-kept")
    if not default:
        print(f"no launches {stage}-default-*.md in {directory}")
        return 1
    runs, alike, missing, rows = 0, 0, [], []
    worst_s, worst_b = (0.0, None), (0.0, None)
    above_eps, above_bound = [], []
    for case, mine in default.items():
        theirs = {r.eps: r for r in kept.get(case, [])}
        for r in mine:
            e = float(r.eps)
            s = max(r.s91) / e
            if s > worst_s[0]:
                worst_s = (s, f"{case} at {r.eps}")
            if r.worst[1] > worst_b[0]:
                worst_b = (r.worst[1], f"{case} at {r.eps}")
            if s > 1.0:
                above_eps.append(f"{case} at {r.eps}: {s:.3f} ε")
            if max(r.worst) > BOUND:
                gated = "gated" if kappa_of(case) <= GATED else "reported"
                above_bound.append(f"{case} at {r.eps}: {max(r.worst):.1f} ε ({gated})")
            t = theirs.get(r.eps)
            if t is None:
                missing.append(f"{case} at {r.eps}")
                continue
            runs += 1
            if same_run(r, t):
                alike += 1
                continue
            every = "–" if r.all[1] is None or t.all[1] is None else f"{r.all[1] / e:.3f} / {t.all[1] / e:.3f}"
            rows.append(f"| {case} | {r.eps} | {r.s91[1] / e:.4f} / {t.s91[1] / e:.4f} | {every} "
                        f"| {r.worst[1]:.1f} / {t.worst[1]:.1f} | {r.evaluate / t.evaluate:.2f} |")
    print(f"`{stage}` in `{directory}`: {runs} runs under both settings, {alike} the same degrees and errors as printed, "
          f"{len(rows)} that differ.")
    if missing:
        print(f"Without `kept`: {len(missing)}; " + "; ".join(missing))
    if rows:
        print("\n| case | ε | §9.1 ∇φ / ε, default / kept | every point ∇φ / ε | worst box ∇φ / ε | evaluate, default / kept |")
        print("| --- | --- | ---: | ---: | ---: | ---: |")
        for row in rows:
            print(row)
    print(f"\nUnder the default: worst at the samples {worst_s[0]:.3f} ε ({worst_s[1]}); worst box {worst_b[0]:.1f} ε "
          f"({worst_b[1]}).")
    print(f"Above ε at the samples: {len(above_eps)}" + ("; " + "; ".join(above_eps) if above_eps else "."))
    print(f"Above {BOUND:.0f} ε in the box: {len(above_bound)}" + ("; " + "; ".join(above_bound) if above_bound else "."))
    return 0


def selftest():
    assert kappa_of("w1-100000-n2-1000-constant") == 1000.0
    assert kappa_of("w4-plummer-100000-ndefault-30-constant") == 30.0
    run = common.BoxesRun("ε = 1e-8, defaults", "1e-8", "0×2, 24", 1.0, [1e-12, 1e-10], [1e-12, 1e-10], [0.1, 2.0], 1.0,
                          2.0)
    assert same_run(run, run)
    assert not same_run(run, run._replace(p="0×2, 25"))
    assert not same_run(run, run._replace(worst=[0.1, 2.5]))
    print("selftest passed")
    return 0


def main(argv):
    if len(argv) >= 2 and argv[1] == "selftest":
        return selftest()
    if len(argv) == 4 and argv[1] == "compare":
        return compare(argv[2], argv[3])
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv))
