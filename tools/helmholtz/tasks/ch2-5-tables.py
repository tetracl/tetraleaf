#!/usr/bin/env python3
"""The report tables of Helmholtz CH2.5, Yukawa beside FMM3D (docs/helmholtz/tasks/CH2.5.md), from
the cases' Markdown that `tools/helmholtz/tasks/ch2-5-runs.sh` leaves in its output directories
(helmholtz-<case>.md, written by `helmholtz_fmm3d compare`):

    tools/helmholtz/tasks/ch2-5-tables.py <table> <dir>…

Tables:
  gate     per case and ε: ours and FMM3D's (each variant) largest relative ℓ2 error of φ and ∇φ at
           the samples over ε; whether the case lies in R12's region (CH1.4's sign-off: κD ≤ 30 at
           every eps, eps ≥ 10⁻⁶ beyond), where FMM3D is compared (within 2× its eps), outside it
           reported only; a last line with the counts and the largest ratios
  cross    per case and ε: the full-target crosscheck against FMM3D's first variant at 10⁻¹², with
           the reference's own error at the samples: the all-target ℓ2 errors over ε and the worst
           box over ε, ours and FMM3D default's (fastker's are in the case files); "ref-limited" where the reference's sampled error is above
           ε/100 (a worst box stands up to about 200× above the ℓ2 error, so such a reference can put
           ε or more into a box), so that the crosscheck shows the reference rather than the run
  time     per case and ε: our build, evaluation and both, FMM3D's call per variant (seconds), at
           the same requested ε (not matched accuracy)
Python 3.9 standard library only.
"""

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

WORKLOAD_ORDER = {"w1": 0, "w3": 1}
NAME = re.compile(r"helmholtz-(w\d)-n(\d+)-kdi([0-9.]+)(-constant|-planewave|-random)?(-real)?(-n\d+)?\.md$")
REFERENCE = re.compile(r"^Reference: FMM3D \S+ at eps = (\S+), .*?φ ([0-9.e+-]+), ∇φ ([0-9.e+-]+)")


def in_r12(kappa, eps):
    """CH1.4's region (report §5, question 2): κD ≤ 30 at every eps, eps ≥ 10⁻⁶ beyond."""
    return kappa <= 30 or eps >= 1e-6


def case_of(path):
    """(workload, N, κD, density, charges, leaf size) from a case file's name, or None."""
    m = NAME.search(path.name)
    if not m:
        return None
    workload, n, kappa, density, real, leaf = m.groups()
    return (workload, int(n), float(kappa), (density or "-random")[1:],
            "real" if real else "complex", int(leaf[2:]) if leaf else None)


def cases(dirs):
    """Every case file of the directories, in the report's order, with its rows and reference."""
    found = []
    for d in dirs:
        for path in sorted(Path(d).glob("helmholtz-*.md")):
            case = case_of(path)
            if case is None:
                continue
            reference = None
            for line in path.read_text(encoding="utf-8").splitlines():
                m = REFERENCE.match(line)
                if m:
                    reference = (m.group(1), float(m.group(2)), float(m.group(3)))
            found.append((case, common.compare_rows(path), reference, path))
    found.sort(key=lambda c: (c[0][3] != "random", c[0][4] != "real", WORKLOAD_ORDER.get(c[0][0], 9),
                              c[0][1], c[0][2]))
    return found


def label(case):
    workload, n, kappa, density, charges, leaf = case
    extra = [x for x in (density if density != "random" else None,
                         "complex q" if charges == "complex" else None,
                         f"{leaf}/leaf" if leaf else None) if x]
    return f"{workload.upper()} {n:.0e}".replace("e+0", "e") + (f" ({', '.join(extra)})" if extra else ""), \
        f"{kappa:g}"


def worst(row):
    """The larger of φ's and ∇φ's errors at the samples, or None."""
    if row.phi is None or row.grad is None:
        return None
    return max(row.phi, row.grad)


def ratio(value, eps):
    return "–" if value is None else f"{value / eps:.3g}"


def by_eps(rows):
    out = {}
    for r in rows:
        out.setdefault(r.eps, []).append(r)
    return out


def gate(dirs):
    print("| workload | κD | ε | ours / ε | FMM3D default / eps | FMM3D fastker / eps | R12 region |")
    print("| --- | ---: | --- | ---: | ---: | ---: | --- |")
    ours_n = ours_ok = in_n = in_ok = 0
    ours_max = in_max = out_max = 0.0
    out_miss = []
    for case, rows, _, _ in cases(dirs):
        name, kappa = label(case)
        for token, group in by_eps(rows).items():
            eps = float(token)
            region = in_r12(case[2], eps)
            cells = {}
            for r in group:
                e = worst(r)
                if r.code.startswith("ours"):
                    ours_n += 1
                    if e is not None and e <= eps:
                        ours_ok += 1
                    ours_max = max(ours_max, (e or float("inf")) / eps)
                    cells["ours"] = common.bold(ratio(e, eps), e is None or e > eps)
                else:
                    variant = r.code.split()[-1]
                    if region:
                        in_n += 1
                        if e is not None and e <= 2 * eps:
                            in_ok += 1
                        in_max = max(in_max, (e or float("inf")) / eps)
                    elif e is not None:
                        out_max = max(out_max, e / eps)
                        if e > eps:
                            out_miss.append(f"{name} κD {kappa} {token} {variant} {e / eps:.3g}×")
                    cells[variant] = common.bold(ratio(e, eps), e is None or e > (2 if region else 1) * eps)
            print(f"| {name} | {kappa} | {token} | {cells.get('ours', '–')} | {cells.get('default', '–')} "
                  f"| {cells.get('fastker', '–')} | {'yes' if region else 'no (reported)'} |")
    print()
    print(f"Ours within ε: {ours_ok} of {ours_n} (largest {ours_max:.3g} ε). FMM3D in R12's region within "
          f"2× eps: {in_ok} of {in_n} (largest {in_max:.3g}× eps); outside it the largest {out_max:.3g}× eps, "
          f"above eps: {len(out_miss)}" + (f" ({'; '.join(out_miss)})" if out_miss else "") + ".")


def split_pair(text):
    parts = [common.number(x.strip()) for x in (text or "").split("/")]
    return parts if len(parts) == 2 else [None, None]


def cross(dirs):
    print("| workload | κD | ε | reference φ, ∇φ | ours all φ, ∇φ / ε | ours worst box φ, ∇φ / ε "
          "| FMM3D default all φ, ∇φ / eps | FMM3D default worst box / eps | read |")
    print("| --- | ---: | --- | --- | --- | --- | --- | --- | --- |")
    ours_max = fmm3d_max = 0.0
    for case, rows, reference, _ in cases(dirs):
        name, kappa = label(case)
        if reference is None:
            continue
        ref = max(reference[1], reference[2])
        for token, group in by_eps(rows).items():
            eps = float(token)
            limited = ref > eps / 100
            cells = {}
            for r in group:
                code = "ours" if r.code.startswith("ours") else r.code.split()[-1]
                all_phi, all_grad = common.number(r.row.get("all φ")), common.number(r.row.get("all ∇φ"))
                box = split_pair(r.row.get("worst box φ / ε, ∇φ / ε"))
                if not limited and None not in box:
                    if code == "ours":
                        ours_max = max(ours_max, *box)
                    elif code == "default":
                        fmm3d_max = max(fmm3d_max, *box)
                cells[code] = (f"{ratio(all_phi, eps)}, {ratio(all_grad, eps)}",
                               ", ".join("–" if b is None else f"{b:g}" for b in box))
            ours, default = cells.get("ours", ("–", "–")), cells.get("default", ("–", "–"))
            print(f"| {name} | {kappa} | {token} | {reference[1]:.2e}, {reference[2]:.2e} | {ours[0]} | {ours[1]} "
                  f"| {default[0]} | {default[1]} | {'ref-limited' if limited else 'run'} |")
    print()
    print(f"Where the reference is not limiting, the worst box: ours at most {ours_max:.3g} ε, FMM3D default at "
          f"most {fmm3d_max:.3g} eps.")


def time(dirs):
    print("| workload | κD | ε | ours build s | ours run s | ours both s | FMM3D default s | FMM3D fastker s |")
    print("| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |")
    for case, rows, _, _ in cases(dirs):
        name, kappa = label(case)
        for token, group in by_eps(rows).items():
            cells = {}
            for r in group:
                if r.code.startswith("ours"):
                    cells["build"], cells["run"] = r.build, r.run
                else:
                    cells[r.code.split()[-1]] = r.run
            both = (cells["build"] + cells["run"]) if cells.get("build") is not None and \
                cells.get("run") is not None else None
            f = lambda v: "–" if v is None else f"{v:.3f}"  # noqa: E731
            print(f"| {name} | {kappa} | {token} | {f(cells.get('build'))} | {f(cells.get('run'))} | {f(both)} "
                  f"| {f(cells.get('default'))} | {f(cells.get('fastker'))} |")


def main():
    if len(sys.argv) < 3 or sys.argv[1] not in ("gate", "cross", "time"):
        print(__doc__, file=sys.stderr)
        sys.exit(2)
    {"gate": gate, "cross": cross, "time": time}[sys.argv[1]](sys.argv[2:])


if __name__ == "__main__":
    main()
