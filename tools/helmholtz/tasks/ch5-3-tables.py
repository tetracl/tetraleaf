#!/usr/bin/env python3
"""The report tables of Helmholtz CH5.3, complex k beside FMM3D (docs/helmholtz/tasks/CH5.3.md), from
the cases' Markdown that `tools/helmholtz/tasks/ch5-3-runs.sh` leaves in its output directories
(helmholtz-<case>.md, written by `helmholtz_fmm3d compare`):

    tools/helmholtz/tasks/ch5-3-tables.py <table> <dir>…

Tables:
  check    every case file: each ε and code (ours, each FMM3D variant) its launch asked for (the command line
           in its .log), a value in each, the reference line, no FAILED, no log line spliced into the table
           (seen with Open MPI 5 on the M6); what is wrong is named; exits 1 if anything is
  gate     per case and ε: our relative ℓ2 errors of φ and ∇φ at the samples over ε (each read, proposal
           §9.2's H5 row), FMM3D's per variant (the larger of φ and ∇φ) over its eps; whether the case lies in
           R12's region read by Im kD (CH1.4's sign-off: Im kD ≤ 30 at every eps, eps ≥ 10⁻⁶ beyond), where
           FMM3D is compared on the random charges (within 2× its eps); on the constant density and outside
           the region FMM3D is reported only; a last line with the counts and the largest ratios
  cross    per case and ε: the full-target crosscheck against FMM3D's first variant at 10⁻¹², with the
           reference's own error at the samples: our all-target ℓ2 of φ and ∇φ over ε (CH5.2's question 3:
           reported beside the samples, not gated) and our worst box over ε, FMM3D default's likewise;
           "ref-limited" where the reference's sampled error is above ε/100 (CH2.5's rule); a last line
           with the largest values where the reference does not limit
  time     per case and ε: our build, evaluation and both, FMM3D's call per variant (seconds), at the same
           requested ε (not matched accuracy)
The class (our P2P kernel, `ours (<isa>)`) is a column of each table, so the `worst` stage's directories of
the three classes may be read together.
Python 3.9 standard library only.
"""

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402


def in_r12(kim, eps):
    """CH1.4's region (report §5, question 2), read by Im kD: Im kD ≤ 30 at every eps, eps ≥ 10⁻⁶ beyond."""
    return kim <= 30 or eps >= 1e-6


def cases(dirs):
    """Every case file of the directories, in the report's order: (case, rows, reference, path)."""
    found = []
    for d in dirs:
        for path in sorted(Path(d).glob("helmholtz-*.md")):
            case = common.compare_case(path)
            if case is None or case.t1:
                continue
            found.append((case, common.compare_rows(path), common.compare_reference(path), path))
    found.sort(key=lambda c: (c[0].density, c[0].workload, c[0].leaf or 0, c[0].kre, c[0].kim,
                              isa(c[1])))
    return found


def isa(rows):
    """Our class from our rows' code, `ours (avx512)` → `avx512`."""
    for r in rows:
        if r.code.startswith("ours"):
            return r.code[r.code.find("(") + 1:r.code.rfind(")")] if "(" in r.code else "?"
    return "?"


def label(case):
    name = case.workload.upper().replace(":", " at ")
    if case.leaf:
        name += f", {case.leaf}/leaf"
    return name, f"{case.kre:g} + {case.kim:g}i", case.density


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


def launched(path):
    """The ε and the codes a case's launch asked for, from the command line of its log
    (helmholtz-<case>.log beside the case file): ({"1e-3", …}, {"ours", "FMM3D default", …}), or None."""
    log = path.with_suffix(".log")
    if not log.exists():
        return None
    text = log.read_text(encoding="utf-8")
    eps, fmm3d = re.search(r"--eps (\S+)", text), re.search(r"--fmm3d (\S+)", text)
    if not eps or not fmm3d:
        return None
    codes = {"ours"} | {"FMM3D " + v.split("=")[0] for v in fmm3d.group(1).split(",")}
    return set(eps.group(1).split(",")), codes


# A line of the launch's log in the case file (`… ε = 1e-3: levels 4, …`): Open MPI 5 spliced such
# fragments into the table on the M6 in 2 of 4 launches of the smoke stage, which cuts the table short.
SPLICED = re.compile(r"ε = \S+: ")


def check(dirs):
    bad = []
    n = 0
    for case, rows, reference, path in cases(dirs):
        n += 1
        groups = by_eps(rows)
        asked = launched(path)
        if asked is None:
            bad.append(f"{path.name}: no command line in its log")
        else:
            epsilons, codes = asked
            for token in sorted(epsilons - set(groups)):
                bad.append(f"{path.name} {token}: no rows")
            for token, group in groups.items():
                for code in sorted(codes - {r.code.split(" (")[0] for r in group}):
                    bad.append(f"{path.name} {token}: no row of {code}")
        for token, group in groups.items():
            for r in group:
                if r.phi is None or r.grad is None:
                    bad.append(f"{path.name} {token} {r.code}: {r.row.get('run s')}")
        if reference is None:
            bad.append(f"{path.name}: no reference line")
        text = path.read_text(encoding="utf-8")
        if "FAILED" in text:
            bad.append(f"{path.name}: FAILED")
        if any(SPLICED.search(line) for line in text.splitlines()):
            bad.append(f"{path.name}: a log line spliced into the table")
    print(f"{n} case files" + ("" if not bad else f", {len(bad)} problems:"))
    for b in bad:
        print(f"- {b}")
    if bad:
        sys.exit(1)


def gate(dirs):
    print("| workload | k D | density | class | ε | ours φ / ε | ours ∇φ / ε | FMM3D default / eps "
          "| FMM3D fastker / eps | R12 region |")
    print("| --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: | --- |")
    ours_n = ours_ok = in_n = in_ok = 0
    ours_max = in_max = out_max = const_max = 0.0
    out_miss, const_miss, failed = [], [], []
    for case, rows, _, _ in cases(dirs):
        name, kd, density = label(case)
        klass = isa(rows)
        for token, group in by_eps(rows).items():
            eps = float(token)
            region = in_r12(case.kim, eps)
            cells = {}
            for r in group:
                e = worst(r)
                if r.code.startswith("ours"):
                    ours_n += 1
                    if e is not None and e <= eps:
                        ours_ok += 1
                    ours_max = max(ours_max, (e or float("inf")) / eps)
                    cells["phi"] = common.bold(ratio(r.phi, eps), r.phi is None or r.phi > eps)
                    cells["grad"] = common.bold(ratio(r.grad, eps), r.grad is None or r.grad > eps)
                    continue
                variant = r.code.split()[-1]
                where = f"{name} {kd} {density} {token} {variant} {ratio(e, eps)}×"
                if e is None:
                    failed.append(f"{name} {kd} {density} {klass} {token} {variant}")
                    cells[variant] = "failed"
                    continue
                if region and case.density == "random":
                    in_n += 1
                    if e is not None and e <= 2 * eps:
                        in_ok += 1
                    in_max = max(in_max, (e or float("inf")) / eps)
                    over = e is None or e > 2 * eps
                elif region:
                    const_max = max(const_max, (e or float("inf")) / eps)
                    over = e is None or e > eps
                    if over:
                        const_miss.append(where)
                else:
                    out_max = max(out_max, (e or float("inf")) / eps)
                    over = e is None or e > eps
                    if over:
                        out_miss.append(where)
                cells[variant] = common.bold(ratio(e, eps), over)
            compared = "yes" if region and case.density == "random" else (
                "yes, reported" if region else "no, reported")
            print(f"| {name} | {kd} | {density} | {klass} | {token} | {cells.get('phi', '–')} "
                  f"| {cells.get('grad', '–')} | {cells.get('default', '–')} | {cells.get('fastker', '–')} "
                  f"| {compared} |")
    print()
    print(f"Ours within ε (φ and ∇φ): {ours_ok} of {ours_n} (largest {ours_max:.3g} ε). FMM3D on the random "
          f"charges in R12's region within 2× eps: {in_ok} of {in_n} (largest {in_max:.3g}× eps). On the constant "
          f"density in the region the largest {const_max:.3g}× eps, above eps: {len(const_miss)}"
          + (f" ({'; '.join(const_miss)})" if const_miss else "") + f". Outside the region the largest "
          f"{out_max:.3g}× eps, above eps: {len(out_miss)}" + (f" ({'; '.join(out_miss)})" if out_miss else "")
          + "." + (f" FMM3D failed (no output): {len(failed)} ({'; '.join(failed)})." if failed else ""))


def split_pair(text):
    parts = [common.number(x.strip()) for x in (text or "").split("/")]
    return parts if len(parts) == 2 else [None, None]


def cross(dirs):
    print("| workload | k D | density | class | ε | reference φ, ∇φ | ours all φ, ∇φ / ε | ours worst box φ, ∇φ / ε "
          "| FMM3D default all φ, ∇φ / eps | FMM3D default worst box / eps | read |")
    print("| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    all_max = box_max = fmm3d_box = 0.0
    where_all = where_box = ""
    read = limited_n = 0
    for case, rows, reference, _ in cases(dirs):
        name, kd, density = label(case)
        klass = isa(rows)
        if reference is None:
            continue
        ref = max(reference[2], reference[3])
        for token, group in by_eps(rows).items():
            eps = float(token)
            limited = ref > eps / 100
            cells = {}
            for r in group:
                code = "ours" if r.code.startswith("ours") else r.code.split()[-1]
                all_phi, all_grad = common.number(r.row.get("all φ")), common.number(r.row.get("all ∇φ"))
                box = split_pair(r.row.get("worst box φ / ε, ∇φ / ε"))
                if not limited and code == "ours":
                    read += 1
                    if all_phi is not None and all_grad is not None and max(all_phi, all_grad) / eps > all_max:
                        all_max = max(all_phi, all_grad) / eps
                        where_all = f"{name} {kd} {density} {klass} {token}"
                    if None not in box and max(box) > box_max:
                        box_max = max(box)
                        where_box = f"{name} {kd} {density} {klass} {token}"
                elif not limited and code == "default" and None not in box:
                    fmm3d_box = max(fmm3d_box, *box)
                cells[code] = (f"{ratio(all_phi, eps)}, {ratio(all_grad, eps)}",
                               ", ".join("–" if b is None else f"{b:g}" for b in box))
            limited_n += limited
            ours, default = cells.get("ours", ("–", "–")), cells.get("default", ("–", "–"))
            print(f"| {name} | {kd} | {density} | {klass} | {token} | {reference[2]:.2e}, {reference[3]:.2e} "
                  f"| {ours[0]} | {ours[1]} | {default[0]} | {default[1]} "
                  f"| {'ref-limited' if limited else 'run'} |")
    print()
    print(f"Read where the reference does not limit ({read} of {read + limited_n} case × ε): ours all-target "
          f"ℓ2 at most {all_max:.3g} ε ({where_all}), worst box at most {box_max:.3g} ε ({where_box}); FMM3D "
          f"default's worst box at most {fmm3d_box:.3g} eps.")


def time(dirs):
    print("| workload | k D | density | class | ε | ours build s | ours run s | ours both s | FMM3D default s "
          "| FMM3D fastker s |")
    print("| --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: |")
    for case, rows, _, _ in cases(dirs):
        name, kd, density = label(case)
        klass = isa(rows)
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
            print(f"| {name} | {kd} | {density} | {klass} | {token} | {f(cells.get('build'))} "
                  f"| {f(cells.get('run'))} | {f(both)} | {f(cells.get('default'))} | {f(cells.get('fastker'))} |")


def main():
    tables = {"check": check, "gate": gate, "cross": cross, "time": time}
    if len(sys.argv) < 3 or sys.argv[1] not in tables:
        print(__doc__, file=sys.stderr)
        sys.exit(2)
    tables[sys.argv[1]](sys.argv[2:])


if __name__ == "__main__":
    main()
