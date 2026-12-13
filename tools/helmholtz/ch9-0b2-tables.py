#!/usr/bin/env python3
"""The report tables of Helmholtz CH9.0b2, the host FMM's dipoles on W1 and W3 under the library's defaults
(docs/helmholtz/tasks/CH9.0b2.md), from the cases' Markdown that `tools/helmholtz/ch9-0b2-runs.sh` leaves in
its output directories (helmholtz-<case>.md, written by `helmholtz_fmm3d compare`; the stage `fmm3d`'s in
<dir>/fmm3d):

    tools/helmholtz/ch9-0b2-tables.py <table> <dir>…

Tables:
  check   every case file: our three ε rows with both errors, the FMM3D rows its launch asked for, no
          FAILED, the sources dipoles; what is wrong is named; exits 1 if anything is
  gate    per case and ε: our relative ℓ2 errors of φ and ∇φ at the samples (§9.1's measure, against
          `direct_sum_dipoles`) over ε, and whether both are ≤ ε (the plan's reading: no margin); a last
          block with the counts, and per kind of k (real, complex, imaginary) and ε the largest error over ε
  worst   the N cases (default 5, `WORST`) with the largest error over ε, over every ε and class, as the
          runs script's `CASES` (file names without `helmholtz-` and `.md`), one per line
  fmm3d   per case of the stage `fmm3d` and ε: ours and FMM3D default's errors at the samples against the
          same oracle, each over ε, whether FMM3D meets its eps, the crosscheck's worst box over ε of both
          (against FMM3D at 10⁻¹², recorded, not gated) and the reference's own error at the samples
The class (our P2P kernel, `ours (<isa>)`) is a column of each table, so the directories of several machines
may be read together.
Python 3.9 standard library only.
"""

import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common  # noqa: E402


SUFFIXES = ("-charges", "-avx2")


def isa(rows):
    """Our class from our rows' code, `ours (avx512)` → `avx512`."""
    for r in rows:
        if r.code.startswith("ours"):
            return r.code[r.code.find("(") + 1:r.code.rfind(")")] if "(" in r.code else "?"
    return "?"


def kind(case):
    """The kind of k of a case."""
    if case.kim == 0:
        return "real"
    return "imaginary" if case.kre == 0 else "complex"


def kd_text(case):
    """kD as the report writes it."""
    if case.kre == 0:
        return f"{case.kim:g}i"
    return f"{case.kre:g}" if case.kim == 0 else f"{case.kre:g} + {case.kim:g}i"


def cases(dirs):
    """Every dipole case file of the directories: (case, sources, rows, path), in the report's order."""
    found = []
    for d in dirs:
        for path in sorted(Path(d).glob("helmholtz-*.md")):
            # The stage `again`'s files end in their SUFFIX: `-charges` (the charges' error on the case)
            # or `-avx2` (AVX2's class, named in the rows).
            plain, again = path.name, ""
            for suffix in SUFFIXES:
                if plain.endswith(suffix + ".md"):
                    plain, again = plain[:-len(suffix) - 3] + ".md", suffix
            case = common.compare_case(plain)
            sources = common.compare_sources(plain)
            if case is None or sources is None:
                continue
            if again == "-charges":
                sources = ("charges", None)
            found.append((case, sources, common.compare_rows(path), path))
    order = {"real": 0, "complex": 1, "imaginary": 2}
    found.sort(key=lambda c: (c[1], c[0].workload.split(":")[0], c[0].density, c[0].charges,
                              order[kind(c[0])], c[0].kre, c[0].kim, isa(c[2]), str(c[3])))
    return found


def name(path):
    """The case's name as the runs script's CASES takes it."""
    return Path(path).name[len("helmholtz-"):-len(".md")]


def ours(rows):
    """Our rows by ε."""
    return {r.eps: r for r in rows if r.code.startswith("ours")}


def check(dirs):
    bad = 0
    found = cases(dirs)
    for case, sources, rows, path in found:
        problems = []
        text = Path(path).read_text(encoding="utf-8")
        if "FAILED" in text:
            problems.append("FAILED")
        machine = next((line for line in text.splitlines() if line.startswith("Machine:")), "")
        if (sources[0] == "charges") == ("dipoles (" in machine or "charges+dipoles (" in machine):
            problems.append(f"the header's sources are not {sources[0]}")
        mine = ours(rows)
        for e in ("1e-3", "1e-6", "1e-8"):
            r = mine.get(e)
            if r is None or r.phi is None or r.grad is None:
                problems.append(f"no row or error at {e}")
        fmm3d = [r for r in rows if r.code.startswith("FMM3D")]
        log = Path(str(path)[:-3] + ".log")
        asked = log.exists() and "--fmm3d" in log.read_text(encoding="utf-8")
        if asked and len(fmm3d) < 3:
            problems.append(f"{len(fmm3d)} FMM3D rows")
        if problems:
            bad += 1
            print(f"{path}: {'; '.join(problems)}")
    print(f"{len(found)} files, {bad} with problems")
    return 1 if bad else 0


def gate(dirs):
    print("| workload | moments | kD | class | ε | p by level | φ / ε | ∇φ / ε | within ε |")
    print("| --- | --- | --- | --- | --- | --- | ---: | ---: | --- |")
    worst = {}
    counts = [0, 0]
    for case, sources, rows, path in cases(dirs):
        moments = f"{sources[1] or 'random'} {case.charges}"
        if case.density != "random":
            moments += f" ({case.density} μ)"
        if sources[0] == "charges":
            moments = f"charges ({case.charges}), the case of {moments}"
        elif sources[0] != "dipoles":
            moments = f"{sources[0]}: {moments}"
        for e, r in sorted(ours(rows).items(), key=lambda x: -float(x[0])):
            eps = float(e)
            over = [r.phi / eps, r.grad / eps]
            within = max(over) <= 1.0
            counts[0 if within else 1] += 1
            key = (kind(case), e)
            if max(over) > worst.get(key, (0.0, ""))[0]:
                worst[key] = (max(over), f"{case.workload} {kd_text(case)} {moments} {isa(rows)}")
            cell = lambda x: common.bold(f"{x:.3f}", x > 1.0)
            print(f"| {case.workload} | {moments} | {kd_text(case)} | {isa(rows)} | {e} | {r.p} | {cell(over[0])} "
                  f"| {cell(over[1])} | {'yes' if within else '**no**'} |")
    print()
    print(f"{counts[0]} rows within ε, {counts[1]} outside.")
    print()
    print("| k | ε | largest error over ε | case |")
    print("| --- | --- | ---: | --- |")
    for (k, e), (value, where) in sorted(worst.items(), key=lambda x: (x[0][0], -float(x[0][1]))):
        print(f"| {k} | {e} | {value:.3f} | {where} |")
    return 0


def worst_cases(dirs):
    scored = []
    for case, sources, rows, path in cases(dirs):
        values = [max(r.phi, r.grad) / float(e) for e, r in ours(rows).items()
                  if r.phi is not None and r.grad is not None]
        if values:
            scored.append((max(values), name(path)))
    seen = []
    for value, n in sorted(scored, reverse=True):
        if n not in seen:
            seen.append(n)
    for n in seen[:int(os.environ.get("WORST", "5"))]:
        print(n)
    return 0


def fmm3d(dirs):
    print("| workload | kD | class | ε | ours φ / ε | ours ∇φ / ε | FMM3D φ / eps | FMM3D ∇φ / eps | FMM3D meets eps "
          "| worst box ours / ε | worst box FMM3D / eps | reference φ, ∇φ |")
    print("| --- | --- | --- | --- | ---: | ---: | ---: | ---: | --- | --- | --- | --- |")
    for case, sources, rows, path in cases([Path(d) / "fmm3d" for d in dirs]):
        ref = common.compare_reference(path)
        ref_text = f"{ref[2]:.1e}, {ref[3]:.1e}" if ref else "–"
        mine = ours(rows)
        theirs = {r.eps: r for r in rows if r.code == "FMM3D default"}
        for e in sorted(mine, key=lambda x: -float(x)):
            eps = float(e)
            r, f = mine[e], theirs.get(e)
            box = lambda row: row.row.get("worst box φ / ε, ∇φ / ε", "–") if row else "–"
            if f is None or f.phi is None:
                f_cells = "– | – | –"
            else:
                meets = max(f.phi, f.grad) <= eps
                f_cells = f"{f.phi / eps:.3f} | {f.grad / eps:.3f} | {'yes' if meets else '**no**'}"
            print(f"| {case.workload} | {kd_text(case)} | {isa(rows)} | {e} | {r.phi / eps:.3f} | {r.grad / eps:.3f} "
                  f"| {f_cells} | {box(r)} | {box(f)} | {ref_text} |")
    return 0


def main():
    if len(sys.argv) < 3 or sys.argv[1] not in ("check", "gate", "worst", "fmm3d"):
        print(__doc__, file=sys.stderr)
        return 2
    table, dirs = sys.argv[1], [Path(d) for d in sys.argv[2:]]
    return {"check": check, "gate": gate, "worst": worst_cases, "fmm3d": fmm3d}[table](dirs)


if __name__ == "__main__":
    sys.exit(main())
