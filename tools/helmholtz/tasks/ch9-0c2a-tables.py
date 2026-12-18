#!/usr/bin/env python3
"""The report tables of Helmholtz CH9.0c2a, the FMM's dipole P2P on the SIMD kernels (docs/helmholtz/tasks/CH9.0c2a.md),
from the outputs of `tools/helmholtz/tasks/ch9-0c2a-runs.sh`:

    tools/helmholtz/tasks/ch9-0c2a-tables.py ratios <out-dir>…    the stages accuracy and avx2
    tools/helmholtz/tasks/ch9-0c2a-tables.py fmm <out-dir>…       the stage fmm
    tools/helmholtz/tasks/ch9-0c2a-tables.py selftest

ratios: per case of <out-dir>/auto (`helmholtz-<case>.md`, and the `-avx2` files of the stage avx2) and ε, our relative ℓ2
errors of φ and ∇φ at the samples (§9.1, against `direct_sum_dipoles`) with the kernels and with the reference
(<out-dir>/reference, `main`'s binary, the same file name), their ratios, and the plan's pass: e_kernel ≤ 1.01 e_reference +
1e-15 for both. A last block gives the counts, the largest ratios and the rows the 1e-15 floor decided. Exits 1 if a row
fails or a file is missing.

fmm: per case (fmm-complex, fmm-real) and setting (A the kernels, B `main`'s reference dipole P2P), every launch's evaluation
seconds (`compare`'s run, the last of three evaluations) and the P2P level calls' seconds (the "Levels" table's P2P,
summed over the levels, each the slowest rank's), their medians and B over A.

Python 3.9 standard library only.
"""

import statistics
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

RATIO = 1.01
FLOOR = 1e-15
EPS = ("1e-3", "1e-6", "1e-8")


def ours(path):
    """Our rows of a compare output, by ε."""
    return {r.eps: r for r in common.compare_rows(path) if r.code.startswith("ours")}


def passes(kernel, reference):
    """The plan's reading for one error; and whether the floor decided it."""
    ok = kernel <= RATIO * reference + FLOOR
    by_floor = ok and kernel > RATIO * reference
    return ok, by_floor


def ratio_rows(out_dir):
    """(name, ε, isa, φ kernel, φ reference, ∇φ kernel, ∇φ reference) for every case and ε, and the missing files."""
    out_dir = Path(out_dir)
    rows, missing = [], []
    for path in sorted((out_dir / "auto").glob("helmholtz-*.md")):
        name = path.name[len("helmholtz-"):-len(".md")]
        reference = out_dir / "reference" / path.name
        if not reference.exists():
            missing.append(str(reference))
            continue
        mine, theirs = ours(path), ours(reference)
        for e in EPS:
            a, b = mine.get(e), theirs.get(e)
            if a is None or b is None or None in (a.phi, a.grad, b.phi, b.grad):
                missing.append(f"{path} or {reference} at {e}")
                continue
            if (a.code, a.p) != (b.code, b.p):
                missing.append(f"{path} at {e}: not the reference's class and degrees ({a.code}, {a.p} against "
                               f"{b.code}, {b.p})")
                continue
            isa = a.code[a.code.find("(") + 1:a.code.find(")")] if "(" in a.code else "?"
            rows.append((name, e, isa, a.phi, b.phi, a.grad, b.grad))
    return rows, missing


def cmd_ratios(dirs):
    print("| case | ε | P2P | φ kernel | φ reference | ratio | ∇φ kernel | ∇φ reference | ratio | pass |")
    print("| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |")
    bad, floor, missing_all, worst = 0, [], [], (0.0, "")
    count = 0
    for d in dirs:
        rows, missing = ratio_rows(d)
        missing_all += missing
        for name, e, isa, pk, pr, gk, gr in rows:
            count += 1
            (ok_p, f_p), (ok_g, f_g) = passes(pk, pr), passes(gk, gr)
            ok = ok_p and ok_g
            bad += not ok
            if f_p or f_g:
                floor.append(f"{name} {e}")
            rp = pk / pr if pr else (1.0 if pk == pr else float("inf"))
            rg = gk / gr if gr else (1.0 if gk == gr else float("inf"))
            for r in (rp, rg):
                if r > worst[0]:
                    worst = (r, f"{name} {e} ({isa})")
            print(f"| {name} | {e} | {isa} | {pk:.3e} | {pr:.3e} | {rp:.6f} | {gk:.3e} | {gr:.3e} | {rg:.6f} | "
                  f"{'yes' if ok else '**no**'} |")
    print()
    print(f"{count} rows, {bad} outside 1.01× the reference's (+ 1e-15); the largest ratio {worst[0]:.6f} ({worst[1]}); "
          f"rows the floor decided: {', '.join(floor) if floor else 'none'}")
    for m in missing_all:
        print(f"missing: {m}")
    return 1 if bad or missing_all else 0


def p2p_seconds(path):
    """The P2P level calls' seconds of a compare output (its one ε), summed over the levels."""
    return sum(level.seconds.get("P2P", 0.0) for level in common.compare_levels(path))


def fmm_launches(out_dir):
    """{(case, setting): [(n, evaluation seconds, P2P seconds)]} of <out-dir>/fmm."""
    found = {}
    for path in sorted(Path(out_dir, "fmm").glob("fmm-*-[AB].*.md")):
        stem = path.name[:-len(".md")]
        name, n = stem.rsplit(".", 1)
        case, setting = name.rsplit("-", 1)
        rows = list(ours(path).values())
        if not rows or rows[0].run is None:
            continue
        found.setdefault((case, setting), []).append((int(n), rows[0].run, p2p_seconds(path)))
    return found


def cmd_fmm(dirs):
    print("| directory | case | setting | launches | evaluation s | median | P2P s | median |")
    print("| --- | --- | --- | ---: | --- | ---: | --- | ---: |")
    summary = []
    for d in dirs:
        found = fmm_launches(d)
        for case in sorted({c for c, _ in found}):
            medians = {}
            for setting in ("A", "B"):
                runs = sorted(found.get((case, setting), []))
                if not runs:
                    continue
                ev = [r[1] for r in runs]
                p2p = [r[2] for r in runs]
                medians[setting] = (statistics.median(ev), statistics.median(p2p))
                label = "kernels" if setting == "A" else "reference (main)"
                print(f"| {d} | {case} | {label} | {len(runs)} | {', '.join(f'{x:.3f}' for x in ev)} | "
                      f"{medians[setting][0]:.3f} | {', '.join(f'{x:.3f}' for x in p2p)} | {medians[setting][1]:.3f} |")
            if "A" in medians and "B" in medians:
                summary.append((d, case, medians["B"][0] / medians["A"][0], medians["B"][1] / medians["A"][1]))
    print()
    print("| directory | case | evaluation: reference / kernels | P2P: reference / kernels |")
    print("| --- | --- | ---: | ---: |")
    for d, case, ev, p2p in summary:
        print(f"| {d} | {case} | {ev:.2f} | {p2p:.2f} |")
    return 0


def selftest():
    def compare_output(eps_rows, levels):
        lines = ["Machine: test", "", "| Workload | N | kD | ε | code | threads | p by level | build s | run s | φ | ∇φ | "
                 "checksum | memory GB |", "| --- | ---: | --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: | --- | ---: |"]
        for e, phi, grad, run in eps_rows:
            lines.append(f"| W1 | 100 | 10 | {e} | ours (neon) | 1 × 6 | 0×2, 3 | 0.5 | {run} | {phi} | {grad} | abc | 0.1 |")
        lines += ["", "## Levels", "", "| ε | level | abs(k) w | p | V pairs | M2L | " + " | ".join(common.LEVEL_KINDS) + " |",
                  "| --- |" + " --- |" * (5 + len(common.LEVEL_KINDS))]
        for level, p2p in levels:
            kinds = ["0.1"] * len(common.LEVEL_KINDS)
            kinds[common.LEVEL_KINDS.index("P2P")] = str(p2p)
            lines.append(f"| 1e-6 | {level} | 1.0 | 3 | 10 | RCR | " + " | ".join(kinds) + " |")
        return "\n".join(lines) + "\n"

    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp)
        (out / "auto").mkdir()
        (out / "reference").mkdir()
        rows = [("1e-3", 2.0e-4, 3.0e-4, 1.0), ("1e-6", 2.0e-7, 3.0e-7, 1.0), ("1e-8", 2.0e-9, 3.0e-9, 1.0)]
        (out / "reference" / "helmholtz-w1-kd10-dipoles-random.md").write_text(compare_output(rows, []))
        (out / "auto" / "helmholtz-w1-kd10-dipoles-random.md").write_text(compare_output(rows, []))
        slightly = [(e, phi * 1.005, grad, run) for e, phi, grad, run in rows]
        (out / "auto" / "helmholtz-w1-kd10-dipoles-random-avx2.md").write_text(compare_output(slightly, []))
        (out / "reference" / "helmholtz-w1-kd10-dipoles-random-avx2.md").write_text(compare_output(rows, []))
        found, missing = ratio_rows(out)
        assert not missing, missing
        assert len(found) == 6, found
        assert all(passes(r[3], r[4])[0] and passes(r[5], r[6])[0] for r in found)
        worse = [(e, phi * 1.02, grad, run) for e, phi, grad, run in rows]
        (out / "auto" / "helmholtz-w1-kd10-dipoles-random.md").write_text(compare_output(worse, []))
        found, _ = ratio_rows(out)
        assert sum(not passes(r[3], r[4])[0] for r in found) == 3
        assert passes(1e-16, 1e-17) == (True, True)
        (out / "auto" / "helmholtz-w1-kd30-dipoles-random.md").write_text(compare_output(rows, []))
        _, missing = ratio_rows(out)
        assert len(missing) == 1, missing
        fmm = out / "fmm"
        fmm.mkdir()
        for name, run, p2p in [("fmm-complex-A.1", 1.0, 0.2), ("fmm-complex-B.1", 2.0, 1.2),
                               ("fmm-complex-B.2", 2.2, 1.3), ("fmm-complex-A.2", 1.1, 0.25)]:
            (fmm / f"{name}.md").write_text(compare_output([("1e-6", 1e-7, 1e-7, run)], [(2, p2p / 2), (3, p2p / 2)]))
        launches = fmm_launches(out)
        assert sorted(launches) == [("fmm-complex", "A"), ("fmm-complex", "B")], launches
        assert launches[("fmm-complex", "B")][1] == (2, 2.2, 1.3), launches
        assert abs(p2p_seconds(fmm / "fmm-complex-A.2.md") - 0.25) < 1e-12
    print("selftest passed")
    return 0


def main(argv):
    if len(argv) >= 2 and argv[1] == "selftest":
        return selftest()
    if len(argv) >= 3 and argv[1] in ("ratios", "fmm"):
        return {"ratios": cmd_ratios, "fmm": cmd_fmm}[argv[1]](argv[2:])
    print(__doc__, file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv))
