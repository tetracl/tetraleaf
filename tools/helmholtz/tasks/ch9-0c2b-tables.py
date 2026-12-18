#!/usr/bin/env python3
"""The report tables of Helmholtz CH9.0c2b, the dipoles' prices (docs/helmholtz/tasks/CH9.0c2b.md), from the outputs of
`tools/helmholtz/tasks/ch9-0c2b-runs.sh`:

    tools/helmholtz/tasks/ch9-0c2b-tables.py ratios <class-dir>…   the stage ratios, one directory per machine class
    tools/helmholtz/tasks/ch9-0c2b-tables.py ab <class-dir>…       the stage ab
    tools/helmholtz/tasks/ch9-0c2b-tables.py kernel <class-dir>…   the stage kernel (Helmholtz CH9.0c3)
    tools/helmholtz/tasks/ch9-0c2b-tables.py selftest

ratios: per case, kind (P2P, P2M, P2L) and level with at least 10⁴ units, the median seconds of the three charge
launches (A) and the three dipole launches (B) from the table "Work per level and kind" (each the slowest rank's), their
ratio B / A, and that A and B counted the same units (the same tree and near pairs; a mismatch is an error). Then per
class and kind of k (the complex path: w1*, w3*; Yukawa: y*) the constant of each operator, the median over its counted
levels and cases, and the spread (max over min); above 1.25 the line says "spread above 25 %" (the plan's question).

ab: per case, the evaluation's and build + evaluation's medians of A (`--dipole-prices measured`) and B (`charges`),
the spreads (max − min over the median), the ratio A / B and the converted V, W, X pairs of each; then per class the
geometric mean of A / B over the cases whose pairs differ, and the plan's reading: adopt if that mean is at most 1.00 and
no such case's A is slower than B by more than the larger spread.

kernel (Helmholtz CH9.0c3): per case the dipoles' P2M and P2L seconds (the table "Work per level and kind", summed over
the levels, the median of three launches) of A (the batched kernel) and B (`main`'s reference per point), A / B, the
evaluation's medians and A / B, and the errors (the samples, φ and ∇φ) of each; then the plan's reading per class: the
kernel is kept if every case's P2M A < B and every A's errors are at most 1.01× B's.

Python 3.9 standard library only.
"""

import statistics
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

MIN_UNITS = 10_000
KINDS = ("P2P", "P2M", "P2L")
SPREAD = 1.25


def work_rows(path):
    """{(level, kind): (p, count, seconds)} of a launch's table "Work per level and kind"."""
    t = common.find_table(common.tables(path), heading="Work per level and kind")
    found = {}
    for r in t.rows if t else []:
        try:
            key = (int(r["level"]), r["kind"])
            found[key] = (int(r["p"]), int(r["count"]), float(r["seconds"]))
        except (KeyError, ValueError):
            continue
    return found


def launches(stage_dir, case, setting):
    """The launches of <case>-<setting>.<n>.md, in order."""
    return sorted(Path(stage_dir).glob(f"{case}-{setting}.*.md"), key=lambda p: int(p.name.rsplit(".", 2)[1]))


def cases(stage_dir):
    return sorted({p.name.rsplit("-", 1)[0] for p in Path(stage_dir).glob("*-[AB].*.md")})


def kind_of_k(case):
    return "Yukawa" if case.startswith("y") else "complex"


def case_ratios(stage_dir, case):
    """[(kind, level, p, count, A median s, B median s, ratio)] and the mismatches of counts."""
    a = [work_rows(p) for p in launches(stage_dir, case, "A")]
    b = [work_rows(p) for p in launches(stage_dir, case, "B")]
    rows, problems = [], []
    if not a or not b:
        return rows, [f"{case}: no launches"]
    for key in sorted(a[0]):
        level, kind = key
        if kind not in KINDS:
            continue
        p, count, _ = a[0][key]
        if count < MIN_UNITS:
            continue
        counts = {run[key][1] for run in a + b if key in run}
        if counts != {count} or any(key not in run for run in a + b):
            problems.append(f"{case} level {level} {kind}: counts differ {sorted(counts)}")
            continue
        sa = statistics.median(run[key][2] for run in a)
        sb = statistics.median(run[key][2] for run in b)
        rows.append((kind, level, p, count, sa, sb, sb / sa if sa > 0 else float("inf")))
    return rows, problems


def constants(per_case):
    """{(kind of k, kind): (median, min, max, n)} from {case: rows}."""
    groups = {}
    for case, rows in per_case.items():
        for kind, *_rest, ratio in rows:
            groups.setdefault((kind_of_k(case), kind), []).append(ratio)
    return {k: (statistics.median(v), min(v), max(v), len(v)) for k, v in groups.items()}


def cmd_ratios(dirs):
    bad = 0
    for d in dirs:
        stage = Path(d) / "ratios"
        per_case = {}
        print(f"### {d}")
        print()
        print("| case | kind | level | p | units | charges s | dipoles s | dipoles / charges |")
        print("| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |")
        for case in cases(stage):
            rows, problems = case_ratios(stage, case)
            per_case[case] = rows
            for kind, level, p, count, sa, sb, ratio in rows:
                print(f"| {case} | {kind} | {level} | {p} | {count} | {sa:.4f} | {sb:.4f} | {ratio:.3f} |")
            for problem in problems:
                bad += 1
                print(f"problem: {problem}")
        print()
        print("| kind of k | operator | constant (median) | min | max | levels | spread |")
        print("| --- | --- | ---: | ---: | ---: | ---: | --- |")
        for (k, kind), (med, lo, hi, n) in sorted(constants(per_case).items()):
            spread = hi / lo if lo > 0 else float("inf")
            note = "spread above 25 %" if spread > SPREAD else f"{spread:.2f}"
            print(f"| {k} | {kind} | {med:.3f} | {lo:.3f} | {hi:.3f} | {n} | {note} |")
        print()
    return 1 if bad else 0


def ab_launch(path):
    """(evaluation s, build + evaluation s, (V converted, W entries, X entries), (φ, ∇φ)) of an `ab` launch: the times,
    the W and X entries left and the errors (§9.1, the samples) from the table "Leaves", the converted V pairs from
    "Near pairs"' Σ row."""
    ts = common.tables(path)
    leaves = common.find_table(ts, heading="Leaves")
    near = common.find_table(ts, heading="Near pairs")
    if not leaves or not leaves.rows or not near:
        return None
    r = leaves.rows[0]
    v = next((row.get("converted") for row in near.rows if row.get("level") == "Σ"), None)
    evaluation, build = common.number(r.get("evaluate s")), common.number(r.get("build s"))
    total = None if evaluation is None or build is None else evaluation + build
    pairs = (v, r.get("W entries"), r.get("X entries"))
    return evaluation, total, pairs, (common.number(r.get("φ")), common.number(r.get("∇φ")))


def spread(values):
    m = statistics.median(values)
    return (max(values) - min(values)) / m if m else 0.0


def cmd_ab(dirs):
    for d in dirs:
        stage = Path(d) / "ab"
        print(f"### {d}")
        print()
        print("| case | evaluation s A (measured) | B (charges) | A / B | spreads A, B | build + evaluation A / B | "
              "V conv., W, X entries A | B | largest error A |")
        print("| --- | ---: | ---: | ---: | --- | ---: | --- | --- | ---: |")
        counted, slower, outside = [], [], []
        for case in cases(stage):
            a = [x for x in (ab_launch(p) for p in launches(stage, case, "A")) if x]
            b = [x for x in (ab_launch(p) for p in launches(stage, case, "B")) if x]
            if not a or not b or None in [x[0] for x in a + b]:
                print(f"| {case} | missing | | | | | | | |")
                continue
            ea, eb = [x[0] for x in a], [x[0] for x in b]
            ta, tb = [x[1] for x in a], [x[1] for x in b]
            ma, mb = statistics.median(ea), statistics.median(eb)
            sa, sb = spread(ea), spread(eb)
            same = a[0][2] == b[0][2]
            error = max(max(x[3]) for x in a)
            if error > 1e-6:
                outside.append(case)
            print(f"| {case} | {ma:.3f} | {mb:.3f} | {ma / mb:.3f} | {sa:.1%}, {sb:.1%} | "
                  f"{statistics.median(ta) / statistics.median(tb):.3f} | {', '.join(map(str, a[0][2]))} | "
                  f"{', '.join(map(str, b[0][2]))}{' (same)' if same else ''} | {error:.2e} |")
            if not same:
                counted.append(ma / mb)
                if ma > mb * (1 + max(sa, sb)):
                    slower.append(case)
        print()
        if outside:
            print(f"errors above ε = 1e-6 under the measured prices: {', '.join(outside)}")
        if counted:
            mean = common.gmean(counted)
            adopt = mean <= 1.0 and not slower
            print(f"{len(counted)} cases whose pairs differ; geometric mean A / B {mean:.3f}; slower beyond the spread: "
                  f"{', '.join(slower) if slower else 'none'}; reading: {'adopt' if adopt else 'keep Charges'}")
        else:
            print("no case's pairs differ: no change")
        print()
    return 0


LEAVES_RATIO = 1.01


def kind_seconds(path, kind):
    """The seconds of `kind` summed over the levels of a launch's work table."""
    return sum(s for (_, k), (_, _, s) in work_rows(path).items() if k == kind)


def cmd_kernel(dirs):
    for d in dirs:
        stage = Path(d) / "kernel"
        print(f"### {d}")
        print()
        print("| case | P2M s A (kernel) | B (reference) | A / B | P2L s A | B | evaluation s A | B | A / B | "
              "φ, ∇φ error A | B |")
        print("| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- |")
        keep, failing = True, []
        for case in cases(stage):
            la, lb = launches(stage, case, "A"), launches(stage, case, "B")
            a = [x for x in (ab_launch(p) for p in la) if x]
            b = [x for x in (ab_launch(p) for p in lb) if x]
            if not a or not b or None in [x[0] for x in a + b]:
                print(f"| {case} | missing | | | | | | | | | |")
                keep = False
                failing.append(f"{case} missing")
                continue
            pa = statistics.median(kind_seconds(p, "P2M") for p in la)
            pb = statistics.median(kind_seconds(p, "P2M") for p in lb)
            qa = statistics.median(kind_seconds(p, "P2L") for p in la)
            qb = statistics.median(kind_seconds(p, "P2L") for p in lb)
            ea = statistics.median(x[0] for x in a)
            eb = statistics.median(x[0] for x in b)
            err_a, err_b = a[0][3], b[0][3]
            print(f"| {case} | {pa:.4f} | {pb:.4f} | {pa / pb if pb else float('inf'):.3f} | {qa:.4f} | {qb:.4f} | "
                  f"{ea:.3f} | {eb:.3f} | {ea / eb:.3f} | {err_a[0]:.3e}, {err_a[1]:.3e} | "
                  f"{err_b[0]:.3e}, {err_b[1]:.3e} |")
            if not pa < pb:
                keep = False
                failing.append(f"{case} P2M")
            for run in a:
                for x, y in zip(run[3], err_b):
                    if x is None or y is None or x > LEAVES_RATIO * y:
                        keep = False
                        failing.append(f"{case} errors")
        print()
        print(f"reading: {'keep the kernel' if keep else 'ask: ' + ', '.join(failing)}")
        print()
    return 0


def selftest():
    header = ("| Workload | N | kD | degrees | M2L | ranks × threads | level | p | ran | kind | count | V boxes | seconds | "
              "ns per unit | barriers s | model ns per unit | modelled s |")
    rule = "| --- |" * 17

    def work(rows):
        lines = ["# test", "", "## Work per level and kind", "", header, rule]
        for level, p, kind, count, seconds in rows:
            lines.append(f"| W1 | 1 | 10 | e | x | 1 × 1 | {level} | {p} | x | {kind} | {count} | – | {seconds} | 1 | – | 1 | 1 |")
        return "\n".join(lines) + "\n"

    with tempfile.TemporaryDirectory() as tmp:
        stage = Path(tmp) / "c" / "ratios"
        stage.mkdir(parents=True)
        for n, (fa, fb) in enumerate([(1.0, 1.3), (1.1, 1.4), (0.9, 1.2)], 1):
            (stage / f"w1k100-A.{n}.md").write_text(work([(5, 15, "P2P", 10 ** 8, fa), (5, 15, "P2M", 10 ** 6, fa / 10),
                                                          (4, 15, "P2M", 10, 1.0)]))
            (stage / f"w1k100-B.{n}.md").write_text(work([(5, 15, "P2P", 10 ** 8, fb), (5, 15, "P2M", 10 ** 6, fa)]))
        rows, problems = case_ratios(stage, "w1k100")
        assert not problems, problems
        got = {(r[0], r[1]): r[6] for r in rows}
        assert abs(got[("P2P", 5)] - 1.3) < 1e-12, got
        assert abs(got[("P2M", 5)] - 10.0) < 1e-12, got
        assert ("P2M", 4) not in got, "below MIN_UNITS"
        (stage / "w3k100-A.1.md").write_text(work([(5, 15, "P2P", 10 ** 6, 1.0)]))
        (stage / "w3k100-B.1.md").write_text(work([(5, 15, "P2P", 2 * 10 ** 6, 1.0)]))
        _, problems = case_ratios(stage, "w3k100")
        assert len(problems) == 1, problems
        c = constants({"w1k100": rows, "y10": [("P2P", 5, 15, 10 ** 8, 1.0, 1.2, 1.2)]})
        assert c[("complex", "P2P")][0] == 1.3 and c[("Yukawa", "P2P")][0] == 1.2, c
        assert abs(spread([1.0, 1.1, 0.9]) - 0.2) < 1e-12
        leaves_h = ("| Workload | N | kD | degrees | M2L | ranks × threads | X entries | W entries | build s | evaluate s | φ | "
                    "∇φ |")
        near_h = "| Workload | N | kD | degrees | M2L | ranks × threads | level | converted | evaluate s |"

        def ab_out(evaluation, v, w, x):
            return "\n".join(["# t", "", "## Near pairs", "", near_h, "| --- |" * 9,
                              f"| W1 | 1 | 1 | e | m | 1 × 1 | Σ | {v} | {evaluation} |", "", "## Leaves", "", leaves_h,
                              "| --- |" * 12, f"| W1 | 1 | 1 | e | m | 1 × 1 | {x} | {w} | 0.5 | {evaluation} | 1e-7 | 2e-7 |",
                              ""])
        ab = Path(tmp) / "c" / "ab"
        ab.mkdir()
        for n, (ea, eb) in enumerate([(1.0, 1.1), (1.02, 1.12), (0.98, 1.08)], 1):
            (ab / f"w1k100-A.{n}.md").write_text(ab_out(ea, 10, 3, 4))
            (ab / f"w1k100-B.{n}.md").write_text(ab_out(eb, 12, 3, 4))
        got = ab_launch(ab / "w1k100-A.2.md")
        assert got == (1.02, 1.52, ("10", "3", "4"), (1e-7, 2e-7)), got
    print("selftest passed")
    return 0


def main(argv):
    if len(argv) >= 2 and argv[1] == "selftest":
        return selftest()
    if len(argv) >= 3 and argv[1] in ("ratios", "ab", "kernel"):
        return {"ratios": cmd_ratios, "ab": cmd_ab, "kernel": cmd_kernel}[argv[1]](argv[2:])
    print(__doc__, file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv))
