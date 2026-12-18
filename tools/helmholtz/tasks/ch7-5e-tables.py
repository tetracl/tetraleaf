#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch7-5e-tables.py: the tables of Helmholtz CH7.5e (docs/helmholtz/tasks/CH7.5e.md)
from the outputs of `tools/helmholtz/tasks/ch7-5e-runs.sh sweep` (`layout_sweep --part auto`, one
`auto:` line per p in each `sweep-<prec>-<dist>-<n>-<i>.md`).

    tools/helmholtz/tasks/ch7-5e-tables.py <sweep dir>
    tools/helmholtz/tasks/ch7-5e-tables.py d9 <d9 dir>
    tools/helmholtz/tasks/ch7-5e-tables.py selftest

Prints, per precision:
  times    per p and (distribution, N): the evaluation's ratio PlaneWave / Auto (today), the median
           over the launches (each launch's ratio of the medians of its 2 x 10 evaluations), with
           the smallest and largest launch;
  m2l      the same for the M2L kind time, and the builds' seconds at N = 10^6;
  errors   per p the largest ratio over every launch, N and distribution of PlaneWave's relative
           l2 errors at the samples to Auto (today)'s, phi and grad, and whether every launch kept
           Auto's near pairs;
  rule     the plan's decision rule applied (docs/helmholtz/tasks/CH7.5e.md, "Decision rule"):
           1. errors within 1.1x; 2. ratio <= 0.97 on both distributions at 10^6 (and 10^7 where
           run), the contiguous range ending at the largest p; 3. an N term only if a smaller N gives
           > 1.03 at an entered p; 4. 0.97 < ratio <= 1.03 at 10^6 stays Dense.

`d9` reads `tools/helmholtz/tasks/ch7-5e-runs.sh d9`'s `tetraleaf-bench` reports (`d9-p<p>-<i>-<A|B>.report.md`):
per precision and p the strategies, the evaluation's median of the runs' medians per side with their
range, B / A, and D9's reading (roadmap D9: one-sided, B slower than A by more than A's spread, max -
min of its runs' medians, is outside; a row whose strategy the rule
changed is reported with its gain, not read against D9), the M2L kind (`sync`, the median of the runs'
means) and the errors.

Python 3.9 standard library only; tables with tools/helmholtz/common.py.
"""

import re
import statistics
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

ERROR_BOUND = 1.1
ENTER = 0.97
TIE = 1.03
DECIDING_N = 1_000_000
_PAIR = re.compile(r"(\w+)=(\S+)")


def auto_lines(text):
    """The `auto:` lines of one output, each as a dict of its key=value pairs."""
    return [
        dict(_PAIR.findall(line[len("auto:"):]))
        for line in text.splitlines()
        if line.startswith("auto: precision=")
    ]


def collect(paths):
    """{(precision, dist, n, p): [line, …]} over the files, one line per launch."""
    rows = defaultdict(list)
    for path in paths:
        for line in auto_lines(Path(path).read_text()):
            key = (line["precision"], line["dist"], int(line["n"]), int(line["p"]))
            rows[key].append(line)
    return rows


def ratio(line, a, b):
    return common.number(line[b]) / common.number(line[a])


def summary(lines, a="a_ms", b="b_ms"):
    values = [ratio(line, a, b) for line in lines]
    return statistics.median(values), min(values), max(values)


def error_ratio(lines):
    worst = 0.0
    for line in lines:
        worst = max(worst, ratio(line, "a_phi", "b_phi"), ratio(line, "a_grad", "b_grad"))
    return worst


def rule(rows, precision):
    """The decision rule's reading for one precision: (entered ps, N term or None, notes)."""
    keys = [k for k in rows if k[0] == precision]
    dists = sorted({k[1] for k in keys})
    ns = sorted({k[2] for k in keys})
    ps = sorted({k[3] for k in keys})
    notes = []
    enters = {}
    for p in ps:
        lines = [line for k in keys if k[3] == p for line in rows[k]]
        if any(line["near_equal"] != "true" for line in lines):
            notes.append(f"p = {p}: the near pairs differ in a launch, out")
            enters[p] = False
            continue
        errors = error_ratio(lines)
        if errors > ERROR_BOUND:
            notes.append(f"p = {p}: errors {errors:.3f}x > {ERROR_BOUND}, out")
            enters[p] = False
            continue
        deciding = [n for n in ns if n >= DECIDING_N and any((precision, d, n, p) in rows for d in dists)]
        medians = [summary(rows[(precision, d, n, p)])[0] for d in dists for n in deciding
                   if (precision, d, n, p) in rows]
        missing = [(d, n) for d in dists for n in deciding if (precision, d, n, p) not in rows]
        if not medians or any(n == DECIDING_N for _, n in missing):
            notes.append(f"p = {p}: not run at N = 10^6 on both distributions")
            enters[p] = False
            continue
        worst = max(medians)
        enters[p] = worst <= ENTER
        if ENTER < worst <= TIE:
            notes.append(f"p = {p}: tie ({worst:.3f} at N >= 10^6), stays Dense")
        elif worst > TIE:
            notes.append(f"p = {p}: Dense faster ({worst:.3f} at N >= 10^6)")
    entered = []
    for p in reversed(ps):
        if not enters.get(p):
            break
        entered.append(p)
    entered.reverse()
    for p in ps:
        if enters.get(p) and p not in entered:
            notes.append(f"p = {p}: wins below a gap, reported, not adopted")
    term = None
    small = [n for n in ns if n < DECIDING_N]
    losing = [
        (p, d, n, summary(rows[(precision, d, n, p)])[0])
        for p in entered for d in dists for n in small
        if (precision, d, n, p) in rows and summary(rows[(precision, d, n, p)])[0] > TIE
    ]
    if losing:
        for p, d, n, r in losing:
            notes.append(f"p = {p}: {d} N = {n}: {r:.3f} > {TIE}: an N term")
        candidates = []
        for n_star in ns:
            ok = all(
                summary(rows[(precision, d, n, p)])[0] <= 1.0
                for p in entered for d in dists for n in ns
                if n >= n_star and (precision, d, n, p) in rows
            )
            if ok:
                candidates.append(n_star)
        term = min(candidates) if candidates else None
    else:
        below = [
            (p, d, n, summary(rows[(precision, d, n, p)])[0])
            for p in entered for d in dists for n in small
            if (precision, d, n, p) in rows and summary(rows[(precision, d, n, p)])[0] > 1.0
        ]
        for p, d, n, r in below:
            notes.append(f"p = {p}: {d} N = {n}: {r:.3f}, a loss below {TIE}, no N term")
    return entered, term, notes


def report(rows):
    for precision in sorted({k[0] for k in rows}, reverse=True):
        keys = [k for k in rows if k[0] == precision]
        dists = sorted({k[1] for k in keys})
        ns = sorted({k[2] for k in keys})
        ps = sorted({k[3] for k in keys})
        columns = [(d, n) for d in dists for n in ns]
        for title, a, b in [("evaluation", "a_ms", "b_ms"), ("M2L", "a_m2l_ms", "b_m2l_ms")]:
            print(f"## {precision}: {title}, PlaneWave / Auto (today), median of the launches [min–max]")
            print()
            print("| p | " + " | ".join(f"{d} {n:.0e}" for d, n in columns) + " |")
            print("| ---: | " + " | ".join("---:" for _ in columns) + " |")
            for p in ps:
                row = []
                for d, n in columns:
                    lines = rows.get((precision, d, n, p))
                    if not lines:
                        row.append("–")
                        continue
                    m, lo, hi = summary(lines, a, b)
                    row.append(f"{m:.2f} [{lo:.2f}–{hi:.2f}] ({len(lines)})")
                print(f"| {p} | " + " | ".join(row) + " |")
            print()
        print(f"## {precision}: errors and builds")
        print()
        print("| p | errors PlaneWave / Auto, largest (φ, ∇φ; relative ℓ2 at the samples) | near pairs kept | "
              "Auto ms 10^6 cube | PlaneWave ms 10^6 cube | Auto build s 10^6 cube | PlaneWave build s 10^6 cube |")
        print("| ---: | ---: | --- | ---: | ---: | ---: | ---: |")
        for p in ps:
            lines = [line for k in keys if k[3] == p for line in rows[k]]
            kept = all(line["near_equal"] == "true" for line in lines)
            cube = rows.get((precision, "cube", DECIDING_N, p), [])
            med = lambda key: statistics.median(common.number(line[key]) for line in cube) if cube else float("nan")  # noqa: E731
            print(f"| {p} | {error_ratio(lines):.3f} | {'yes' if kept else 'NO'} | {med('a_ms'):.2f} | "
                  f"{med('b_ms'):.2f} | {med('a_build_s'):.2f} | {med('b_build_s'):.2f} |")
        print()
        entered, term, notes = rule(rows, precision)
        print(f"## {precision}: the rule")
        print()
        if entered:
            print(f"- PlaneWave at p = {entered[0]}–{entered[-1]}"
                  + (f", N >= {term:.0e}" if term else ", no N term"))
        else:
            print("- PlaneWave nowhere: Dense stays")
        for note in notes:
            print(f"- {note}")
        print()


def d9_rows(paths):
    """{(precision, p, side): [summary row + M2L, …]} over the bench reports, one per launch."""
    out = defaultdict(list)
    for path in paths:
        side = Path(path).name.split(".")[0].rsplit("-", 1)[1]
        found = common.tables(path)
        summary_table = common.find_table(found, "Summary", "backend")
        kinds = common.find_table(found, "Per operator kind", "backend")
        m2l = {(r["precision"], r["p"]): r["M2L"] for r in kinds.rows} if kinds else {}
        for row in summary_table.rows:
            row = dict(row, m2l=m2l.get((row["precision"], row["p"]), "nan"))
            out[(row["precision"], int(row["p"]), side)].append(row)
    return out


def d9(rows):
    print("| precision, p | strategy A → B | A median ms (runs, range) | B median ms (runs, range) | B / A | "
          "limit ms | reading | M2L ms A → B | error φ A → B | bit-identical |")
    print("| --- | --- | ---: | ---: | ---: | ---: | --- | --- | --- | --- |")
    for precision, p in sorted({(k[0], k[1]) for k in rows}, key=lambda k: (k[0], k[1])):
        a, b = rows.get((precision, p, "A"), []), rows.get((precision, p, "B"), [])
        if not a or not b:
            continue
        med = lambda side, key: [common.number(r[key]) for r in side]  # noqa: E731
        am, bm = med(a, "median (ms)"), med(b, "median (ms)")
        A, B = statistics.median(am), statistics.median(bm)
        limit = max(am) - min(am)
        sa = sorted({r["strategy"] for r in a})
        sb = sorted({r["strategy"] for r in b})
        changed = sa != sb
        if changed:
            reading = f"rule changed: {A / B:.2f}x faster" if B < A else f"rule changed: {B / A:.2f}x slower"
        else:
            reading = "within" if B - A <= limit else "**outside**"
        bits = all(r["bit-identical"] == "yes" for r in a + b)
        print(f"| {precision}, {p} | {'/'.join(sa)} → {'/'.join(sb)} | {A:.3f} ({len(am)}, {min(am):.2f}–{max(am):.2f}) | "
              f"{B:.3f} ({len(bm)}, {min(bm):.2f}–{max(bm):.2f}) | {B / A:.3f} | {limit:.2f} | {reading} | "
              f"{statistics.median(med(a, 'm2l')):.3f} → {statistics.median(med(b, 'm2l')):.3f} | "
              f"{a[0]['error φ']} → {b[0]['error φ']} | {'yes' if bits else 'NO'} |")


def selftest():
    text = (
        "## auto, f64, p = 8\n\n"
        "auto: precision=f64 dist=cube n=1000000 p=8 a_strategy=Dense b_strategy=PlaneWave "
        "a_ms=10.0 b_ms=8.0 ratio=0.8 a_m2l_ms=5 b_m2l_ms=2 a_phi=1e-5 b_phi=1.05e-5 "
        "a_grad=2e-5 b_grad=2e-5 a_build_s=1 b_build_s=0.2 near_equal=true\n"
    )
    lines = auto_lines(text)
    assert len(lines) == 1 and lines[0]["p"] == "8" and lines[0]["near_equal"] == "true"
    rows = defaultdict(list)
    for d in ["cube", "plummer"]:
        for p, r in [(4, 1.05), (6, 0.9), (8, 0.8)]:
            for n, small in [(10_000, 1.0), (1_000_000, 0.0)]:
                line = dict(lines[0], dist=d, p=str(p), n=str(n), b_ms=str(10.0 * (r + small * 0.1)))
                rows[("f64", d, n, p)].append(line)
    entered, term, notes = rule(rows, "f64")
    assert entered == [6, 8] and term is None, (entered, term, notes)
    # A loss above 3 % at a small N gives an N term.
    for d in ["cube", "plummer"]:
        rows[("f64", d, 10_000, 8)][0]["b_ms"] = "11.0"
    entered, term, notes = rule(rows, "f64")
    assert entered == [6, 8] and term == 1_000_000, (entered, term, notes)
    print("selftest: ok")


def main():
    if sys.argv[1:] == ["selftest"]:
        selftest()
        return
    if len(sys.argv) == 3 and sys.argv[1] == "d9":
        d9(d9_rows(sorted(Path(sys.argv[2]).glob("d9-*.report.md"))))
        return
    if len(sys.argv) != 2:
        print(__doc__)
        sys.exit(2)
    rows = collect(sorted(Path(sys.argv[1]).glob("sweep-*.md")))
    report(rows)


if __name__ == "__main__":
    main()
