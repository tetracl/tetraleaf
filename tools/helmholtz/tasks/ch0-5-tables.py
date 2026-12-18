#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch0-5-tables.py: the tables of Helmholtz CH0.5 (spike S5,
docs/helmholtz/tasks/CH0.5.md) from one machine's outputs of `spikes/fft-device/run.sh`
(`accuracy-<backend>.md`, `times-<backend>.md`).

    tools/helmholtz/tasks/ch0-5-tables.py <results-dir> <backend>
    tools/helmholtz/tasks/ch0-5-tables.py selftest

Prints, for the backend (cuda or cpu):
  accuracy  per path and direction, the largest relative ℓ2 per ring against the double-double
            DFT over every (p, N), its largest ratio to the GEMM's on the same (p, N, direction),
            and the plan's pass (≤ 10× the GEMM's and ≤ 10⁻¹³)
  times     per case (p, N host, batch): the best GEMM on the host grid, each FFT path on the
            power of two, in ns per ring, synthesis plus analysis, and the ratios r = FFT / GEMM;
            the twiddles' cost (f64-pi / table) and the grid's share (the GEMM on the power of two
            over the GEMM on the host grid)
  summary   the census-weighted ratio R = Σ s t_FFT / Σ s t_GEMM over the largest batches (the plan's
            reading; the share-weighted mean of r beside it), per FFT path and its accuracy pass

Python 3.9 standard library only; the tables are read with tools/helmholtz/common.py.
"""

import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

GEMMS = ["gemm:simple_unit", "gemm:double_unit", "gemm:tiled"]
FFTS = ["fft:cubek", "fft:f64-pi", "fft:table"]
DIRECTIONS = ["synthesis", "analysis"]
BOUND = 1e-13
FACTOR = 10.0


def accuracy(path):
    """{(p, n, direction): {path: rel ℓ2 vs dd}} from an accuracy output."""
    out = defaultdict(dict)
    for t in common.tables(path):
        if t.header[:1] != ["p"]:
            continue
        for r in t.rows:
            err = common.number(r["rel ℓ2 vs dd"])
            if err is None:
                continue
            key = (int(r["p"]), int(r["N"]), r["direction"])
            name = "product" if r["path"].startswith("product") else r["path"]
            out[key][name] = err
    return out


def accuracy_table(acc):
    """Rows per (path, direction): worst error, worst ratio to the GEMM, pass."""
    worst = defaultdict(lambda: [0.0, 0.0])
    for (p, n, d), errs in acc.items():
        gemm = min((errs[g] for g in GEMMS if g in errs), default=None)
        for name, err in errs.items():
            w = worst[(name, d)]
            w[0] = max(w[0], err)
            if gemm and name in FFTS:
                w[1] = max(w[1], err / gemm)
    lines = [
        "| path | direction | largest rel ℓ2 vs dd | largest ratio to the GEMM | pass |",
        "| --- | --- | --- | --- | --- |",
    ]
    passes = {}
    for name in ["product"] + GEMMS + FFTS:
        for d in DIRECTIONS:
            if (name, d) not in worst:
                continue
            err, ratio = worst[(name, d)]
            ok = err <= BOUND and (name not in FFTS or ratio <= FACTOR)
            passes[name] = passes.get(name, True) and ok
            ratio_cell = f"{ratio:.3g}" if name in FFTS else "–"
            lines.append(f"| {name} | {d} | {err:.2e} | {ratio_cell} | {'yes' if ok else '**no**'} |")
    return lines, passes


def times(path):
    """{(p, n_host, n_pow2, batch, share): {(path, grid): ns per ring summed over directions}}, the
    rings per direction, and the notes (not run, capped)."""
    out = defaultdict(lambda: defaultdict(float))
    seen = defaultdict(lambda: defaultdict(set))
    notes = defaultdict(set)
    for t in common.tables(path):
        if t.header[:2] != ["p", "N host"]:
            continue
        for r in t.rows:
            key = (int(r["p"]), int(r["N host"]), int(r["N pow2"]), r["batch"], float(r["share"]))
            grid = r["grid"].split()[0]
            if r["path"] in FFTS:
                # The FFTs run on the power of two, labelled "host" where N host is one.
                grid = "pow2"
            ns = common.number(r["ns per ring"])
            if r["note"]:
                notes[key].add(f"{r['path']} {grid}: {r['note']}")
            if ns is None:
                continue
            out[key][(r["path"], grid)] += ns
            seen[key][(r["path"], grid)].add(r["direction"])
    # Keep only entries with both directions.
    for key, entries in out.items():
        for k in list(entries):
            if seen[key][k] != set(DIRECTIONS):
                del entries[k]
    return out, notes


def best_gemm(entries, grid):
    found = [(entries[(g, grid)], g) for g in GEMMS if (g, grid) in entries]
    return min(found) if found else (None, None)


def times_table(tim):
    lines = [
        "| p | N host | N pow2 | batch | best GEMM | GEMM ns/ring | cubek | f64-pi | table | r cubek | r f64-pi | r table | f64-pi / table | GEMM pow2 / host |",
        "| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |",
    ]
    for key in sorted(tim, key=lambda k: (k[1], k[0], k[3])):
        p, nh, n2, batch, _share = key
        e = tim[key]
        g, gname = best_gemm(e, "host")
        f = {name: e.get((name, "pow2")) for name in FFTS}

        def cell(x, fmt="{:.2f}"):
            return fmt.format(x) if x is not None else "–"

        def ratio(x):
            return cell(x / g if (x is not None and g) else None)

        g2, _ = best_gemm(e, "pow2")
        tw = f["fft:f64-pi"] / f["fft:table"] if f["fft:f64-pi"] and f["fft:table"] else None
        lines.append(
            f"| {p} | {nh} | {n2} | {batch} | {gname or '–'} | {cell(g)} | {cell(f['fft:cubek'])} | "
            f"{cell(f['fft:f64-pi'])} | {cell(f['fft:table'])} | {ratio(f['fft:cubek'])} | "
            f"{ratio(f['fft:f64-pi'])} | {ratio(f['fft:table'])} | {cell(tw)} | "
            f"{cell(g2 / g if (g2 and g and nh != n2) else None)} |"
        )
    return lines


def summary(tim, passes):
    lines = [
        "| FFT path | accuracy pass | R = Σ s t_FFT / Σ s t_GEMM | share-weighted mean of r | cases | share covered |",
        "| --- | --- | --- | --- | --- | --- |",
    ]
    results = {}
    for name in FFTS:
        num = den = mean = cover = 0.0
        count = 0
        for key, e in tim.items():
            if key[3] != "largest":
                continue
            g, _ = best_gemm(e, "host")
            t = e.get((name, "pow2"))
            if g is None or t is None:
                continue
            s = key[4]
            num += s * t
            den += s * g
            mean += s * t / g
            cover += s
            count += 1
        r = num / den if den else float("nan")
        results[name] = r
        lines.append(
            f"| {name} | {'yes' if passes.get(name) else '**no**'} | {r:.3f} | "
            f"{(mean / cover if cover else float('nan')):.3f} | {count} | {cover:.3f} |"
        )
    return lines, results


def main(directory, backend):
    d = Path(directory)
    acc = accuracy(d / f"accuracy-{backend}.md")
    acc_lines, passes = accuracy_table(acc)
    print(f"## Accuracy ({backend})\n")
    print("\n".join(acc_lines))
    tim, notes = times(d / f"times-{backend}.md")
    print(f"\n## Times ({backend}), ns per ring, synthesis plus analysis\n")
    print("\n".join(times_table(tim)))
    print(f"\n## Summary ({backend}), the largest batches\n")
    print("\n".join(summary(tim, passes)[0]))
    all_notes = sorted({n for v in notes.values() for n in v})
    if all_notes:
        print(f"\nNotes ({len(all_notes)} distinct):")
        for n in all_notes[:40]:
            print(f"- {n}")


def selftest():
    import tempfile

    acc_text = """
| p | N | direction | path | rel ℓ2 vs dd | rel ∞ vs dd | rel ℓ2 vs product | rel ∞ vs product | note |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 7 | 64 | synthesis | product (host f64 sum) | 2.00e-16 | 3.00e-16 | – | – | 64 rings |
| 7 | 64 | synthesis | gemm:tiled | 2.00e-16 | 3.00e-16 | 2.00e-16 | 3.00e-16 |  |
| 7 | 64 | synthesis | fft:cubek | 1.00e-7 | 2.00e-7 | 1.00e-7 | 2.00e-7 |  |
| 7 | 64 | synthesis | fft:table | 1.00e-16 | 2.00e-16 | 2.00e-16 | 3.00e-16 |  |
| 7 | 64 | analysis | gemm:tiled | 4.00e-16 | 3.00e-16 | 2.00e-16 | 3.00e-16 |  |
| 7 | 64 | analysis | fft:table | 1.00e-16 | 2.00e-16 | 2.00e-16 | 3.00e-16 |  |
"""
    head = "| p | N host | N pow2 | batch | share | direction | rings | path | grid | median µs | ns per ring | launches × samples | first launch s | device MB | note |\n| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |\n"
    rows = []
    for d in DIRECTIONS:
        rows.append(f"| 7 | 36 | 64 | largest | 0.5000 | {d} | 100 | gemm:tiled | host 36 | 1.0 | 2.00 | 1 × 7 | 0.1 | 1.0 |  |")
        rows.append(f"| 7 | 36 | 64 | largest | 0.5000 | {d} | 100 | gemm:simple_unit | host 36 | 1.0 | 3.00 | 1 × 7 | 0.1 | 1.0 |  |")
        rows.append(f"| 7 | 36 | 64 | largest | 0.5000 | {d} | 100 | fft:table | pow2 64 | 1.0 | 1.00 | 1 × 7 | 0.1 | 1.0 |  |")
        rows.append(f"| 9 | 40 | 64 | largest | 0.5000 | {d} | 100 | gemm:tiled | host 40 | 1.0 | 4.00 | 1 × 7 | 0.1 | 1.0 |  |")
        rows.append(f"| 9 | 40 | 64 | largest | 0.5000 | {d} | 100 | fft:table | pow2 64 | 1.0 | 1.00 | 1 × 7 | 0.1 | 1.0 |  |")
    with tempfile.TemporaryDirectory() as tmp:
        (Path(tmp) / "accuracy-x.md").write_text(acc_text, encoding="utf-8")
        (Path(tmp) / "times-x.md").write_text(head + "\n".join(rows) + "\n", encoding="utf-8")
        acc = accuracy(Path(tmp) / "accuracy-x.md")
        _, passes = accuracy_table(acc)
        assert passes["fft:table"] and not passes["fft:cubek"] and passes["gemm:tiled"], passes
        tim, _ = times(Path(tmp) / "times-x.md")
        e = tim[(7, 36, 64, "largest", 0.5)]
        assert best_gemm(e, "host") == (4.0, "gemm:tiled"), e
        _, r = summary(tim, passes)
        # (0.5·2 + 0.5·2) / (0.5·4 + 0.5·8) = 2 / 6.
        assert abs(r["fft:table"] - 2 / 6) < 1e-12, r
    print("selftest passed")


if __name__ == "__main__":
    if sys.argv[1:] == ["selftest"]:
        selftest()
    elif len(sys.argv) == 3:
        main(sys.argv[1], sys.argv[2])
    else:
        sys.exit(__doc__)
