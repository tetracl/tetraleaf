#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch4-9d-tables.py: the tables of Helmholtz CH4.9d's runs (docs/helmholtz/tasks/CH4.9d.md),
from the outputs of tools/helmholtz/tasks/ch4-9d-runs.sh.

    python3 tools/helmholtz/tasks/ch4-9d-tables.py <stage> <out-dir>      (stage: leaf, kinds; <out-dir> the runs'
                                                                          root, holding leaf/ and kinds/)
    python3 tools/helmholtz/tasks/ch4-9d-tables.py selftest

leaf   `laplace_leaf`'s rows, per degree, kind and ISA: the medians over the launches of a side of the reference's and the
       kernel's ns per point (A `main`, B the branch), each side's kernel ÷ reference and B's kernel ÷ A's
kinds  `scaling --kinds`: per degree the medians over three launches of the L2P, P2M, P2P and M2L kinds (ms, the slowest
       rank's) and of the evaluation, A (`main`), B (the branch) and R (B with `--p2p reference`: L2P by the reference)
"""
import re
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

KIND_TABLE = "kind, ms (median per rank; `KindTiming::Synchronous`)"
LEAF_TABLE = "p"


def median(values):
    values = [v for v in values if v is not None]
    return statistics.median(values) if values else None


def fmt(value, digits=3):
    return "–" if value is None else f"{value:.{digits}f}"


def ratio(a, b):
    return a / b if a is not None and b else None


def leaf_rows(path):
    """{(p, kind, isa): (reference ns, kernel ns, bits)} of one `laplace_leaf` output."""
    t = common.find_table(common.tables(path), first=LEAF_TABLE)
    rows = {}
    for r in (t.rows if t else []):
        key = (int(r["p"]), r["kind"], r["ISA"])
        rows[key] = (common.number(r["reference ns"]), common.number(r["kernel ns"]), r["bits"])
    return rows


def leaf(out):
    sides = {}
    for path in sorted((out / "leaf").glob("*.md")):
        m = re.match(r"([AB])-\d+$", path.stem)
        if m:
            sides.setdefault(m.group(1), []).append(leaf_rows(path))
    keys = sorted({k for runs in sides.values() for run in runs for k in run},
                  key=lambda k: (k[0], ["L2P φ", "L2P φ, ∇φ", "P2M"].index(k[1]) if k[1] in
                                 ["L2P φ", "L2P φ, ∇φ", "P2M"] else 9, k[2]))
    lines = ["| p | kind | ISA | ref ns A | kernel ns A | A ÷ ref | ref ns B | kernel ns B | B ÷ ref | B ÷ A | bits |",
             "| ---: | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |"]
    for key in keys:
        cells, kernel = [], {}
        bits = set()
        for side in "AB":
            runs = [run[key] for run in sides.get(side, []) if key in run]
            ref, ker = median([r[0] for r in runs]), median([r[1] for r in runs])
            bits |= {r[2] for r in runs}
            kernel[side] = ker
            cells.append(f"{fmt(ref, 1)} | {fmt(ker, 1)} | {fmt(ratio(ker, ref))}")
        lines.append(f"| {key[0]} | {key[1]} | {key[2]} | " + " | ".join(cells)
                     + f" | {fmt(ratio(kernel['B'], kernel['A']))} | {', '.join(sorted(bits))} |")
    return lines


def kinds_of(path):
    """({kind: max ms}, evaluation ms) of a `scaling --kinds` output."""
    text = Path(path).read_text(errors="replace")
    t = common.find_table(common.tables_text(text), first=KIND_TABLE)
    kinds = {r[KIND_TABLE]: common.number(r["max"]) for r in (t.rows if t else [])}
    m = re.search(r"Evaluation wall time \([^)]*\): ([0-9.]+) ms", text)
    return kinds, float(m.group(1)) if m else None


def kinds(out):
    sides = {}
    for path in sorted((out / "kinds").glob("*.md")):
        m = re.match(r"p(\d+)-([ABR])-\d+$", path.stem)
        if m:
            sides.setdefault((int(m.group(1)), m.group(2)), []).append(kinds_of(path))
    names = ("L2P", "P2M", "P2P", "M2L")
    lines = ["| p | " + " | ".join(f"{k} A | {k} B | {k} R" for k in names)
             + " | L2P B ÷ A | L2P B ÷ R | evaluation A ms | evaluation B ms | evaluation R ms | B ÷ A | launches |",
             "| ---: | " + " | ".join("---: | ---: | ---:" for _ in names) + " | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"]
    for p in sorted({p for p, _ in sides}):
        per = {}
        for side in "ABR":
            runs = sides.get((p, side), [])
            per[side] = ({k: median([r[0].get(k) for r in runs]) for k in names}, median([r[1] for r in runs]),
                         len(runs))
        cells = [" | ".join(fmt(per[s][0][k]) for s in "ABR") for k in names]
        l2p = {s: per[s][0]["L2P"] for s in "ABR"}
        ev = {s: per[s][1] for s in "ABR"}
        lines.append(f"| {p} | " + " | ".join(cells)
                     + f" | {fmt(ratio(l2p['B'], l2p['A']))} | {fmt(ratio(l2p['B'], l2p['R']))} | {fmt(ev['A'], 1)} | "
                     f"{fmt(ev['B'], 1)} | {fmt(ev['R'], 1)} | {fmt(ratio(ev['B'], ev['A']))} | "
                     f"{'/'.join(str(per[s][2]) for s in 'ABR')} |")
    return lines


def selftest():
    leaf_text = ("| p | kind | ISA | reference ns | kernel ns | kernel ÷ ref | bits |\n"
                 "| ---: | --- | --- | ---: | ---: | ---: | --- |\n"
                 "| 3 | L2P φ, ∇φ | avx512 | 120.0 | 60.0 | 0.500 | equal |\n")
    t = common.find_table(common.tables_text(leaf_text), first=LEAF_TABLE)
    assert t and t.rows[0]["ISA"] == "avx512" and common.number(t.rows[0]["kernel ns"]) == 60.0, t
    text = ("Evaluation wall time (median over evaluations of the max over ranks of the total): 17.761 ms\n\n"
            f"| {KIND_TABLE} | max | min | mean | max / mean |\n| --- | --- | --- | --- | --- |\n"
            "| L2P | 0.619 | 0.619 | 0.619 | 1.000 |\n")
    t = common.find_table(common.tables_text(text), first=KIND_TABLE)
    assert t and common.number(t.rows[0]["max"]) == 0.619, t
    assert fmt(None) == "–" and ratio(1.0, 0) is None and median([None, 2.0, 4.0]) == 3.0
    print("selftest ok")


def main():
    if len(sys.argv) == 2 and sys.argv[1] == "selftest":
        selftest()
        return
    if len(sys.argv) != 3 or sys.argv[1] not in ("leaf", "kinds"):
        sys.exit(__doc__)
    out = Path(sys.argv[2])
    print("\n".join(leaf(out) if sys.argv[1] == "leaf" else kinds(out)))


if __name__ == "__main__":
    main()
