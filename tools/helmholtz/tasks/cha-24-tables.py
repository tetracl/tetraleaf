#!/usr/bin/env python3
"""tools/helmholtz/tasks/cha-24-tables.py: the tables of Helmholtz CHA.24's runs (docs/helmholtz/tasks/CHA.24.md), from the
outputs of tools/helmholtz/tasks/cha-24-runs.sh. The stage `leaf` is CH4.9d's: tools/helmholtz/tasks/ch4-9d-tables.py leaf.

    python3 tools/helmholtz/tasks/cha-24-tables.py <stage> <out-dir>      (stage: blocks, costs, sizes, d9; <out-dir> the runs'
                                                                          root, holding blocks/ and d9/)
    python3 tools/helmholtz/tasks/cha-24-tables.py selftest

blocks  `p2p_blocks`' rows: per precision, ISA, kind, outputs and sources the medians over the launches of a side of the ns per
        call, A (`main`) and B (the branch), A − B (the out-of-line set-up's cost per call), (A − B) ÷ B (its share of the
        kernel's work), each side's spread (max − min over its launches) and the bits (A's and B's hashes equal: "equal")
costs   the same per ISA, precision and kind at the largest source count only, φ and φ with ∇φ side by side
sizes   (A − B) ÷ B per ISA, precision, kind and outputs at every source count, a column each; "*" marks a row whose
        |A − B| exceeds A's spread (max − min over A's launches)
d9      `scaling --kinds` per case (precision, rhs): A's and B's evaluation wall time (median of the launches), A's spread
        (max − min), B ÷ A and D9's reading (one-sided: B − A within A's spread passes), and the P2P kind's medians
"""
import re
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

BLOCKS_TABLE = "precision"
KIND_TABLE = "kind, ms (median per rank; `KindTiming::Synchronous`)"


def fmt(value, digits=1):
    return "–" if value is None else f"{value:.{digits}f}"


def blocks_rows(path):
    """{(precision, isa, kind, outputs, sources): (ns per call, bits)} of one `p2p_blocks` output."""
    t = common.find_table(common.tables(path), first=BLOCKS_TABLE)
    return {(r["precision"], r["ISA"], r["kind"], r["outputs"], int(r["sources"])):
            (common.number(r["ns per call"]), r["bits"]) for r in (t.rows if t else [])}


def sides_of(out, stage, pattern):
    sides = {}
    for path in sorted((out / stage).glob("*.md")):
        m = re.match(pattern, path.stem)
        if m:
            sides.setdefault(m.groups(), []).append(path)
    return sides


def blocks_summary(out):
    """{key: (A median, B median, A spread, B spread, bits equal)} over every launch of `blocks/`."""
    runs = {side: [blocks_rows(p) for p in paths] for (side,), paths in sides_of(out, "blocks", r"([AB])-\d+$").items()}
    keys = sorted({k for side in runs.values() for run in side for k in run})
    summary = {}
    for key in keys:
        stats = {}
        for side in "AB":
            values = [run[key] for run in runs.get(side, []) if key in run]
            times = [v[0] for v in values]
            stats[side] = (statistics.median(times) if times else None,
                           max(times) - min(times) if times else None, {v[1] for v in values})
        bits = stats["A"][2] | stats["B"][2]
        summary[key] = (stats["A"][0], stats["B"][0], stats["A"][1], stats["B"][1], len(bits) == 1)
    return summary


def blocks(out):
    lines = ["| precision | ISA | kind | outputs | sources | A ns/call | B ns/call | A − B | (A − B) ÷ B | A spread | "
             "B spread | bits |",
             "| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |"]
    for key, (a, b, sa, sb, same) in blocks_summary(out).items():
        d = a - b if a is not None and b is not None else None
        share = d / b if d is not None and b else None
        lines.append(f"| {' | '.join(map(str, key))} | {fmt(a)} | {fmt(b)} | {fmt(d)} | {fmt(share, 3)} | {fmt(sa)} | "
                     f"{fmt(sb)} | {'equal' if same else 'DIFFER'} |")
    return lines


def costs(out):
    summary = blocks_summary(out)
    largest = max((k[4] for k in summary), default=None)
    lines = ["| ISA | precision | kind | φ: A − B ns/call | φ: (A − B) ÷ B | φ, ∇φ: A − B ns/call | φ, ∇φ: (A − B) ÷ B |",
             "| --- | --- | --- | ---: | ---: | ---: | ---: |"]
    groups = sorted({(k[1], k[0], k[2]) for k in summary if k[4] == largest})
    for isa, precision, kind in groups:
        cells = []
        for outputs in ("φ", "φ, ∇φ"):
            a, b, *_ = summary.get((precision, isa, kind, outputs, largest), (None, None))
            d = a - b if a is not None and b is not None else None
            cells.append(f"{fmt(d)} | {fmt(d / b if d is not None and b else None, 3)}")
        lines.append(f"| {isa} | {precision} | {kind} | " + " | ".join(cells) + " |")
    return [f"At {largest} sources."] + [""] + lines


def sizes(out):
    summary = blocks_summary(out)
    counts = sorted({k[4] for k in summary})
    lines = ["| ISA | precision | kind | outputs | " + " | ".join(f"{n} sources" for n in counts) + " |",
             "| --- | --- | --- | --- | " + " | ".join("---:" for _ in counts) + " |"]
    for isa, precision, kind, outputs in sorted({(k[1], k[0], k[2], k[3]) for k in summary}):
        cells = []
        for n in counts:
            a, b, sa, *_ = summary.get((precision, isa, kind, outputs, n), (None, None, None))
            if a is None or b is None or not b:
                cells.append("–")
                continue
            mark = "*" if sa is not None and abs(a - b) > sa else ""
            cells.append(f"{(a - b) / b:+.3f}{mark}")
        lines.append(f"| {isa} | {precision} | {kind} | {outputs} | " + " | ".join(cells) + " |")
    return lines


def d9_of(path):
    """(evaluation ms, P2P kind max ms) of one `scaling --kinds` output."""
    text = Path(path).read_text(errors="replace")
    m = re.search(r"Evaluation wall time \([^)]*\): ([0-9.]+) ms", text)
    t = common.find_table(common.tables_text(text), first=KIND_TABLE)
    p2p = next((common.number(r["max"]) for r in (t.rows if t else []) if r[KIND_TABLE] == "P2P"), None)
    return (float(m.group(1)) if m else None), p2p


def d9(out):
    groups = sides_of(out, "d9", r"(f32|f64)-rhs(\d+)-([AB])-\d+$")
    lines = ["| precision | rhs | A ms | A spread | B ms | B − A | B ÷ A | D9 | P2P A ms | P2P B ms | launches |",
             "| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: |"]
    for precision, rhs in sorted({(p, int(r)) for p, r, _ in groups}):
        per = {}
        for side in "AB":
            runs = [d9_of(p) for p in groups.get((precision, str(rhs), side), [])]
            ev = [r[0] for r in runs if r[0] is not None]
            p2p = [r[1] for r in runs if r[1] is not None]
            per[side] = (statistics.median(ev) if ev else None, max(ev) - min(ev) if ev else None,
                         statistics.median(p2p) if p2p else None, len(runs))
        a, b = per["A"][0], per["B"][0]
        d = b - a if a is not None and b is not None else None
        verdict = "–" if d is None else ("pass" if d <= per["A"][1] else "FAIL")
        lines.append(f"| {precision} | {rhs} | {fmt(a, 2)} | {fmt(per['A'][1], 2)} | {fmt(b, 2)} | {fmt(d, 2)} | "
                     f"{fmt(b / a if d is not None and a else None, 3)} | {verdict} | {fmt(per['A'][2], 2)} | "
                     f"{fmt(per['B'][2], 2)} | {per['A'][3]}/{per['B'][3]} |")
    return lines


def selftest():
    text = ("| precision | ISA | kind | outputs | sources | ns per call | ns per pair | bits |\n"
            "| --- | --- | --- | --- | ---: | ---: | ---: | --- |\n"
            "| f64 | avx512 | many 4 | φ, ∇φ | 1728 | 1000.0 | 0.002 | 00000000deadbeef |\n")
    blocks_text = text
    t = common.find_table(common.tables_text(text), first=BLOCKS_TABLE)
    assert t and t.rows[0]["kind"] == "many 4" and common.number(t.rows[0]["ns per call"]) == 1000.0, t
    text = ("Evaluation wall time (median over evaluations of the max over ranks of the total): 17.761 ms\n\n"
            f"| {KIND_TABLE} | max | min | mean | max / mean |\n| --- | --- | --- | --- | --- |\n"
            "| P2P | 9.5 | 9.1 | 9.3 | 1.02 |\n")
    t = common.find_table(common.tables_text(text), first=KIND_TABLE)
    assert t and common.number(t.rows[0]["max"]) == 9.5, t
    assert fmt(None) == "–" and fmt(1.25, 2) == "1.25"
    out = Path(__import__("tempfile").mkdtemp())
    (out / "blocks").mkdir()
    for name, ns in (("A-0", 1000.0), ("A-3", 1010.0), ("B-1", 800.0)):
        (out / "blocks" / f"{name}.md").write_text(
            blocks_text.replace("| 1000.0 |", f"| {ns} |", 1))
    rows = sizes(out)
    assert rows[2].endswith("| +0.256* |"), rows  # A median 1005, spread 10, B 800
    print("selftest ok")


def main():
    if len(sys.argv) == 2 and sys.argv[1] == "selftest":
        selftest()
        return
    stages = {"blocks": blocks, "costs": costs, "sizes": sizes, "d9": d9}
    if len(sys.argv) != 3 or sys.argv[1] not in stages:
        sys.exit(__doc__)
    print("\n".join(stages[sys.argv[1]](Path(sys.argv[2]))))


if __name__ == "__main__":
    main()
