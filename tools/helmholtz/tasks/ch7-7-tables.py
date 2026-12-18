#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch7-7-tables.py: the tables of Helmholtz CH7.7's report
(tetraleaf-validate/results/helmholtz-ch7-7.md) from `ch7-7-runs.sh`'s outputs.

    python3 tools/helmholtz/tasks/ch7-7-tables.py probe <dir>   # f32 against f64, 10⁻³ and 10⁻⁴
    python3 tools/helmholtz/tasks/ch7-7-tables.py floor <dir>   # f32 at 10⁻⁵ and 10⁻⁶
    python3 tools/helmholtz/tasks/ch7-7-tables.py forms <dir>   # the M2L forms in f32

The measure: relative L2 of φ and ∇φ at the samples against the f64 direct sum (the harness's), one
rank, one thread, W1 at the N of the run (`--settings defaults`). "within" compares both errors to ε.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402


def runs(path):
    """The run rows of `helmholtz_accuracy`'s first table, every one: the example writes an
    "oracle" line after each, which ends the table for `common.accuracy_rows`."""
    header, rows = None, []
    for line in Path(path).read_text().splitlines():
        if line.startswith("## "):
            break
        if line.startswith("| Workload"):
            header = common.cells(line)
        elif header and line.startswith("| W"):
            row = dict(zip(header, common.cells(line)))
            row["ε"] = common.eps_token(row.get("degrees"))
            rows.append(row)
    return rows


def key(row):
    return (row["kD"], row["ε"])


def errors(row):
    return common.number(row["φ"]), common.number(row["∇φ"])


def within(row):
    phi, grad = errors(row)
    eps = float(row["ε"])
    return phi is not None and grad is not None and phi <= eps and grad <= eps


def probe(directory):
    print("| case | kD | ε | f32 φ | f32 ∇φ | f64 φ | f64 ∇φ | f32 ÷ f64 (worse) | f32 within ε |")
    print("| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- |")
    for name in ["real", "complex", "yukawa", "constant", "constant-complex"]:
        f32 = runs(Path(directory) / f"{name}-f32.txt")
        f64 = {key(r): r for r in runs(Path(directory) / f"{name}-f64.txt")}
        for row in f32:
            wide = f64.get(key(row))
            phi, grad = errors(row)
            wphi, wgrad = errors(wide) if wide else (None, None)
            ratio = max(phi / wphi if wphi else 0.0, grad / wgrad if wgrad else 0.0)
            print(
                f"| {name} | {row['kD']} | {row['ε']} | {phi:.2e} | {grad:.2e} | "
                f"{wphi:.2e} | {wgrad:.2e} | {ratio:.2f} | {'yes' if within(row) else '**no**'} |"
            )


def floor(directory):
    print("| case | kD | ε | degrees | f32 φ | f32 ∇φ | within ε |")
    print("| --- | --- | --- | --- | ---: | ---: | --- |")
    for path in sorted(Path(directory).glob("floor-*.txt")):
        name = path.stem.removeprefix("floor-")
        for row in runs(path):
            phi, grad = errors(row)
            shown = lambda x: "NaN" if x is None or x != x else f"{x:.2e}"  # noqa: E731
            ok = phi is not None and phi == phi and within(row)
            print(
                f"| {name} | {row['kD']} | {row['ε']} | {row['p by level']} | {shown(phi)} | "
                f"{shown(grad)} | {'yes' if ok else '**no**'} |"
            )


def forms(directory):
    reference = {}
    for name in ["nodiagonal", "nodiagonal-complex"]:
        for row in runs(Path(directory) / f"forms-{name}-f32.txt"):
            reference[key(row)] = row
    print("| M2L in f32 | kD | ε | φ | ∇φ | ÷ Rotation without the form (worse) |")
    print("| --- | --- | --- | ---: | ---: | ---: |")
    for name in ["rotation", "auto", "planewave"]:
        for suffix in ["", "-complex"]:
            for row in runs(Path(directory) / f"forms-{name}{suffix}-f32.txt"):
                phi, grad = errors(row)
                ref = reference.get(key(row))
                rphi, rgrad = errors(ref) if ref else (None, None)
                ratio = max(phi / rphi if rphi else 0.0, grad / rgrad if rgrad else 0.0)
                print(f"| {name} | {row['kD']} | {row['ε']} | {phi:.2e} | {grad:.2e} | {ratio:.3f} |")


if __name__ == "__main__":
    if len(sys.argv) != 3 or sys.argv[1] not in ("probe", "floor", "forms"):
        sys.exit(__doc__)
    {"probe": probe, "floor": floor, "forms": forms}[sys.argv[1]](sys.argv[2])
