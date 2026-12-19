#!/usr/bin/env python3
"""tools/helmholtz/ch9-1-tables.py: the tables of Helmholtz CH9.1's harness (docs/helmholtz/tasks/CH9.1a1.md):
the matches the `time`, `t1` and `levels` stages of tools/helmholtz/ch9-1-runs.sh run at, the dry run's
seconds, and the matrix with each row's time per machine and the 12-hour cut.

    python3 tools/helmholtz/ch9-1-tables.py eps <out-dir> [--matrix M] [--tier "1 2"] [--rows R] [--machine K]
        [--grid-dir D] [--eps D1|T3|e,…]
    python3 tools/helmholtz/ch9-1-tables.py dry <dry-dir>
    python3 tools/helmholtz/ch9-1-tables.py seconds K=<dir[,dir]> L=<dir>
    python3 tools/helmholtz/ch9-1-tables.py matrix K=<kathleen dry-dir> L=<locust dry-dir> [--budget h] [--margin m]
        [--grid-elsewhere L] [--no-held] [--splits n] [--eps T3] [--repeat 1] [--only "K=<regex>;L=<regex>"]
    python3 tools/helmholtz/ch9-1-tables.py selftest

The matrix file (tools/helmholtz/ch9-1-matrix.txt) is read as ch9-1-runs.sh reads it. A row's problem is
named as the script names it (`name`), and the rows of one problem share its grid and our errors: a row
without its own (`t1`, `levels`) takes them from a row of the same problem.

**The matches** (`eps`), per row, build and ε, over the grid eps that left an output (FMM3D's errors at the
samples, `grid-<id>.md`), against our errors at ε (`ours-<id>-<ε>-<split>-<a|b>.md`, any launch: the
errors do not depend on the split):
- **closest** (C6.8's, CH4.5's): the eps minimising d = max over φ and ∇φ of |log₁₀(FMM3D's error / ours)|,
  the faster grid call on a tie;
- **fastest within 5 %** (review 2026-11-24, B13): the fastest grid eps whose φ and ∇φ errors are each at
  most 1.05 times the closest eps's.
`eps` prints `<id> <build> <eps,…>`: the union of both matches over the row's ε.

**The launch model** (`matrix`), per row and machine, from that machine's dry run (`dry-<id>-<kind>-…`
lines of runs.log; seconds at an ε between the dry run's two interpolated linearly in log ε): `node`: ε ×
splits × 2 launches of ours (the oracle once, then read from the cache), the grid's eps the store does
not hold × builds, and 1.5 matched eps per ε (at most the grid's 14) × builds × 2 launches × REPEAT
(2 below 10⁶ points) of FMM3D; `t1`: ε × 2 launches of ours at 1 × 1 and the matched eps × builds × 2 ×
REPEAT on one thread; `cross`: the reference unless held, FMM3D at each ε × builds with its full output,
one `compare` (ε launches of ours); `levels`: the matched eps × the timed builds; `boxes`: ε launches;
`rustfft`: ε × splits × 2 φ steps × 2 launches. The sum times the margin (default 1.25: Kathleen's second
launch of a setting runs 1.09–1.20× slower, CH4.3b2c §6, and the job's start). A row of CH9.1a2 (`a2`)
has an estimate from its problem's rows (named in the table). `--grid-elsewhere L` counts no grid on
machine L (its matches from another machine's grid, `GRID_DIR`), `--no-held` counts every grid eps as
if the store held none (the cost without the import). The cut: tiers in order, rows in the
file's order; a row is in while the machine's running total with it is at most the budget (default 12
hours), else not run, and the next row is tried.

Python 3.9 standard library only; imports tools/helmholtz/common.py.
"""

import math
import os
import re
import sys
from pathlib import Path
from typing import Dict, List, NamedTuple, Optional

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common  # noqa: E402

D1 = ["1e-3", "1e-4", "1e-5", "1e-6", "1e-7", "1e-8"]
T3 = ["1e-3", "1e-6", "1e-8"]
GRID = "3e-3,1e-3,3e-4,1e-4,3e-5,1e-5,3e-6,1e-6,3e-7,1e-7,3e-8,1e-8,3e-9,1e-9".split(",")
RUNS = {"node", "t1", "cross", "levels", "memory", "rustfft", "vec8", "pot", "boxes", "laplace"}
# The modifiers (Helmholtz CH9.1a2a): a row's other runs with 8 vectors or potentials only.
MODIFIERS = {"vec8", "pot"}
MATCHES_PER_EPS = 1.5
SPLITS = {"K": 4, "L": 4}
# The campaign's protocol where it departs from the matrix file's (`matrix --eps T3 --repeat 1`; the two-hour
# budget of #344's question 3): every row's ε, and FMM3D's REPEAT in the timed launches.
PROTOCOL = {"eps": None, "repeat": None}
DEFAULT_MATRIX = Path(__file__).resolve().parent / "ch9-1-matrix.txt"


class Row(NamedTuple):
    tier: int
    id: str
    case: str
    charges: str
    sources: str
    eps: List[str]
    runs: List[str]
    machines: Dict[str, List[str]]  # machine -> builds
    needs: str
    origin: str
    name: str  # the problem's name, as ch9-1-runs.sh's `parse`


def problem_name(case, charges, sources, runs=()):
    """ch9-1-runs.sh's `parse`: `w3:1000000@500/constant` -> `w3-n1000000-kd500-constant`; a `vec8` row's
    problem file holds 8 vectors, `-v8` (Helmholtz CH9.1a2a)."""
    workload, kd = case.rsplit("@", 1) if "@" in case else (case, "")
    density = "random"
    if "/" in kd:
        kd, density = kd.split("/", 1)
    name = workload.replace(":", "-n", 1) + "-kd" + kd
    if density != "random":
        name += "-" + density
    if charges != "complex":
        name += "-" + charges
    if sources != "charges":
        name += "-" + sources
    if "vec8" in runs:
        name += "-v8"
    return name


def parse_matrix(text) -> List[Row]:
    """The matrix's rows; raises ValueError on a malformed row."""
    rows, seen = [], set()
    for number, line in enumerate(text.splitlines(), 1):
        line = line.split("#", 1)[0].strip()
        if not line:
            continue
        f = line.split()
        if len(f) < 10:
            raise ValueError(f"line {number}: {len(f)} fields")
        tier, rid, case, charges, sources, eps, runs, machines, needs = f[:9]
        if rid in seen:
            raise ValueError(f"line {number}: id {rid} twice")
        seen.add(rid)
        if charges not in ("complex", "real") or sources not in ("charges", "dipoles", "both"):
            raise ValueError(f"line {number}: charges {charges} or sources {sources}")
        if needs not in ("-", "a2"):
            raise ValueError(f"line {number}: needs {needs}")
        run_list = runs.split(",")
        if not set(run_list) <= RUNS:
            raise ValueError(f"line {number}: runs {runs}")
        if set(run_list) & MODIFIERS and not set(run_list) - MODIFIERS:
            raise ValueError(f"line {number}: runs {runs}: a modifier without a run")
        if "@" not in case and not case.startswith("laplace:"):
            raise ValueError(f"line {number}: case {case}")
        eps_list = D1 if eps == "D1" else T3 if eps == "T3" else eps.split(",")
        mach = {}
        for m in machines.split(","):
            key, _, build = m.partition(":")
            if key not in ("K", "L"):
                raise ValueError(f"line {number}: machine {m}")
            mach[key] = [build] if build else ["default", "fastker"]
        rows.append(Row(int(tier), rid, case, charges, sources, eps_list, run_list, mach, needs,
                        " ".join(f[9:]), problem_name(case, charges, sources, run_list)))
    return rows


def read_matrix(path=DEFAULT_MATRIX) -> List[Row]:
    return parse_matrix(Path(path).read_text())


def interpolate(points: Dict[str, float], e: str) -> Optional[float]:
    """Seconds at eps e, linear in log e between the two nearest measured eps (constant beyond)."""
    if not points:
        return None
    xs = sorted((math.log10(float(k)), v) for k, v in points.items())
    x = math.log10(float(e))
    if x <= xs[0][0]:
        return xs[0][1]
    if x >= xs[-1][0]:
        return xs[-1][1]
    for (x0, y0), (x1, y1) in zip(xs, xs[1:]):
        if x0 <= x <= x1:
            return y0 + (y1 - y0) * (x - x0) / (x1 - x0) if x1 > x0 else y0
    return xs[-1][1]


# --- the matches ------------------------------------------------------------------------------------


def distance(c, phi, grad):
    """The larger of the φ and ∇φ errors' distances in decades; φ's alone where either has no ∇φ (potentials
    only, Helmholtz CH9.1a2a)."""
    d = abs(math.log10(c["phi"] / phi))
    if grad is None or c["grad"] is None:
        return d
    return max(d, abs(math.log10(c["grad"] / grad)))


def positive(x):
    """Whether an error is measured and positive, or not measured (None: potentials only)."""
    return x is None or x > 0


def closest(cells, phi, grad):
    """(eps, cell, d) of the closest match, or None."""
    measured = [(distance(c, phi, grad), c["s"], e, c) for e, c in cells.items()
                if c["phi"] > 0 and positive(c["grad"])]
    if not measured or phi <= 0 or not positive(grad):
        return None
    d, _, e, c = min(measured)
    return e, c, d


def fastest_within(cells, phi, grad, factor=1.05):
    """(eps, cell) of the fastest eps whose errors are at most `factor` times the closest's, or None."""
    m = closest(cells, phi, grad)
    if m is None:
        return None
    _, c0, _ = m
    good = [(c["s"], e, c) for e, c in cells.items()
            if c["phi"] <= factor * c0["phi"]
            and (c0["grad"] is None or c["grad"] is None or c["grad"] <= factor * c0["grad"])]
    _, e, c = min(good)
    return e, c


def grid_cells(path) -> Dict[str, Dict[str, dict]]:
    """{build: {eps: {"s", "phi", "grad"}}} of a grid-<id>.md (`helmholtz_fmm3d errors`), the rows that
    left an output; "grad" None where ∇φ reads `–` (potentials only)."""
    out: Dict[str, Dict[str, dict]] = {}
    for t in common.tables(path):
        for r in t.rows:
            if "run" not in r or "eps" not in r or (r.get("s") or "").startswith("failed"):
                continue
            s, phi, grad = common.number(r.get("s")), common.number(r.get("φ")), common.number(r.get("∇φ"))
            if s is None or phi is None or (grad is None and r.get("∇φ") != "–"):
                continue
            out.setdefault(r["run"], {})[r["eps"]] = {"s": s, "phi": phi, "grad": grad}
    return out


OURS = re.compile(r"(?:ours|cross)-(.+)-(1e-\d+)-(\d+x\d+)-([ab])\.md$")


def our_errors(out_dir, ids) -> Dict[str, tuple]:
    """{ε: (φ, ∇φ)} of ours from the `ours` launches of any row in `ids`."""
    found = {}
    for path in sorted(Path(out_dir).glob("ours-*.md")):
        m = OURS.match(path.name)
        if not m or m.group(1) not in ids or m.group(2) in found:
            continue
        for r in common.compare_rows(path):
            if r.code.startswith("ours") and r.phi is not None and (r.grad is not None or r.row.get("∇φ") == "–"):
                found[m.group(2)] = (r.phi, r.grad)
                break
    return found


def cmd_eps(args):
    out_dir = args[0]
    opts = dict(zip(args[1::2], args[2::2]))
    rows = read_matrix(opts.get("--matrix", DEFAULT_MATRIX))
    tiers = set(opts.get("--tier", "1").split())
    only = re.compile(opts.get("--rows", "."))
    machine = opts.get("--machine", "K")
    machine = "L" if machine == "M" else machine
    for row in rows:
        if str(row.tier) not in tiers or not only.search(row.id) or row.needs != "-":
            continue
        if not {"node", "t1", "levels"} & set(row.runs) or machine not in row.machines:
            continue
        # The rows of one problem and interface share a grid (potentials only apart, CH9.1a2a).
        group = [r.id for r in rows if r.name == row.name and ("pot" in r.runs) == ("pot" in row.runs)]
        grid = {}
        for rid in group:
            path = Path(opts.get("--grid-dir", out_dir)) / f"grid-{rid}.md"
            if path.is_file():
                grid = grid_cells(path)
                break
        ours = our_errors(out_dir, set(group))
        # `--eps` (D1, T3 or a list; ch9-1-runs.sh's EPS, Helmholtz CH9.1d) in place of every row's ε, as the other
        # stages take it; without it the matrix's.
        eps = opts.get("--eps")
        row_eps = (D1 if eps == "D1" else T3 if eps == "T3" else eps.split(",")) if eps else row.eps
        for build in row.machines[machine]:
            cells = grid.get(build, {})
            chosen = set()
            for e in row_eps:
                if e not in ours:
                    continue
                for m in (closest(cells, *ours[e]), fastest_within(cells, *ours[e])):
                    if m:
                        chosen.add(m[0])
            if chosen:
                print(row.id, build, ",".join(sorted(chosen, key=float, reverse=True)))
            else:
                print(f"{row.id} {build}: no match (grid {sorted(cells)}, ours {sorted(ours)})", file=sys.stderr)


# --- the dry run ------------------------------------------------------------------------------------

LINE = re.compile(r"^((?:dry|boxes)-\S+): exit (\d+), (\d+) s,")
HELD = re.compile(r"^held (\S+) (\S+) (\d+) of (\d+)")
HELD_REFERENCE = re.compile(r"^held (\S+) reference")
ORACLE = re.compile(r"oracle: computed in ([0-9.]+) s")


class Dry(NamedTuple):
    seconds: Dict[str, Dict[str, Dict[str, float]]]  # id -> kind -> eps -> s
    failed: Dict[str, List[str]]  # id -> launches that failed
    held: Dict[str, Dict[str, int]]  # id -> build -> grid eps held
    reference: set  # ids whose reference was held before the dry run
    oracle: Dict[str, float]  # id -> seconds of the oracle's computation
    machine: str
    imported: Dict[str, Dict[str, str]]  # id -> build -> the imported file's base name


def kind_of(rest):
    """A dry launch's kind and eps: `ours-1e-3-4x10` -> ("ours", "1e-3"), `ours-1e-3-1x1` -> ("ours 1x1",
    "1e-3"), `fft-1e-8-2x20` -> ("fft", "1e-8"), `grid-default-3e-3` -> ("grid default", "3e-3"),
    `levels-fastker-timed-1e-3` -> ("levels fastker-timed", "1e-3"), `reference-default-1e-12` ->
    ("reference default", "1e-12"). A split after the eps is kept only where it is 1 × 1."""
    parts = rest.split("-")
    eps_at = next((i for i in range(len(parts) - 1) if re.match(r"^\d+e$", parts[i])), None)
    if eps_at is None:
        return " ".join(parts), "-"
    eps = parts[eps_at] + "-" + parts[eps_at + 1]
    head = parts[:eps_at]
    kind = head[0] + ("" if len(head) == 1 else " " + "-".join(head[1:]))
    tail = parts[eps_at + 2:]
    if tail == ["1x1"]:
        kind += " 1x1"
    return kind, eps


IMPORTED = re.compile(r"^(\S+) (\S+): imported the grid from \S*/([^/]+)$")


def read_dry(directories, ids) -> Dry:
    """The dry runs of one machine (a directory, or several: comma-separated or a list) as one."""
    if isinstance(directories, str):
        directories = directories.split(",")
    seconds: Dict[str, Dict[str, Dict[str, float]]] = {}
    failed: Dict[str, List[str]] = {}
    held: Dict[str, Dict[str, int]] = {}
    imported: Dict[str, Dict[str, str]] = {}
    reference = set()
    machine = "?"
    ordered = sorted(ids, key=len, reverse=True)
    # The seconds of the oracle's computation in the launch that computed it (its .err), taken off that
    # launch: the model adds the oracle once per row.
    computed = {}
    lines = []
    for directory in directories:
        for path in Path(directory).glob("dry-*.err"):
            m = ORACLE.search(path.read_text(errors="replace"))
            if m:
                computed[path.name[4:-4]] = float(m.group(1))
        lines += (Path(directory) / "runs.log").read_text().splitlines()
    oracle = {}
    for line in lines:
        m = re.search(r"machine (\S+) on", line)
        if line.startswith("===") and m:
            machine = m.group(1)
        if IMPORTED.match(line):
            i = IMPORTED.match(line)
            imported.setdefault(i.group(1), {})[i.group(2)] = i.group(3)
            continue
        if HELD.match(line):
            h = HELD.match(line)
            held.setdefault(h.group(1), {})[h.group(2)] = int(h.group(3))
            continue
        if HELD_REFERENCE.match(line):
            reference.add(HELD_REFERENCE.match(line).group(1))
            continue
        m = LINE.match(line)
        if not m:
            continue
        whole, status, s = m.group(1), int(m.group(2)), float(m.group(3))
        # `boxes-<id>-<eps>` (the dry run's boxes launches before they were named dry-…) as dry-<id>-boxes-<eps>.
        name = whole[4:] if whole.startswith("dry-") else None
        boxes = re.match(r"^boxes-(.+)-(1e-\d+)$", whole)
        if boxes:
            name = f"{boxes.group(1)}-boxes-{boxes.group(2)}"
        if name is None:
            continue
        rid = next((i for i in ordered if name.startswith(i + "-")), None)
        if rid is None:
            continue
        kind, eps = kind_of(name[len(rid) + 1:])
        if status != 0:
            failed.setdefault(rid, []).append(name)
            continue
        if name in computed:
            oracle[rid] = max(oracle.get(rid, 0.0), computed[name])
            s = max(s - computed[name], 0.0)
        seconds.setdefault(rid, {}).setdefault(kind, {})[eps] = s
    return Dry(seconds, failed, held, reference, oracle, machine, imported)


def check_outputs(directories):
    """The dry run's pass (the plan's "How the pass is read"): every `dry-*-ours|fft` launch's table has an
    `ours` row, its header names `Case::defaults` and the φ step, and its log an `oracle:` line. Returns
    (checked, [problems])."""
    problems, checked = [], 0
    if isinstance(directories, str):
        directories = directories.split(",")
    matrix = read_matrix()
    for md in sorted(md for d in directories for md in Path(d).glob("dry-*.md")):
        if "-ours-" not in md.name and "-fft-" not in md.name and "-mem-" not in md.name:
            continue
        checked += 1
        text = md.read_text(errors="replace")
        err = md.with_suffix(".err")
        log = err.read_text(errors="replace") if err.is_file() else ""
        if not any(r.code.startswith("ours") for r in common.compare_rows(md)):
            problems.append(f"{md.name}: no ours row")
        if "Case::defaults" not in text or "the φ step: " not in text:
            problems.append(f"{md.name}: the settings line names no defaults or φ step")
        if "oracle: " not in log:
            problems.append(f"{err.name}: no oracle line")
        # Helmholtz CH9.1a2a: the interface named in the header, and the memory launches' table on Linux.
        rid = max((r for r in matrix if md.name.startswith(f"dry-{r.id}-")), key=lambda r: len(r.id), default=None)
        if rid is not None and "vec8" in rid.runs and "8 complex charge vectors" not in text:
            problems.append(f"{md.name}: the header names no 8 vectors")
        if rid is not None and "pot" in rid.runs and "potentials only" not in text:
            problems.append(f"{md.name}: the header names no potentials only")
        if "-mem-" in md.name and "## Node memory" not in text:
            problems.append(f"{md.name}: no table \"Node memory\"")
    return checked, problems


def cmd_dry(args):
    rows = read_matrix()
    dry = read_dry(args[0], [r.id for r in rows])
    checked, problems = check_outputs(args[0])
    print(f"Outputs checked: {checked}; problems: {len(problems)}" + "".join("\n- " + p for p in problems))
    print()
    print(f"# The dry run's seconds per launch ({args[0]}, machine {dry.machine})")
    print()
    print("| row | launch | eps | s |")
    print("| --- | --- | --- | ---: |")
    for r in rows:
        for kind, per in sorted(dry.seconds.get(r.id, {}).items()):
            for e, s in sorted(per.items(), key=lambda x: -float(x[0]) if x[0] != "-" else 0):
                print(f"| {r.id} | {kind} | {e} | {s:.0f} |")
        for name in dry.failed.get(r.id, []):
            print(f"| {r.id} | {name} | – | failed |")


def cmd_seconds(args):
    """The dry run's seconds per case on each machine: ours at the dry split at the row's largest and
    smallest ε, FMM3D's two builds at the grid's ends (3e-3, 1e-9) on every core, the reference at 1e-12."""
    dirs = dict(a.partition("=")[::2] for a in args)
    rows = read_matrix()
    dries = {m: read_dry(d, [r.id for r in rows]) for m, d in dirs.items()}
    cols = [("ours", None), ("ours", None), ("grid default", "3e-3"), ("grid default", "1e-9"),
            ("grid fastker", "3e-3"), ("grid fastker", "1e-9"), ("reference", "1e-12")]
    heads = ["ours ε₁", "ours ε₂", "default 3e-3", "default 1e-9", "fastker 3e-3", "fastker 1e-9", "ref 1e-12"]
    print("Seconds per launch of the dry run (wall, the whole launch; ours at the dry split, the oracle's first "
          "computation taken off; ε₁, ε₂ the row's largest and smallest ε; – not run, f failed).")
    print()
    print("| row | case | " + " | ".join(f"{m} {h}" for m in dirs for h in heads) + " |")
    print("| --- | --- | " + " | ".join("---:" for _ in dirs for _ in heads) + " |")
    for row in rows:
        if row.needs != "-" or not {"node", "cross", "t1"} & set(row.runs):
            continue
        cells = []
        for m, dry in dries.items():
            d = dry.seconds.get(row.id, {})
            failed = " ".join(dry.failed.get(row.id, []))
            for (kind, eps), j in zip(cols, range(len(cols))):
                if kind == "ours":
                    e = row.eps[0] if j == 0 else row.eps[-1]
                    v = d.get("ours 1x1" if "t1" in row.runs and "node" not in row.runs else "ours", {}).get(e)
                elif kind == "reference":
                    b = row.machines.get(m, ["default"])[0]
                    v = d.get(f"reference {b}", {}).get(eps)
                else:
                    v = d.get(kind, {}).get(eps)
                    if v is None and f"{kind.replace(' ', '-')}-{eps}" in failed:
                        cells.append("f")
                        continue
                cells.append("–" if v is None else f"{v:.0f}")
        print(f"| {row.id} | {row.case} | " + " | ".join(cells) + " |")


# --- the launch model -------------------------------------------------------------------------------


def problem_key(row: Row):
    """The rows that share a problem file (it holds no k): the workload, Re kD where N follows from it (w1,
    w2, w3 without a fixed N), the density, the charges and the sources."""
    workload, kd = row.case.split("@", 1)
    density = kd.split("/", 1)[1] if "/" in kd else "random"
    kd = kd.split("/", 1)[0]
    fixed = ":" in workload
    re_kd = "" if fixed or kd.startswith("i") else kd.split("+")[0]
    return (workload, re_kd, density, row.charges, row.sources, "vec8" in row.runs)


def row_seconds(row: Row, dry: Dry, machine: str, points: Optional[int] = None, grid=True, held=True,
                rows: Optional[List[Row]] = None):
    """(seconds before the margin, notes) of a row on a machine from its dry run, or (None, why); `grid`
    False counts no grid launches, `held` False counts the grid as if the store held none."""
    d = dry.seconds.get(row.id)
    if d is None:
        return None, "no dry run"
    if PROTOCOL["eps"]:
        row = row._replace(eps=PROTOCOL["eps"])
    builds = row.machines.get(machine, [])
    splits = SPLITS.get(machine, 4)
    oracle = dry.oracle.get(row.id, 0.0)
    total, notes = 0.0, []
    n_eps = len(row.eps)
    matched = min(len(GRID), math.ceil(MATCHES_PER_EPS * n_eps))
    repeat = PROTOCOL["repeat"] or (2 if (points or 0) < 1_000_000 else 1)

    def ours(kind, e):
        # The oracle's seconds are off the launch that computed it (`read_dry`) and added once below.
        return interpolate(d.get(kind, {}), e)

    def fmm3d(kind, e):
        return interpolate(d.get(kind, {}), e)

    if "node" in row.runs or "cross" in row.runs:
        if any(ours("ours", e) is None for e in row.eps):
            return None, "no dry run of ours"
        if "node" in row.runs:
            total += oracle + sum(ours("ours", e) for e in row.eps) * splits * 2
        for b in builds:
            if fmm3d("grid " + b, "1e-6") is None:
                notes.append(f"{b}: no dry run")
                continue
            if "node" in row.runs:
                # Held only where this row's own import brought the grid (its problem's name); a grid held
                # from a row of the same problem file at another k (before the store's path named k) is
                # none, and the dry run measured that row's two ends apart, adding nothing.
                own = dry.imported.get(row.id, {}).get(b) == f"{row.name}-{b}"
                before = dry.held.get(row.id, {}).get(b, 0) if held and own else 0
                fresh = dry.held.get(row.id, {}).get(b, 0) == 0
                missing = len(GRID) - before - (2 if held and fresh else 0)
                if grid:
                    total += sum(fmm3d("grid " + b, e) for e in GRID) * missing / len(GRID)
                total += sum(fmm3d("grid " + b, e) for e in row.eps) / n_eps * matched * 2 * repeat
            if "cross" in row.runs:
                total += sum(fmm3d("grid " + b, e) for e in row.eps)
        if "cross" in row.runs:
            ref = d.get("reference " + builds[0], {}).get("1e-12")
            if ref is None and row.id in dry.reference:
                # Held from a row of the same problem file at another k: its reference's seconds.
                sibling = next((r for r in rows or [] if problem_key(r) == problem_key(row) and r.id != row.id
                                and dry.seconds.get(r.id, {}).get("reference " + builds[0], {}).get("1e-12")), None)
                if sibling is not None:
                    ref = dry.seconds[sibling.id]["reference " + builds[0]]["1e-12"]
                    notes.append(f"the reference's seconds {sibling.id}'s (its store held at another k)")
            if ref is not None:
                total += ref
            total += sum(ours("ours", e) for e in row.eps)
    if "t1" in row.runs:
        if any(ours("ours 1x1", e) is None for e in row.eps):
            return None, "no dry run at 1 x 1"
        total += sum(ours("ours 1x1", e) for e in row.eps) * 2
        for b in builds:
            per = [fmm3d("t1 " + b, e) for e in row.eps]
            if None in per:
                notes.append(f"{b} one thread: no dry run")
                continue
            # The dry run's one-thread launches ran at the campaign's REPEAT already.
            total += sum(per) / n_eps * matched * 2
    if "levels" in row.runs:
        for b in builds:
            tb = "fastker-timed" if b == "fastker" else "timed"
            per = [fmm3d("levels " + tb, e) for e in row.eps]  # kind_of keeps "fastker-timed" whole
            if None in per:
                notes.append(f"{tb}: no dry run")
                continue
            total += sum(per) / n_eps * matched * repeat
    if "boxes" in row.runs:
        per = [fmm3d("boxes", e) for e in row.eps]
        if None in per:
            return None, "no dry run of boxes"
        total += sum(per)
    if "rustfft" in row.runs:
        per = [ours("fft", e) for e in row.eps]
        if None in per:
            return None, "no dry run of rustfft"
        total += sum(per) * splits * 2 * 2
    if "laplace" in row.runs:
        # Laplace's rows (CH9.1a2b2) run whole, once: the sum of their dry launches (ours' T9 launches, FMM3D's
        # problems, sweep, match and timed launches), one entry each without an eps.
        parts = {k: v for k, v in d.items() if k.startswith("laplace")}
        if not parts:
            return None, "no dry run of laplace"
        total += sum(sum(per.values()) for per in parts.values())
    if "memory" in row.runs:
        # Ours with the sampler, one untimed launch per ε and split (Helmholtz CH9.1a2a); the oracle once where
        # no other run of the row adds it.
        per = [ours("mem", e) for e in row.eps]
        if None in per:
            return None, "no dry run of memory"
        total += sum(per) * splits + (0.0 if "node" in row.runs else oracle)
    if row.id in dry.failed:
        notes.append("failed: " + ", ".join(dry.failed[row.id]))
    return total, "; ".join(notes)


# What a row of CH9.1a2 is estimated from: (a row of the same or a like problem, a factor, the reason). Since
# CH9.1a2a the memory, vec8 and pot rows, and since CH9.1a2b1 the grid rows (`estimate`'s `grid:` branch), have their
# own dry runs; `matrix` falls back to these where a machine's directories hold none (and no analogue).
ESTIMATES = {
    "memory": (lambda row: f"{row.id.replace('mem-', '')}", 0.25,
               "one split's two launches of ours at three ε, with the sampler"),
    "vec8": (lambda row: row.id.replace("v8-", ""), 1.5,
             "8 vectors: ours' evaluation and FMM3D's vectorised call about 8 times one, at three ε"),
    "pot": (lambda row: row.id.replace("pot-", ""), 0.5, "potentials only, at three ε"),
}


def estimate(row: Row, rows: List[Row], results: Dict[str, float]):
    """(seconds, source) of a CH9.1a2 row from a measured row, or (None, why)."""
    for run, (source, factor, why) in ESTIMATES.items():
        if run in row.runs:
            base = source(row)
            # The tier-1 rows' ids: w1-500, w2-500, w3-100, w3u-500 ("mem-w3u" -> "w3u-500").
            candidates = [base, base + "-500"]
            for c in candidates:
                if c in results:
                    return results[c] * factor, f"{factor}× {c}: {why}"
            return None, f"no measured row {base}"
    if row.case.startswith("grid:"):
        like = {"30": "w3-30", "100": "w3-100"}
        kd = row.case.split("@", 1)[1].split("/")[0].split("+")[0].lstrip("i")
        base = like.get(kd, "w3u-200")
        if base in results:
            return results[base] * 0.5, f"0.5× {base} (T3 of D1): a volume grid of 10⁶ points like W3"
        return None, f"no measured row {base}"
    if row.case.startswith("laplace:"):
        return 1800.0, "1,800 s: Laplace's T9 sweep at N = 10⁶, p 8 and 12, both builds (Phase 6 T9's launches)"
    return None, "no estimate"


# Rows the stopped dry runs did not reach or that failed on one machine (CH9.1a1's report, §2): (an analogue
# row, a factor before the ε count's, the reason). Where the row was measured on the other machine its
# seconds there times the analogue's ratio between the machines; else the analogue's seconds times the
# factor and the ratio of the rows' ε counts.
ANALOGUES = {
    "dp-w1-100": ("w1-100", 1.0, "the charges' row of the same case"),
    "dp-w3-100": ("w3-100", 1.0, "the charges' row of the same case"),
    "cd-w1-100": ("w1-100", 1.0, "the charges' row of the same case"),
    "m18-30": ("w1-250", 716000 / 497500, "W1 at kD = 250, N 716,000 over 497,500"),
    "m18-40": ("w1-500", 1274000 / 1990000, "W1 at kD = 500, N 1,274,000 over 1,990,000"),
    "m18-250": ("w1-500", 4478000 / 1990000, "W1 at kD = 500, N 4,478,000 over 1,990,000"),
    "t1-w1-500": ("t1-w1-100", 1990000 / 79600, "one thread on W1 at kD = 100, N 1,990,000 over 79,600"),
    "t1-w2-100": ("t1-w1-100", 127400 / 79600, "one thread on W1 at kD = 100, N 127,400 over 79,600"),
    "t1-w3-100": ("t1-w3-30", 4030000 / 108700, "one thread on W3 at kD = 30, N 4,030,000 over 108,700"),
    "t1-w3u-500": ("t1-w3-30", 1000000 / 108700, "one thread on W3 at kD = 30, N 10⁶ over 108,700"),
    "b16-w2-500": ("b16-w1-500", 3184000 / 1990000, "W1's box study at kD = 500, N 3,184,000 over 1,990,000"),
    "w1-1000": ("w1-500", 4.0, "W1 at kD = 500, N four times (fastker alone)"),
    "pw-1000": ("b11-pw-500", 4.0, "the plane wave at kD = 500, N four times (fastker alone)"),
}


def analogue_seconds(row: Row, rows: List[Row], measured: Dict[str, Dict[str, float]], machine: str):
    """(seconds before the margin, source) of a row without a dry run on `machine`, or (None, why)."""
    if row.id not in ANALOGUES:
        return None, "no analogue"
    src, factor, why = ANALOGUES[row.id]
    here = measured.get(machine, {})
    for other, there in measured.items():
        if other != machine and row.id in there and src in there and src in here and there[src] > 0:
            return there[row.id] * here[src] / there[src], (f"{other}'s seconds × {src}'s ratio {machine}/{other}"
                                                             f" ({why})")
    if src in here:
        source = next(r for r in rows if r.id == src)
        return here[src] * factor * len(row.eps) / len(source.eps), f"{factor:.3g}× {src} ({why}), ε count scaled"
    return None, f"no measured {src}"


def cut(rows: List[Row], seconds: Dict[str, Optional[float]], budget: float):
    """{id: (status, running total)}: tiers in order, rows in order; in while the total stays within."""
    status, total = {}, 0.0
    for row in sorted(rows, key=lambda r: r.tier):
        s = seconds.get(row.id)
        if s is None:
            status[row.id] = ("no time", total)
        elif total + s <= budget:
            total += s
            status[row.id] = ("in", total)
        else:
            status[row.id] = ("not run", total)
    return status


def hours(s):
    return "–" if s is None else f"{s / 3600:.2f}"


def cmd_matrix(args):
    budget, margin, dirs, elsewhere, held, only = 12.0, 1.25, {}, set(), True, {}
    i = 0
    while i < len(args):
        if args[i] == "--budget":
            budget, i = float(args[i + 1]), i + 2
        elif args[i] == "--margin":
            margin, i = float(args[i + 1]), i + 2
        elif args[i] == "--grid-elsewhere":
            elsewhere.add(args[i + 1])
            i += 2
        elif args[i] == "--no-held":
            held, i = False, i + 1
        elif args[i] == "--splits":
            for m in SPLITS:
                SPLITS[m] = int(args[i + 1])
            i += 2
        elif args[i] == "--eps":
            PROTOCOL["eps"] = D1 if args[i + 1] == "D1" else T3 if args[i + 1] == "T3" else args[i + 1].split(",")
            i += 2
        elif args[i] == "--repeat":
            PROTOCOL["repeat"] = int(args[i + 1])
            i += 2
        elif args[i] == "--only":
            for pair in args[i + 1].split(";"):
                m, _, rx = pair.partition("=")
                only[m] = re.compile(rx)
            i += 2
        else:
            key, _, path = args[i].partition("=")
            dirs[key], i = path, i + 1
    rows = read_matrix()
    ids = [r.id for r in rows]
    per_machine, notes, status, measured = {}, {}, {}, {}
    for machine, directory in dirs.items():
        dry = read_dry(directory, ids)
        points: Dict[str, int] = {}
        for d in directory.split(","):
            points.update(problem_points(d, rows))
        measured[machine] = {}
        for row in rows:
            if machine not in row.machines or row.needs != "-":
                continue
            s, note = row_seconds(row, dry, machine, points.get(row.name), machine not in elsewhere, held, rows)
            notes[(machine, row.id)] = note
            # A row with a failed launch counts with its failures noted (FMM3D out of memory or stopped at
            # some eps: those launches cost their seconds to the failure), unless it has an analogue.
            if s is not None and not (row.id in dry.failed and row.id in ANALOGUES):
                measured[machine][row.id] = s
    for machine in dirs:
        sec = {i: s * margin for i, s in measured[machine].items()}
        for row in rows:
            if machine not in row.machines:
                continue
            if row.needs == "a2":
                s, note = estimate(row, rows, measured[machine])
                notes[(machine, row.id)] = "estimate: " + note
                sec[row.id] = None if s is None else s * margin
            elif row.id not in sec:
                s, note = analogue_seconds(row, rows, measured, machine)
                if s is None and (set(ESTIMATES) & set(row.runs) or row.case.startswith(("grid:", "laplace:"))):
                    # A memory, vec8, pot (CH9.1a2a), grid (CH9.1a2b1) or Laplace (CH9.1a2b2) row without its own dry
                    # run: the estimate of before.
                    s, note = estimate(row, rows, measured[machine])
                if s is not None:
                    old = notes.get((machine, row.id), "")
                    notes[(machine, row.id)] = "estimate: " + note + (f" (dry run: {old})" if old else "")
                    sec[row.id] = s * margin
        if machine in only:
            sec = {i: v for i, v in sec.items() if only[machine].fullmatch(i)}
        per_machine[machine] = sec
        status[machine] = cut([r for r in rows if machine in r.machines and r.id in sec], sec, budget * 3600)
    machines = list(dirs)
    print(f"Budget {budget:g} h per machine, margin {margin:g}; hours per row (the margin in), its status "
          "and the machine's running total after it. FMM3D's grid: "
          + ("the store's held eps not counted" if held else "every eps counted (no import)")
          + "".join(f"; none on {m} (its matches from another machine's grid)" for m in sorted(elsewhere))
          + f"; ours at {SPLITS['K']} splits per ε"
          + (f"; every row at ε {','.join(PROTOCOL['eps'])}" if PROTOCOL["eps"] else "")
          + (f"; FMM3D's timed launches at REPEAT {PROTOCOL['repeat']}" if PROTOCOL["repeat"] else "")
          + "".join(f"; {m} only rows {rx.pattern}" for m, rx in only.items()) + ".")
    print()
    head = " | ".join(f"{m} h | {m} | {m} total" for m in machines)
    print(f"| tier | row | case | runs | needs | {head} | notes |")
    print("| ---: | --- | --- | --- | --- | " + " | ".join("---: | --- | ---:" for _ in machines) + " | --- |")
    for row in rows:
        cells = []
        for m in machines:
            if m not in row.machines:
                cells.append("– | – | –")
                continue
            st, tot = status[m].get(row.id, ("–", None))
            cells.append(f"{hours(per_machine[m].get(row.id))} | {st} | {hours(tot)}")
        note = "; ".join(f"{m}: {notes[(m, row.id)]}" for m in machines if notes.get((m, row.id)))
        print(f"| {row.tier} | {row.id} | {row.case} | {','.join(row.runs)} | {row.needs} | "
              f"{' | '.join(cells)} | {note} |")
    print()
    for m in machines:
        by_tier = {}
        for row in rows:
            if per_machine[m].get(row.id) is not None:
                by_tier[row.tier] = by_tier.get(row.tier, 0.0) + per_machine[m][row.id]
        print(f"- {m}, hours per tier (every row, the margin in): "
              + ", ".join(f"tier {t} {hours(v)}" for t, v in sorted(by_tier.items())))
    for m in machines:
        inside = [i for i, (s, _) in status[m].items() if s == "in"]
        out = [i for i, (s, _) in status[m].items() if s == "not run"]
        none = [i for i, (s, _) in status[m].items() if s == "no time"]
        total = sum(per_machine[m][i] for i in inside)
        print(f"- {m}: {len(inside)} rows in, {hours(total)} h; not run: {', '.join(out) or 'none'}; "
              f"no time: {', '.join(none) or 'none'}")


def problem_points(directory, rows: Optional[List[Row]] = None) -> Dict[str, int]:
    """{problem name: N} from the dry run's problems.log (`helmholtz_fmm3d problem`'s lines, the file
    written as `<name>.bin.tmp<pid>`, then renamed) and, for a problem already in the store, from the N
    column of a dry launch's table of a row of that problem."""
    found = {}
    log = Path(directory) / "problems.log"
    if log.is_file():
        for line in log.read_text().splitlines():
            m = re.search(r": (\d+) points, \d+ samples -> .*/([^/]+)\.bin(?:\.tmp\d*)?$", line)
            if m:
                found[m.group(2)] = int(m.group(1))
    for row in rows or []:
        if row.name in found:
            continue
        for path in sorted(Path(directory).glob(f"dry-{row.id}-ours-*.md")):
            n = next((common.number(r.row.get("N")) for r in common.compare_rows(path)), None)
            if n:
                found[row.name] = int(n)
                break
    return found


# --- selftest ---------------------------------------------------------------------------------------


def selftest():
    common.selftest()
    rows = parse_matrix("""
1 a w1@100 complex charges D1 node,cross K,L - CH9.1
1 b w1@100 complex charges T3 t1 K:fastker,L - CH9.1 (B6)
2 c w3:1000000@i10/constant real dipoles 1e-3 node L a2 2026-12-03 M26
""")
    assert [r.id for r in rows] == ["a", "b", "c"]
    assert rows[0].eps == D1 and rows[1].eps == T3 and rows[2].eps == ["1e-3"]
    assert rows[1].machines == {"K": ["fastker"], "L": ["default", "fastker"]}
    assert rows[2].name == "w3-n1000000-kdi10-constant-real-dipoles", rows[2].name
    assert rows[0].name == rows[1].name == "w1-kd100"
    assert rows[2].origin == "2026-12-03 M26"
    for bad in ("1 a w1@100 complex charges D1 bogus K - x", "1 a w1@100 complex charges D1 node X - x",
                "1 a w1@100 complex charges D1 node K - x\n1 a w1@10 complex charges D1 node K - x"):
        try:
            parse_matrix(bad)
        except ValueError:
            pass
        else:
            raise AssertionError(bad)
    assert problem_name("w1@500+10i/constant", "complex", "charges") == "w1-kd500+10i-constant"
    # The modifiers (Helmholtz CH9.1a2a): their own problem file for 8 vectors, refused alone.
    mods = parse_matrix("2 v w1@100 complex charges T3 node,vec8 K - o\n2 p w1@100 complex charges T3 node,pot K - o\n"
                        "1 m w1@500 complex charges T3 memory K - o")
    assert mods[0].name == "w1-kd100-v8" and mods[1].name == "w1-kd100" and problem_key(mods[0]) != problem_key(mods[1])
    for bad in ("2 v w1@100 complex charges T3 vec8 K - o", "2 v w1@100 complex charges T3 pot,vec8 K - o"):
        try:
            parse_matrix(bad)
        except ValueError:
            pass
        else:
            raise AssertionError(bad)
    read_matrix()  # the repository's matrix parses
    # Interpolation in log ε.
    assert interpolate({"1e-3": 10.0, "1e-9": 70.0}, "1e-6") == 40.0
    assert interpolate({"1e-3": 10.0}, "1e-8") == 10.0
    # The matches: closest, then the fastest within 5 % of its errors.
    cells = {"1e-3": {"s": 1.0, "phi": 2e-3, "grad": 3e-3}, "3e-4": {"s": 2.0, "phi": 4e-4, "grad": 6e-4},
             "2e-4": {"s": 1.5, "phi": 4.1e-4, "grad": 6.2e-4}, "1e-4": {"s": 3.0, "phi": 1e-4, "grad": 2e-4}}
    e, _, d = closest(cells, 4e-4, 6e-4)
    assert e == "3e-4" and d == 0.0
    assert fastest_within(cells, 4e-4, 6e-4)[0] == "2e-4"
    assert closest({}, 1e-3, 1e-3) is None and fastest_within({}, 1e-3, 1e-3) is None
    # Potentials only: φ alone decides (∇φ None on both sides).
    pots = {e: {"s": c["s"], "phi": c["phi"], "grad": None} for e, c in cells.items()}
    e, _, d = closest(pots, 4.1e-4, None)
    assert e == "2e-4" and d == 0.0
    assert fastest_within(pots, 4e-4, None)[0] == "2e-4"
    # The tables' `–` for ∇φ (potentials only) read as None, not skipped.
    import tempfile as _tempfile
    with _tempfile.TemporaryDirectory() as tmp:
        Path(tmp, "grid-p.md").write_text(
            "| Workload | N | kD | eps | run | threads | s | φ | ∇φ | φ ÷ first | ∇φ ÷ first | tree s | memory GB |\n"
            "| --- | ---: | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |\n"
            "| W1 | 7162 | 30 | 1e-3 | default | 4 | 0.130 | 7.500e-5 | – | 1.000 | – | 0.002 | 0.25 |\n")
        assert grid_cells(Path(tmp, "grid-p.md")) == {"default": {"1e-3": {"s": 0.13, "phi": 7.5e-5, "grad": None}}}
        Path(tmp, "ours-p-1e-3-2x3-a.md").write_text(
            "| Workload | N | kD | ε | code | threads | p by level | build s | run s | φ | ∇φ | all φ | all ∇φ "
            "| worst box φ / ε, ∇φ / ε | worst box / all (φ / ∇φ) of boxes | checksum | memory GB |\n"
            "| --- | ---: | --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- | --- | ---: |\n"
            "| W1 | 7162 | 30 | 1e-3 | ours (neon) | 2 × 2 | 12, 8 | 0.004 | 0.017 | 2.65e-5 | – | – | – | – | – "
            "| b3e0280bc968c587 | – |\n")
        assert our_errors(tmp, {"p"}) == {"1e-3": (2.65e-5, None)}, our_errors(tmp, {"p"})
        # `eps --eps` (Helmholtz CH9.1d): the given ε in place of the row's; the row's own (1e-6) finds no ours.
        import contextlib as _contextlib
        import io as _io
        Path(tmp, "m.txt").write_text("1 p w1@30 complex charges 1e-6 node K - o\n")
        for extra, want in (([], ""), (["--eps", "1e-3"], "p default 1e-3\n")):
            buf = _io.StringIO()
            with _contextlib.redirect_stdout(buf), _contextlib.redirect_stderr(_io.StringIO()):
                cmd_eps([tmp, "--matrix", str(Path(tmp, "m.txt")), "--machine", "K"] + extra)
            assert buf.getvalue() == want, (extra, buf.getvalue())
    # The cut: a row that does not fit is skipped and the next fitting one taken.
    r = parse_matrix("1 x w1@10 complex charges T3 node K - o\n1 y w1@30 complex charges T3 node K - o\n"
                     "2 z w1@100 complex charges T3 node K - o")
    st = cut(r, {"x": 5.0, "y": 9.0, "z": 4.0}, 10.0)
    assert st == {"x": ("in", 5.0), "y": ("not run", 5.0), "z": ("in", 9.0)}, st
    # The dry run's lines and the launch model on a made-up machine.
    assert kind_of("ours-1e-3-4x10") == ("ours", "1e-3")
    assert kind_of("grid-default-3e-3") == ("grid default", "3e-3")
    assert kind_of("reference-default-1e-12") == ("reference default", "1e-12")
    assert kind_of("ours-1e-3-1x1") == ("ours 1x1", "1e-3")
    assert kind_of("fft-1e-8-2x20") == ("fft", "1e-8")
    assert kind_of("levels-fastker-timed-1e-3") == ("levels fastker-timed", "1e-3")
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        Path(tmp, "runs.log").write_text("\n".join([
            "=== 2026-12-13 stage dry, tiers 1, rows all, machine K on node, job 1, 40 cores",
            "a default: imported the grid from /earlier/grid/w1-kd100-default",
            "held a default 14 of 14",
            "b default: imported the grid from /earlier/grid/w1-kd30-default",
            "held a fastker 0 of 14",
            "dry-a-ours-1e-3-4x10: exit 0, 12 s, x",
            "dry-a-ours-1e-8-4x10: exit 0, 20 s, x",
            "dry-a-grid-default-3e-3: exit 0, 10 s, x",
            "dry-a-grid-default-1e-9: exit 0, 22 s, x",
            "dry-a-grid-fastker-3e-3: exit 0, 5 s, x",
            "dry-a-grid-fastker-1e-9: exit 0, 11 s, x",
            "dry-a-reference-default-1e-12: exit 0, 40 s, x",
            "dry-a-full-default-1e-3: exit 9, 3 s, x",
            "dry-a-ours-1e-3-1x1: exit 0, 50 s, x",
            "boxes-a-1e-3: exit 0, 30 s, x",
        ]) + "\n")
        Path(tmp, "dry-a-ours-1e-3-4x10.err").write_text("oracle: computed in 2.000 s, written to f\n")
        dry = read_dry(tmp, ["a", "b"])
        assert dry.held == {"a": {"default": 14, "fastker": 0}} and dry.oracle == {"a": 2.0}
        assert dry.imported == {"a": {"default": "w1-kd100-default"}, "b": {"default": "w1-kd30-default"}}
        assert dry.seconds["a"]["ours"] == {"1e-3": 10.0, "1e-8": 20.0}, dry.seconds["a"]["ours"]
        assert dry.seconds["a"]["ours 1x1"] == {"1e-3": 50.0} and dry.seconds["a"]["boxes"] == {"1e-3": 30.0}
        assert dry.failed == {"a": ["a-full-default-1e-3"]}
        one = parse_matrix("1 a w1@100 complex charges 1e-3 node K - o")[0]
        s, note = row_seconds(one, dry, "K", points=80000)
        # ours: the oracle 2 + (12 - 2) x 4 splits x 2 launches; default: its grid held, 2 matched eps x
        # 2 launches x REPEAT 2 at 1e-3's seconds; fastker: its 12 grid eps the dry run did not add, then
        # the same as default.
        at = lambda b, e: interpolate(dry.seconds["a"]["grid " + b], e)  # noqa: E731
        expected = (2 + 10 * 8 + 2 * 2 * 2 * at("default", "1e-3") + sum(at("fastker", e) for e in GRID) * 12 / 14
                    + 2 * 2 * 2 * at("fastker", "1e-3"))
        assert 10 < at("default", "1e-3") < 12
        assert abs(s - expected) < 1e-9, (s, expected)
        assert "failed" in note
        # The memory rows: one launch per ε and split, and the oracle once (Helmholtz CH9.1a2a).
        log = Path(tmp, "runs.log")
        log.write_text(log.read_text() + "dry-m-mem-1e-3-4x10: exit 0, 7 s, x\ndry-m-mem-1e-8-4x10: exit 0, 9 s, x\n")
        Path(tmp, "dry-m-mem-1e-3-4x10.err").write_text("oracle: computed in 1.000 s, written to f\n")
        dry = read_dry(tmp, ["a", "b", "m"])
        assert dry.seconds["m"]["mem"] == {"1e-3": 6.0, "1e-8": 9.0} and dry.oracle["m"] == 1.0
        mem = parse_matrix("1 m w1@500 complex charges 1e-3,1e-8 memory K - o")[0]
        s, _ = row_seconds(mem, dry, "K")
        assert abs(s - ((6.0 + 9.0) * 4 + 1.0)) < 1e-9, s
        # Laplace's rows (CH9.1a2b2): their two whole launches summed.
        assert kind_of("laplace-ours") == ("laplace ours", "-")
        log.write_text(log.read_text() + "dry-lp-laplace-ours: exit 0, 300 s, x\ndry-lp-laplace-fmm3d: exit 0, 200 s, x\n")
        dry = read_dry(tmp, ["a", "b", "m", "lp"])
        lp = parse_matrix("3 lp laplace:sphere:1000000/constant real charges p8,p12 laplace K - o")[0]
        s, _ = row_seconds(lp, dry, "K")
        assert s == 500.0, s
    print("ch9-1-tables.py selftest: ok")


def main():
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit(2)
    command, args = sys.argv[1], sys.argv[2:]
    if command == "eps":
        cmd_eps(args)
    elif command == "dry":
        cmd_dry(args)
    elif command == "matrix":
        cmd_matrix(args)
    elif command == "seconds":
        cmd_seconds(args)
    elif command == "selftest":
        selftest()
    else:
        print(__doc__)
        sys.exit(2)


if __name__ == "__main__":
    main()
