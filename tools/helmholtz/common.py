#!/usr/bin/env python3
"""tools/helmholtz/common.py: what the report scripts of tools/helmholtz/ share (Helmholtz
CHA.10a, docs/helmholtz/tasks/CHA.10a.md): the Markdown row splitting, the parsers of the harness
examples' outputs and the geometric mean.

    python3 tools/helmholtz/common.py selftest

A new report script (in tools/helmholtz/tasks/, README.md) imports it rather than defining its own
`cells`, `tables` or parsers:

    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    import common  # noqa: E402

(a living tool beside this file takes `.parent`; the explicit path keeps the import working under `python3 -I`, which leaves the script's directory
off `sys.path`). The scripts written before CHA.10a keep their own copies, so their reports'
reproduction lines stay valid.

What it reads (one launch per file, the harness examples of tetraleaf-validate):
- every output: `tables` (each Markdown table, under its `## ` heading; `tables_text` of a text) and `find_table`;
- `helmholtz_accuracy`: `accuracy_rows` (its first table, one row per run, the ε added) and
  `build_rows` (its "Build" table, one row per run: several runs may share an ε);
- `helmholtz_boxes`: `boxes_runs` and `boxes_run` (the run rows: degrees, §9.1's ℓ2 errors, the
  worst box over ε, the build and the evaluation) and `boxes_regimes` (each run's regimes by level,
  the `- regimes, <run>: …` lines; Helmholtz CH5.1a) and `boxes_classes` (each run's diagonal classes
  by level, the `- classes, <run>: …` lines; Helmholtz CH5.1c2) and `boxes_reference` (what the "all
  φ, ∇φ" column measures, from the `Reference:` line; a table naming that column says it);
- `helmholtz_fmm3d compare`: `compare_rows` (one row per ε and code, ours and FMM3D's variants)
  and `build_rows` (its "Build" table, one row per ε), `compare_levels` (its "Levels" table: ours per
  ε and level, the seconds per kind; Helmholtz CH9.1c1); `compare_reference` (the crosscheck's
  reference line), `compare_sources` (the sources and moments from the same name; Helmholtz CH9.0b2)
  and `compare_case` (the case from `tools/fmm3d/run.sh`'s file name: real,
  imaginary or complex kD; Helmholtz CH5.3);
- `helmholtz_accuracy`, over its runs: `accuracy_worst` (the largest error over ε, φ or ∇φ;
  Helmholtz CH2.3d2);
- `helmholtz_calibrate`'s Yukawa level scans: `yukawa_points` (the `point: yukawa` lines), with
  `plateau` (the default rule's) and `yukawa_degree` (the plateau under the Yukawa term,
  `DegreeRule::degree_for`; Helmholtz CH2.3d1, CH2.3d2);
- FMM3D's driver logs of the timed builds (`tools/fmm3d/hfmm3d-levels.patch`, CH6.2d): `fmm3d_timed`
  (per eps token the last call's six step timers, its levels and the driver's seconds; Helmholtz CH9.1c1);
- every output: `machine_class` (`neon` or `x86` from its "Machine:" line), `cost_class` (the cost
  model's class: `avx2` where an x86 output's first table names the P2P kernel `avx2`, else
  `machine_class`; Helmholtz CHA.7d3) and `rank_threads` (a row's `ranks × threads` as one count;
  Helmholtz CH2.1d3c1).

Cells are split on every `|`: a cell that holds one (`helmholtz_boxes`' worst-box tables have
`|v| / r` in their header) shifts the columns after it in `tables`' row dicts. A header name that
repeats (`W` in `helmholtz_accuracy`'s "Empty boxes", `converted` in its "Leaf operators") is
numbered from its second time: `W`, then `W (2)`.

Python 3.9 standard library only.
"""

import math
import re
import sys
from pathlib import Path
from typing import Dict, Iterable, List, NamedTuple, Optional

_EPS = re.compile(r"ε = ([0-9.]+(?:e[+-]?[0-9]+)?)")


def cells(line):
    """The cells of a Markdown table row, stripped: `| a | b |` gives ["a", "b"]."""
    return [c.strip() for c in line.strip().strip("|").split("|")]


def number(text, default=None):
    """`text` as a float, or `default` where it is none (`–`, `-`, empty, None)."""
    try:
        return float(text)
    except (TypeError, ValueError):
        return default


def eps_token(text):
    """The tolerance of a label such as `ε = 1e-6` or `ε = 1e-6, defaults` (`"1e-6"`), or None."""
    m = _EPS.search(text or "")
    return m.group(1) if m else None


def bold(text, over):
    """`text` in bold where `over` holds (a bound exceeded)."""
    return f"**{text}**" if over else text


def gmean(values: Iterable[float]) -> float:
    """The geometric mean of the positive finite values, NaN where there are none. None, zero,
    negative and non-finite values are left out silently (a failed run's ratio): a caller for
    which one is an error checks for it first."""
    xs = [v for v in values if v is not None and math.isfinite(v) and v > 0]
    return math.exp(sum(map(math.log, xs)) / len(xs)) if xs else float("nan")


class Table(NamedTuple):
    """One Markdown table of an output."""

    heading: str  # the text of the last `## ` heading before it; "" before any
    header: List[str]
    rows: List[Dict[str, str]]  # each row by the header's cells


def _unique(header):
    seen, out = {}, []
    for name in header:
        seen[name] = seen.get(name, 0) + 1
        out.append(name if seen[name] == 1 else f"{name} ({seen[name]})")
    return out


def _is_rule(row):
    text = "".join(row)
    return "-" in text and set(text) <= set("-: ")


def tables(path) -> List[Table]:
    """Every Markdown table of an output, in order. A table is a run of lines starting with `|`;
    its first line is the header (repeated names numbered), a rule line (`| --- | ---: |`) is
    skipped."""
    return tables_text(Path(path).read_text(encoding="utf-8"))


def tables_text(text) -> List[Table]:
    """`tables` of a text (a script's own output, as its selftest reads it; Helmholtz CH9.1c1)."""
    out, heading, current = [], "", None
    for line in text.splitlines():
        if not line.startswith("|"):
            current = None
            if line.startswith("## "):
                heading = line[3:].strip()
            continue
        row = cells(line)
        if current is None:
            current = Table(heading, _unique(row), [])
            out.append(current)
        elif not _is_rule(row):
            current.rows.append(dict(zip(current.header, row)))
    return out


def find_table(found: List[Table], heading=None, first=None) -> Optional[Table]:
    """The first table under `heading` (any where None) whose header starts with the cell
    `first` (any where None), or None."""
    for t in found:
        if (heading is None or t.heading == heading) and (first is None or t.header[:1] == [first]):
            return t
    return None


def accuracy_rows(path) -> List[Dict[str, str]]:
    """`helmholtz_accuracy`'s run rows (its first table, before any heading), each with the key
    "ε" added from its `degrees` cell (None where the run names no tolerance)."""
    t = find_table(tables(path), heading="", first="Workload")
    rows = []
    for r in t.rows if t else []:
        r = dict(r)
        r["ε"] = eps_token(r.get("degrees"))
        rows.append(r)
    return rows


def build_rows(path) -> List[Dict[str, str]]:
    """The "Build" table's rows, the build by part in seconds, in order. `helmholtz_fmm3d
    compare`'s has one row per ε (its `ε` cell); `helmholtz_accuracy`'s one per run, named by
    its `Workload`, `kD`, `degrees`, `M2L` and `ranks × threads` cells, the key "ε" added from
    `degrees` (several runs may share an ε, so key the rows by all of these, not by ε alone)."""
    t = find_table(tables(path), heading="Build")
    rows = []
    for r in t.rows if t else []:
        if "ε" not in r:
            r = dict(r)
            r["ε"] = eps_token(r.get("degrees"))
        rows.append(r)
    return rows


def accuracy_worst(path):
    """The largest error over ε (φ or ∇φ, §9.1's relative ℓ2 over ε) of `helmholtz_accuracy`'s
    runs: (error / ε, the ε as printed, φ / ε, ∇φ / ε, the degrees by level), or None."""
    worst = None
    for r in accuracy_rows(path):
        eps = number(r["ε"])
        phi, grad = number(r.get("φ")), number(r.get("∇φ"))
        if eps is None or phi is None or grad is None:
            continue
        e = max(phi, grad) / eps
        if worst is None or e > worst[0]:
            worst = (e, r["ε"], phi / eps, grad / eps, r.get("p by level", ""))
    return worst


def plateau(epsilon):
    """The default degree rule's plateau ⌈0.30 L² + 0.25 L + 2.60⌉, L = log₁₀(1/ε), at least 0
    (`DegreeRule::plateau`; its ceiling forgives 10⁻⁹)."""
    l = math.log10(1.0 / epsilon)
    return max(0, math.ceil(0.30 * l * l + 0.25 * l + 2.60 - 1e-9))


def yukawa_degree(kappa_a, kappa_a0, epsilon, c=0.5, c2=0.15):
    """A Yukawa level's degree under a Yukawa term (`DegreeRule::degree_for`): the plateau at
    ε min(1, exp(c₂ κ a) / max(1, c κ a₀)); by default CH2.3d1's c = 0.5, c₂ = 0.15 (the library's
    default term since CH2.3d2 has a lower c₂: `ch2-3d2-tables.py`'s `DEFAULT_C2`)."""
    return plateau(epsilon * min(1.0, math.exp(c2 * kappa_a) / max(1.0, c * kappa_a0)))


def yukawa_points(paths) -> List[Dict]:
    """The `point: yukawa` lines of `helmholtz_calibrate`'s Yukawa level scans (one file per
    path, in order): dicts of `file`, `workload` (spaces restored), `density`, `kd`, `level`, `ka`
    (κ a), `ka0` (κ a 2^level, the domain's), `eps`, `half` (p at ε/2) and `full` (p at ε)."""
    out = []
    for path in paths:
        path = Path(path)
        for line in path.read_text(encoding="utf-8").splitlines():
            if not line.startswith("point: yukawa "):
                continue
            f = line.split()[2:]
            workload, density = (f[0].split("/") + ["random"])[:2]
            out.append({
                "file": path.name,
                "workload": workload.replace("_", " "),
                "density": density,
                "kd": f[1],
                "level": int(f[2]),
                "ka": float(f[3]),
                "ka0": float(f[3]) * 2 ** int(f[2]),
                "eps": float(f[4]),
                "half": int(f[5]),
                "full": int(f[6]),
            })
    return out


class BoxesRun(NamedTuple):
    """A run row of `helmholtz_boxes`."""

    label: str  # "ε = 1e-6, defaults"
    eps: Optional[str]  # "1e-6"
    p: str  # the degrees by level, as printed
    leaves: Optional[float]
    s91: List[float]  # §9.1's relative ℓ2 errors at the samples: φ, ∇φ
    all: List[Optional[float]]  # the relative ℓ2 errors over the reference's targets: φ, ∇φ
    worst: List[float]  # the worst box of φ and ∇φ over ε
    build: float  # seconds
    evaluate: float  # seconds


def boxes_runs(path) -> List[BoxesRun]:
    """`helmholtz_boxes`' run rows (`| ε = … |`, nine cells), in order; rows whose errors or
    times do not parse are left out."""
    runs = []
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        if not line.startswith("| ε = "):
            continue
        c = cells(line)
        if len(c) != 9:
            continue
        try:
            s91 = [float(v) for v in c[3].split(",")]
            worst = [float(v) for v in c[5].split(",")]
            build, evaluate = [float(v) for v in c[8].split(",")]
        except ValueError:
            continue
        runs.append(BoxesRun(c[0], eps_token(c[0]), c[1], number(c[2]), s91,
                             [number(v) for v in c[4].split(",")], worst, build, evaluate))
    return runs


def boxes_regimes(path) -> Dict[str, str]:
    """`helmholtz_boxes`' regimes by level per run label (`- regimes, ε = 1e-6, defaults: DDLLH`,
    proposal §3.6's letters; Helmholtz CH5.1a): {label: letters}; empty for outputs before CH5.1a."""
    out = {}
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        if line.startswith("- regimes, "):
            label, _, letters = line[len("- regimes, "):].rpartition(": ")
            out[label] = letters.strip()
    return out


def boxes_classes(path) -> Dict[str, List[int]]:
    """`helmholtz_boxes`' diagonal classes by level per run label (`- classes, ε = 1e-6, defaults, form
    radii: 0 0 34 27`, from level 0; Helmholtz CH5.1c2): {label: counts}; empty for outputs before
    CH5.1c2."""
    out = {}
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        if line.startswith("- classes, "):
            label, _, counts = line[len("- classes, "):].rpartition(": ")
            out[label] = [int(c) for c in counts.split()]
    return out


def boxes_reference(path) -> Optional[str]:
    """What `helmholtz_boxes`' "all φ, ∇φ" column measures (review 2026-12-08, B27), from its
    `Reference:` line: "every point" (the direct sum at every target), "samples + N per box of level L"
    (above `--full-max`: §9.1's samples and N random targets per box), with ", refined" where the worst
    boxes' points were added; None without the line. A table naming the column says which."""
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        if not line.startswith("Reference: "):
            continue
        if "(every point" in line:
            measure = "every point"
        else:
            m = re.search(r"§9\.1's samples and (\d+) per box of level (\d+)", line)
            if not m:
                return None
            measure = f"samples + {m.group(1)} per box of level {m.group(2)}"
        return measure + (", refined" if "worst boxes" in line else "")
    return None


def boxes_run(path) -> Optional[BoxesRun]:
    """`helmholtz_boxes`' first run row, or None."""
    runs = boxes_runs(path)
    return runs[0] if runs else None


class CompareRow(NamedTuple):
    """A row of `helmholtz_fmm3d compare`'s first table: ours, or one of FMM3D's variants."""

    eps: str  # "1e-6"
    code: str  # "ours (avx512)", "FMM3D default", "FMM3D fastker"
    threads: str  # "4 × 10" (ranks × threads) or "40"
    p: str  # our degrees by level, or FMM3D's "eps = …"
    build: Optional[float]  # seconds; None for FMM3D
    run: Optional[float]  # seconds
    phi: Optional[float]  # §9.1's relative ℓ2 error of φ at the samples
    grad: Optional[float]  # and of ∇φ
    memory: Optional[float]  # GB: ours the largest node's, FMM3D's its peak
    checksum: str
    row: Dict[str, str]  # every cell as printed (a failed FMM3D call: `run s` "failed (no output)")


def compare_rows(path) -> List[CompareRow]:
    """`helmholtz_fmm3d compare`'s rows (its first table), in order."""
    t = find_table(tables(path), heading="", first="Workload")
    rows = []
    for r in t.rows if t else []:
        if "code" not in r or "ε" not in r:
            continue
        memory = (r.get("memory GB") or "").split(" ")[0]
        rows.append(CompareRow(r["ε"], r["code"], r.get("threads", ""), r.get("p by level", ""),
                               number(r.get("build s")), number(r.get("run s")), number(r.get("φ")),
                               number(r.get("∇φ")), number(memory), r.get("checksum", ""), r))
    return rows


class CompareCase(NamedTuple):
    """A case of `tools/fmm3d/run.sh helmholtz`, from its file's name (Helmholtz CH5.3)."""

    workload: str  # as run.sh got it: "w1", "w1:100000", "w2:100000x100"
    kre: float  # Re kD
    kim: float  # Im kD
    density: str  # "random", "planewave", "constant"
    charges: str  # "complex" or "real"
    leaf: Optional[int]  # our points per leaf (`H_LEAF_SIZE`), None for the library's
    t1: bool  # one of `H_T1_CASES`' one-thread launches


_COMPARE_CASE = re.compile(
    r"^helmholtz-(?P<workload>.+?)-kd(?P<kd>i[0-9.]+|[0-9.]+(?:\+[0-9.]+i)?)"
    r"(?:-(?P<density>random|planewave|constant))?(?P<real>-real)?"
    r"(?:-(?P<sources>dipoles|both)-(?P<moments>random|normal))?(?:-n(?P<leaf>\d+))?(?P<t1>-t1)?\.md$")
_COMPARE_REFERENCE = re.compile(
    r"^Reference: FMM3D (\S+) at eps = (\S+), .*?φ ([0-9.e+-]+), ∇φ ([0-9.e+-]+); ([0-9.]+) s")


def compare_case(path) -> Optional[CompareCase]:
    """The case of a `helmholtz-<case>.md` that `tools/fmm3d/run.sh helmholtz` wrote, from its name:
    a real kD (`kd500`), an imaginary one (`kdi30`, Helmholtz CH2.5) or a complex one (`kd500+10i`,
    Helmholtz CH5.3); None for any other file."""
    m = _COMPARE_CASE.match(Path(path).name)
    if not m:
        return None
    kd = m.group("kd")
    if kd.startswith("i"):
        kre, kim = 0.0, float(kd[1:])
    elif "+" in kd:
        kre, kim = (float(x) for x in kd[:-1].split("+"))
    else:
        kre, kim = float(kd), 0.0
    workload = re.sub(r"-n(\d+(?:x\d+)?)$", r":\1", m.group("workload"))
    leaf = m.group("leaf")
    return CompareCase(workload, kre, kim, m.group("density") or "random",
                       "real" if m.group("real") else "complex", int(leaf) if leaf else None,
                       bool(m.group("t1")))


def compare_sources(path):
    """The sources of a `helmholtz-<case>.md` named as `compare_case` reads it (Helmholtz CH9.0b2,
    `H_SOURCES` and `H_MOMENTS` of `tools/fmm3d/run.sh`): (`charges`, None), or (`dipoles` or `both`,
    `random` or `normal`); None for any other file."""
    m = _COMPARE_CASE.match(Path(path).name)
    if not m:
        return None
    return (m.group("sources") or "charges", m.group("moments"))


def compare_reference(path):
    """`helmholtz_fmm3d compare`'s crosscheck reference, its "Reference:" line: (variant, eps as
    printed, its relative ℓ2 error of φ and of ∇φ at the samples, its seconds), or None."""
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        m = _COMPARE_REFERENCE.match(line)
        if m:
            return m.group(1), m.group(2), float(m.group(3)), float(m.group(4)), float(m.group(5))
    return None


LEVEL_KINDS = ("P2M", "M2M", "M2L s", "L2L", "L2P", "P2P", "P2L", "M2P")


class CompareLevel(NamedTuple):
    """A row of `helmholtz_fmm3d compare`'s "Levels" table (Helmholtz CH9.1c1): ours on one level."""

    eps: str
    level: int
    kw: float  # |k| times the level's box side (`abs(k) w`; the modulus of FMM3D's `zk`)
    p: int
    v_pairs: int
    m2l: str  # the M2L that ran: "diagonal 34/34", "waves", "RCR", "Batched", "–"
    seconds: Dict[str, float]  # by kind (LEVEL_KINDS, "M2L s" as "M2L"), each the slowest rank's


def compare_levels(path) -> List[CompareLevel]:
    """`helmholtz_fmm3d compare`'s "Levels" table, in order; empty for outputs before CH9.1c1."""
    t = find_table(tables(path), heading="Levels")
    rows = []
    for r in t.rows if t else []:
        seconds = {k.replace(" s", ""): number(r.get(k), 0.0) for k in LEVEL_KINDS}
        rows.append(CompareLevel(r["ε"], int(r["level"]), number(r["abs(k) w"], 0.0), int(r["p"]),
                                 int(r["V pairs"]), r["M2L"], seconds))
    return rows


FMM3D_LEVEL_FIELDS = ("ilev", "zkre", "zkim", "nterms", "mode", "nlams", "nwaves", "nboxes", "setup",
                      "list4", "m2e", "gather", "pw_ts", "list3_ts", "ps", "ps_list3", "hf_list4")


def _keyvalues(line):
    tokens = line.split()
    return {t[:-1]: tokens[i + 1] for i, t in enumerate(tokens[:-1]) if t.endswith("=")}


class Fmm3dTimed(NamedTuple):
    """One eps token of a timed build's driver log: its last call (Helmholtz CH9.1c1)."""

    steps: List[float]  # `timeinfo` 1–6: P2M, M2M, M2L with lists 3 and 4, L2L, L2P, P2P (hfmm3d.f)
    levels: List[Dict[str, float]]  # the `hfmm3d-level:` lines, FMM3D_LEVEL_FIELDS
    seconds: float  # the driver's seconds per call (`helmholtz: token=… seconds=`)


def fmm3d_timed(path) -> Dict[str, Fmm3dTimed]:
    """{eps token: its last call} of a timed build's driver log (CH6.2d's `hfmm3d-steps:` line, then
    its `hfmm3d-level:` lines, per call; the driver's checks before `helmholtz: problem` skipped; the
    `helmholtz: token=` line ends a launch). A launch that printed no such line is left out."""
    result, calls, on = {}, [], False
    for line in Path(path).read_text(encoding="utf-8", errors="replace").splitlines():
        line = line.strip()
        if line.startswith("helmholtz: problem"):
            on, calls = True, []
        elif line.startswith("# "):
            on, calls = False, []
        elif not on:
            continue
        elif line.startswith("hfmm3d-steps:"):
            kv = _keyvalues(line)
            calls.append(([float(kv[f"t{i}"]) for i in range(1, 7)], []))
        elif line.startswith("hfmm3d-level:") and calls:
            kv = _keyvalues(line)
            calls[-1][1].append({k: float(kv[k]) for k in FMM3D_LEVEL_FIELDS})
        elif line.startswith("helmholtz: token=") and calls:
            # `token=1e-3 threads=40 repeat=1 seconds=  9.05E-01`: joined and spaced values.
            m = re.match(r"helmholtz: token=(\S+) .*seconds=\s*(\S+)", line)
            steps, levels = calls[-1]
            result[m.group(1)] = Fmm3dTimed(steps, levels, float(m.group(2)))
            on, calls = False, []
    return result


def fmm3d_level_m2l(level) -> tuple:
    """FMM3D's M2L on one of its levels (CH6.2d's reading): (M2L, list 3, list 4, setup) seconds; on a
    plane-wave level (mode 1) the multipoles to waves plus the parents' loop times its plane-wave share
    of the thread-seconds, the rest of that loop list 3; on a point-and-shoot level (mode 2) its loops."""
    if level["mode"] == 1:
        busy = level["pw_ts"] + level["list3_ts"]
        share = level["pw_ts"] / busy if busy > 0 else 1.0
        return (level["m2e"] + level["gather"] * share, level["gather"] * (1 - share), level["list4"],
                level["setup"])
    if level["mode"] == 2:
        return level["ps"], level["ps_list3"], level["hf_list4"], level["setup"]
    return 0.0, 0.0, 0.0, level["setup"]


def machine_class(path):
    """`neon` where the output's "Machine:" line names aarch64, else `x86` (also without the line)."""
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        if line.startswith("Machine:"):
            return "neon" if "aarch64" in line else "x86"
    return "x86"


def cost_class(path):
    """The cost model's machine class of an output (Helmholtz CHA.7d3, `helmholtz_costs` by `Isa`):
    `avx2` where `machine_class` is `x86` and the first table with a `P2P` column names `avx2` (the
    P2P kernel's ISA, which also sets the leaf kernels and the leaf size), else `machine_class`."""
    klass = machine_class(path)
    if klass != "x86":
        return klass
    for table in tables(path):
        if "P2P" in table.header and table.rows:
            return "avx2" if table.rows[0]["P2P"] == "avx2" else klass
    return klass


def rank_threads(row):
    """A row's `ranks × threads` cell as their product (`1 × 40` gives 40)."""
    ranks, threads = (int(x) for x in row["ranks × threads"].split("×"))
    return ranks * threads


def selftest():
    """The parsers on lines of each format; raises AssertionError on a failure."""
    import tempfile

    assert cells("| a | b c |  |") == ["a", "b c", ""]
    assert number("1.5e-3") == 1.5e-3 and number("–") is None and number(None, 0.0) == 0.0
    assert eps_token("ε = 1e-6, defaults") == "1e-6" and eps_token("ε = 1e-3") == "1e-3"
    assert eps_token("p = 12") is None and eps_token(None) is None
    assert bold("1.2", True) == "**1.2**" and bold("0.8", False) == "0.8"
    assert abs(gmean([2.0, 8.0]) - 4.0) < 1e-12
    assert gmean([4.0, float("nan"), 0.0, None]) == 4.0 and math.isnan(gmean([]))
    with tempfile.TemporaryDirectory() as d:
        boxes = Path(d) / "boxes.md"
        boxes.write_text(
            "# The box study\n\nRuns: the degrees by level; …\n\n"
            "| run | p by level | leaves | §9.1 φ, ∇φ | all φ, ∇φ | worst box / ε | worst / ℓ2 | boxes > ε φ, ∇φ | build, evaluate s |\n"
            "| --- | --- | ---: | --- | --- | --- | --- | --- | --- |\n"
            "| ε = 1e-6, defaults | 0×2, 17, 15×2 | 232 | 1.65e-8, 1.38e-7 | 1.74e-8, 1.70e-7 | 0.46, 7.14 | 27, 42 | 0, 16 of 1080 | 0.04, 0.05 |\n"
            "| ε = 1e-8, defaults | 0×2, 30 | 232 | –, – | –, – | –, – | –, – | – | 0.04, 0.05 |\n"
            "\n| # | cell | centre | error / ε | targets | boundary | |v| / r, levels 2–1 | level parts | M2L parts |\n"
            "| ---: | --- | --- | ---: | ---: | --- | --- | --- | --- |\n"
            "| 1 | (1, 1, 1) | (0.750, 0.750, 0.750) | 7.14 | 99 | yes |  |  |  |\n"
            "\n- regimes, ε = 1e-6, defaults: DDDLLH\n- regimes, ε = 1e-6, defaults (3 pruned): DDDLH\n"
            "- classes, ε = 1e-6, defaults: 0 0 0 0 0 12\n- classes, ε = 1e-6, defaults, form off: 0 0 0\n",
            encoding="utf-8")
        assert boxes_reference(boxes) is None  # no Reference line
        reference = Path(d) / "reference.md"
        reference.write_text("Reference: the direct sum at 1200 of 80000 targets (§9.1's samples and 2 per "
                             "box of level 4), 1.2 s.\n", encoding="utf-8")
        assert boxes_reference(reference) == "samples + 2 per box of level 4", boxes_reference(reference)
        reference.write_text("Reference: the direct sum at 5000 of 5000 targets (every point), 0.3 s.\n",
                             encoding="utf-8")
        assert boxes_reference(reference) == "every point"
        run = boxes_run(boxes)
        assert run == BoxesRun("ε = 1e-6, defaults", "1e-6", "0×2, 17, 15×2", 232.0, [1.65e-8, 1.38e-7],
                               [1.74e-8, 1.70e-7], [0.46, 7.14], 0.04, 0.05), run
        assert len(boxes_runs(boxes)) == 1  # the row without errors is left out
        assert boxes_regimes(boxes) == {"ε = 1e-6, defaults": "DDDLLH",
                                        "ε = 1e-6, defaults (3 pruned)": "DDDLH"}, boxes_regimes(boxes)
        assert boxes_classes(boxes) == {"ε = 1e-6, defaults": [0, 0, 0, 0, 0, 12],
                                        "ε = 1e-6, defaults, form off": [0, 0, 0]}, boxes_classes(boxes)
        found = tables(boxes)
        assert [len(t.rows) for t in found] == [2, 1] and found[1].header[:2] == ["#", "cell"]
        assert found[1].rows[0]["error / ε"] == "7.14"  # before the `|v|` cell, unshifted

        accuracy = Path(d) / "accuracy.md"
        accuracy.write_text(
            "# Helmholtz FMM against the sampled direct sum\n\nDensity: random\n\n"
            "| Workload | N | kD | degrees | build s | evaluate s | φ | ∇φ | checksum |\n"
            "| --- | ---: | --- | --- | ---: | ---: | ---: | ---: | --- |\n"
            "| W1 | 79578 | 100 + 10i | ε = 1e-3 | 0.09 | 0.11 | 3.18e-5 | 5.19e-5 | 6c8d3555ce5aad7b |\n"
            "| W1 | 79578 | 100 + 10i | ε = 1e-6 | 0.08 | 0.17 | 1.26e-7 | 3.09e-7 | 6b9d13e8d84a707b |\n"
            "\n## Empty boxes\n\n| Workload | N | kD | degrees | M2L | ranks × threads | rule | boxes without targets | their V | X | W | L2L | V without sources | W | M2M | V pairs | remote multipoles |\n"
            "| --- | ---: | --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |\n"
            "| W1 | 79578 | 100 + 10i | ε = 1e-3 | auto ≤ 15, pw ≥ 12 | 1 × 40 | on | 712 | 52512 | 3416 | 6496 | 712 | 31144 | 1704 | 712 | 44698 | 0 |\n"
            "\n## Build\n\n| Workload | degrees | M2L | build s | octree s |\n| --- | --- | --- | ---: | ---: |\n"
            "| W1 | ε = 1e-3 | rotation | 0.0880 | 0.0151 |\n| W1 | ε = 1e-3 | auto | 0.0870 | 0.0149 |\n"
            "| W1 | ε = 1e-6 | rotation | 0.0760 | 0.0150 |\n", encoding="utf-8")
        rows = accuracy_rows(accuracy)
        assert [(r["ε"], r["φ"], r["checksum"]) for r in rows] == [
            ("1e-3", "3.18e-5", "6c8d3555ce5aad7b"), ("1e-6", "1.26e-7", "6b9d13e8d84a707b")], rows
        empty = find_table(tables(accuracy), heading="Empty boxes").rows
        assert len(empty) == 1 and (empty[0]["W"], empty[0]["W (2)"], empty[0]["M2M"]) == ("6496", "1704", "712")
        build = build_rows(accuracy)  # two runs at 1e-3: both kept
        assert [(r["ε"], r["M2L"], r["octree s"]) for r in build] == [
            ("1e-3", "rotation", "0.0151"), ("1e-3", "auto", "0.0149"), ("1e-6", "rotation", "0.0150")], build
        assert find_table(tables(accuracy), heading="Leaves") is None

        compare = Path(d) / "compare.md"
        compare.write_text(
            "# Helmholtz FMM beside FMM3D: W1 at kD = 30\n\nMachine: …\n\n"
            "| Workload | N | kD | ε | code | threads | p by level | build s | run s | φ | ∇φ | all φ | all ∇φ | worst box φ / ε, ∇φ / ε | worst box / all (φ / ∇φ) of boxes | checksum | memory GB |\n"
            "| --- | ---: | --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- | --- | ---: |\n"
            "| W1 | 7162 | 30 | 1e-3 | ours (avx512) | 4 × 10 | 0×2, 11 | 0.11 | 0.01 | 5.07e-5 | 8.05e-5 | 5.27e-5 | 9.64e-5 | 0.58 / 1.60 | 10.9 / 16.6 of 56 | 4c1b1fff1a08174a | 0.87 (rank ≤ 0.22) |\n"
            "| W1 | 7162 | 30 | 1e-3 | FMM3D fastker | 40 | eps = 1e-3 | – | 0.03 | 7.48e-5 | 7.37e-5 | 7.57e-5 | 7.53e-5 | 0.35 / 0.35 | 4.6 / 4.7 of 56 | – | 0.02 |\n"
            "| W1 | 7162 | 30 | 1e-3 | FMM3D default | 40 | eps = 1e-3 | – | failed (no output) | – | – | – | – | – | – | – | – |\n"
            "\n## Build\n\nOurs, seconds.\n\n| ε | build | settings | evaluation | first evaluation |\n"
            "| --- | ---: | ---: | ---: | ---: |\n| 1e-3 | 0.1043 | 0.0032 | 0.0953 | 0.0935 |\n", encoding="utf-8")
        rows = [r[:-1] for r in compare_rows(compare)]  # without the cells as printed
        assert rows == [
            ("1e-3", "ours (avx512)", "4 × 10", "0×2, 11", 0.11, 0.01, 5.07e-5, 8.05e-5, 0.87, "4c1b1fff1a08174a"),
            ("1e-3", "FMM3D fastker", "40", "eps = 1e-3", None, 0.03, 7.48e-5, 7.37e-5, 0.02, "–"),
            ("1e-3", "FMM3D default", "40", "eps = 1e-3", None, None, None, None, None, "–"),
        ], rows
        assert compare_rows(compare)[2].row["run s"] == "failed (no output)"
        assert [(r["ε"], r["first evaluation"]) for r in build_rows(compare)] == [("1e-3", "0.0935")]
        assert compare_rows(boxes) == [] and build_rows(boxes) == []
        assert compare_reference(compare) is None and compare_reference(boxes) is None
        referenced = Path(d) / "helmholtz-w1-kd500+10i-constant-n16.md"
        referenced.write_text(
            "# Helmholtz FMM beside FMM3D\n\nReference: FMM3D default at eps = 1e-12, against the direct sum "
            "at the samples: φ 4.06e-11, ∇φ 8.88e-12; 10.91 s on 40 threads\n", encoding="utf-8")
        assert compare_reference(referenced) == ("default", "1e-12", 4.06e-11, 8.88e-12, 10.91)

        worst = accuracy_worst(accuracy)  # ∇φ at 1e-6: 0.309 ε
        assert worst[1] == "1e-6" and abs(worst[0] - 0.309) < 1e-12 and abs(worst[2] - 0.126) < 1e-12, worst
        assert accuracy_worst(boxes) is None

        scan = Path(d) / "scans-x.md"
        scan.write_text(
            "# scan\n\npoint: yukawa W2_(n_=_30000,_cap_×_100)@n16/constant 0+100i 6 1.3532 1e-6 20 19 34\n"
            "point: level W1 30 2 6.5 1e-6 18 17 30\n"
            "point: yukawa W1_(N_=_100000) 0+3i 2 1.299 1e-3 7 6 20\n", encoding="utf-8")
        pts = yukawa_points([scan])
        assert [(q["workload"], q["density"], q["level"], q["half"]) for q in pts] == [
            ("W2 (n = 30000, cap × 100)@n16", "constant", 6, 20), ("W1 (N = 100000)", "random", 2, 7)], pts
        assert abs(pts[0]["ka0"] - 1.3532 * 64) < 1e-9 and pts[1]["eps"] == 1e-3

    # The cases of run.sh's names: real, imaginary and complex kD (Helmholtz CH5.3).
    assert compare_case("helmholtz-w1-kd500.md") == ("w1", 500.0, 0.0, "random", "complex", None, False)
    assert compare_case("x/helmholtz-w1-n1000000-kdi30-real.md") == (
        "w1:1000000", 0.0, 30.0, "random", "real", None, False)
    assert compare_case("helmholtz-w1-n100000-kdi300-constant-real-n16.md") == (
        "w1:100000", 0.0, 300.0, "constant", "real", 16, False)
    assert compare_case("helmholtz-w1-kd100-t1.md") == ("w1", 100.0, 0.0, "random", "complex", None, True)
    assert compare_case("helmholtz-w1-kd500+10i-constant-n16.md") == (
        "w1", 500.0, 10.0, "constant", "complex", 16, False)
    assert compare_case("helmholtz-w2-n100000x100-kd300+0.1i-constant.md") == (
        "w2:100000x100", 300.0, 0.1, "constant", "complex", None, False)
    assert compare_case("helmholtz-w1-kd500.log") is None and compare_case("runs.md") is None
    assert compare_case("helmholtz-w1-n100000-kdi10-constant-real-dipoles-normal.md") == (
        "w1:100000", 0.0, 10.0, "constant", "real", None, False)
    assert compare_case("helmholtz-w3-n100000-kd500+30i-dipoles-random.md") == (
        "w3:100000", 500.0, 30.0, "random", "complex", None, False)
    assert compare_sources("helmholtz-w1-kd10-real-dipoles-random.md") == ("dipoles", "random")
    assert compare_sources("helmholtz-w1-kd10-both-normal-n16.md") == ("both", "normal")
    assert compare_sources("helmholtz-w1-kd500.md") == ("charges", None)
    assert compare_sources("runs.md") is None

    # compare's "Levels" (Helmholtz CH9.1c1) and a timed build's log (CH6.2d's lines, trimmed).
    with tempfile.TemporaryDirectory() as d:
        out = Path(d) / "c.md"
        out.write_text(
            "# Helmholtz FMM beside FMM3D\n\n| Workload | N | kD | ε | code |\n| --- | --- | --- | --- | --- |\n"
            "| W1 | 10 | 100 | 1e-3 | ours (neon) |\n\n## Levels\n\nOurs per level.\n\n"
            "| ε | level | abs(k) w | p | V pairs | M2L | P2M | M2M | M2L s | L2L | L2P | P2P | P2L | M2P |\n"
            "| --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |\n"
            "| 1e-3 | 2 | 25.00 | 28 | 2504 | diagonal 34/34 | 0.0000 | 0.0016 | 0.0060 | 0.0002 | 0.0000 | 0.0000 "
            "| 0.0000 | 0.0000 |\n"
            "| 1e-3 | 4 | 6.25 | 11 | 50562 | waves | 0.0023 | 0.0002 | 0.0150 | 0.0017 | 0.0043 | 0.0627 "
            "| 0.0012 | 0.0000 |\n", encoding="utf-8")
        levels = compare_levels(out)
        assert [(r.level, r.kw, r.p, r.v_pairs, r.m2l) for r in levels] == [
            (2, 25.0, 28, 2504, "diagonal 34/34"), (4, 6.25, 11, 50562, "waves")]
        assert levels[1].seconds == {"P2M": 0.0023, "M2M": 0.0002, "M2L": 0.015, "L2L": 0.0017,
                                     "L2P": 0.0043, "P2P": 0.0627, "P2L": 0.0012, "M2P": 0.0}
        before = Path(d) / "before.md"
        before.write_text("# An output before CH9.1c1\n\n| ε | build |\n| --- | ---: |\n| 1e-3 | 0.1 |\n",
                          encoding="utf-8")
        assert compare_levels(before) == []
        log = Path(d) / "timed.log"
        level = (" hfmm3d-level: ilev= {} zkre= {} zkim= 0.0 nterms= 35 mode= {} nlams= 41 nwaves= 3934 "
                 "nboxes= 64 setup= 0.17 list4= 0.5E-3 m2e= 0.006 gather= 0.02 pw_ts= 0.6 list3_ts= 0.2 "
                 "ps= 0.0 ps_list3= 0.0 hf_list4= 0.0\n")
        steps = " hfmm3d-steps: pwlevel= -2 t1= {} t2= 0.1 t3= 0.5 t4= 0.2 t5= 0.01 t6= 0.06\n"
        log.write_text(
            "# 2026-12-13 10:05:21 node job 1\n# env … token=1e-3\n"
            + steps.format("9.0") + level.format(0, 1.0, 0)
            + "helmholtz: problem n=79578 sampled=1000 targets=0 seed=1 zk= 1.0E+02 0.0E+00\n"
            + steps.format("0.001") + level.format(0, 99.99, 0) + level.format(2, 24.99, 1)
            + steps.format("0.002") + level.format(0, 99.99, 0) + level.format(2, 24.99, 1)
            + "helmholtz: token=1e-3 threads=40 repeat=2 seconds=  9.05E-01 out=x-1e-3.out\n"
            + "maxrss: token=1e-3 kb=3432140\n# 2026-12-13 10:05:22 node job 1\n"
            + "helmholtz: problem n=79578 sampled=1000 targets=0 seed=1 zk= 1.0E+02 0.0E+00\n"
            + steps.format("0.003") + "FAILED: exit 137\n", encoding="utf-8")
        timed = fmm3d_timed(log)
        assert list(timed) == ["1e-3"], timed  # the second launch printed no token line
        assert timed["1e-3"].steps == [0.002, 0.1, 0.5, 0.2, 0.01, 0.06] and timed["1e-3"].seconds == 0.905
        assert [lv["ilev"] for lv in timed["1e-3"].levels] == [0, 2]
        m2l, list3, list4, setup = fmm3d_level_m2l(timed["1e-3"].levels[1])
        assert abs(m2l - (0.006 + 0.02 * 0.75)) < 1e-12 and abs(list3 - 0.005) < 1e-12
        assert list4 == 0.5e-3 and setup == 0.17
        assert fmm3d_level_m2l(timed["1e-3"].levels[0]) == (0.0, 0.0, 0.0, 0.17)

    # The plateau and the term by hand (tests/helmholtz/degree.rs' `a_yukawa_term_by_hand`).
    assert plateau(1e-6) == 15 and plateau(1e-3) == 7 and plateau(1e-8) == 24
    assert yukawa_degree(1.0, 20.0, 1e-6) == 19 and yukawa_degree(0.0, 20.0, 1e-6) == 20
    assert yukawa_degree(10.0, 20.0, 1e-8) == 26 and yukawa_degree(16.0, 20.0, 1e-8) == 24
    assert yukawa_degree(1.0, 2.0, 1e-6) == 15

    # The machine class and the threads of a row.
    assert rank_threads({"ranks × threads": "1 × 40"}) == 40
    assert rank_threads({"ranks × threads": "4 × 18"}) == 72
    with tempfile.TemporaryDirectory() as d:
        for line, klass in (("Machine: Neoverse-V2, 72 physical, aarch64-linux, release build", "neon"),
                            ("Machine: Intel(R) Xeon(R) Gold 6248, x86_64-linux, release build", "x86"),
                            ("no machine line", "x86")):
            out = Path(d) / "out.md"
            out.write_text(f"# A launch\n\n{line}\n", encoding="utf-8")
            assert machine_class(out) == klass, line
            assert cost_class(out) == klass, line
        out = Path(d) / "out.md"
        for p2p, klass in (("avx2", "avx2"), ("avx512", "x86")):
            out.write_text("# A launch\n\nMachine: Intel(R) Xeon(R) Gold 6248, x86_64-linux, release build\n\n"
                           "| Workload | N | P2P | M2L |\n| --- | ---: | --- | --- |\n"
                           f"| W1 | 10 | {p2p} | auto |\n", encoding="utf-8")
            assert cost_class(out) == klass, p2p


if __name__ == "__main__":
    if sys.argv[1:] == ["selftest"]:
        selftest()
        print("selftest: ok")
    else:
        sys.exit(__doc__)
