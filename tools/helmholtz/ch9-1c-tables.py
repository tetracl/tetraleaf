#!/usr/bin/env python3
"""tools/helmholtz/ch9-1c-tables.py: the tables of Helmholtz CH9.1c's report (docs/helmholtz/tasks/CH9.1c1.md) from
the output directories of tools/helmholtz/ch9-1-runs.sh (CH9.1b on Kathleen, CH7.6 on locust).

    python3 tools/helmholtz/ch9-1c-tables.py compare <out-dir> --machine K|L [--grid-dir D] [--threshold 1.1]
        [--matrix M]
    python3 tools/helmholtz/ch9-1c-tables.py flagged <out-dir> [the same options]      # trace.txt's lines
    python3 tools/helmholtz/ch9-1c-tables.py trace <out-dir> [--matrix M]
    python3 tools/helmholtz/ch9-1c-tables.py accuracy <out-dir>
    python3 tools/helmholtz/ch9-1c-tables.py notrun K=<dir> L=<dir> [--rows "K=<regex>;L=<regex>"] [--matrix M]
    python3 tools/helmholtz/ch9-1c-tables.py splits <out-dir> [--tie 0.03]
    python3 tools/helmholtz/ch9-1c-tables.py nodes 1=<dir> 2=<dir> 4=<dir>
    python3 tools/helmholtz/ch9-1c-tables.py device <out-dir> --machine L [--grid-dir D] [--host-split 1x72]
        [--valid 1.01] [--matrix M]
    python3 tools/helmholtz/ch9-1c-tables.py kinds <out-dir> [--rows <regex>] [--eps e,…] [--host-split 1x72]
    python3 tools/helmholtz/ch9-1c-tables.py versus <old out-dir> <new out-dir>
    python3 tools/helmholtz/ch9-1c-tables.py levels <out-dir> --machine K|L [--grid-dir D] [--eps 1e-7,1e-8] [--matrix M]
    python3 tools/helmholtz/ch9-1c-tables.py memory <mem out-dir> --machine K|L [--node-dirs D,…] [--grid-dir D]
    python3 tools/helmholtz/ch9-1c-tables.py laplace <out-dir>
    python3 tools/helmholtz/ch9-1c-tables.py fft <out-dir>
    python3 tools/helmholtz/ch9-1c-tables.py boxes <boxes out-dir> [--cross-dir D]
    python3 tools/helmholtz/ch9-1c-tables.py b16 <out-dir>
    python3 tools/helmholtz/ch9-1c-tables.py selftest

Helmholtz CH9.1c2 (docs/helmholtz/tasks/CH9.1c2.md, review 2026-12-16 B34, B38–B40; fixed before its reruns): seconds
below 0.1 s print to the microsecond, and FMM3D's call and tree seconds come from the launch's log (`time/` or `t1/`
`<id>-<build>-<a|b>.log`, the last `helmholtz: token=<eps>` line's `seconds=` and `tree_s=`, full precision; the table's,
to the millisecond, without a log), so a flag on a run of milliseconds is read at the microsecond. **One run counted
once**: the cases of one row and kind at several ε whose ours (the device's in `device`) checksum is the same and whose
matches are the same build and eps under both rules are one run (W1 at kD = 10 is one leaf at every ε): each keeps its
line, marked "= <ε>" (the run's largest ε), and the summaries' means, ranges and flags take it once. The memory columns
are named: ours `Row::memory`, the resident growth over the build and evaluations summed over the ranks (a lower bound),
FMM3D's the launch's peak resident size. `versus`: per row, kind and ε ours in two out-dirs (a campaign and its rerun),
each at its best split, the ratio new ÷ old and whether the checksums agree.

The reading, fixed before the campaign's runs (the record's "How the comparison reads"):
- **ours** per row, code (`ours (avx512)`, `ours (neon)`; a device code of CH7.6 apart), ε and kind (`node` at the
  campaign's split, `t1` at 1 × 1): the smallest `build s` + `run s` (one evaluation, the second of the launch's two)
  over the launches a and b (`ours-<id>-<ε>-<split>-<a|b>.md`; over the splits too where several ran, CH4.5's best
  split), CH4.5's reading;
- **FMM3D** per build and eps: the smaller call of the launches a and b (`time-<id>.md`; one thread `t1-<id>.md`),
  its tree (`tree s`) apart;
- **the matches**: CH9.1a1's (`ch9-1-tables.py eps`): closest, and fastest within 5 % (B13), on the grid of
  `--grid-dir` (default the out-dir; locust's from Kathleen's: a row without a grid is named on stderr); per match the
  builds whose closest match is within a factor 10 of the closest build's (CH4.5's `fastest`; under both rules, so a
  within-5 % match more accurate than ours keeps its build), timed or not, and of those the faster call at the rule's
  eps; where none of them has a call the cell says "no call" (the build and eps to time);
- **the flag**: ours ÷ FMM3D's faster build above `--threshold` (1.1) under either match. Beside it our evaluation
  over FMM3D's call less its tree, and n*, the fewest evaluations after which one build and n evaluations of ours are
  strictly below n FMM3D calls: ⌊build ÷ (call − evaluation)⌋ + 1, "never" where our evaluation is not below the
  call.

`compare` prints the table and a summary per kind. `flagged` prints the trace list, one line per flagged case and
match: `<id> <node|t1> <build> <eps> <ε> <split> <code>` (`ch9-1-runs.sh`'s stage `trace` reads
`<out-dir>/trace.txt`; ours runs again at the flagged launch's split).
`trace` reads the trace stage's outputs (`trace-<id>-<kind>-<ε>.md`, ours with the "Levels" table; the timed
build's log `levels/trace-<id>-<kind>-<timed build>.log`) and prints per traced case the time by stage (FMM3D's
six step timers, `hfmm3d.f`'s steps 1–6, and its tree and lists as the call less the steps, beside ours by kind
summed over the levels and our build) and by level (FMM3D's level matched to ours by |k| w, the box side times |k|:
FMM3D's |zk|, ours `abs(k) w`, so Yukawa's imaginary k matches too; nearest in log within a factor √2; FMM3D's M2L, list 3, list 4 and setup, CH6.2d's reading, beside our M2L,
P2L and M2P), naming the stage and the level with the largest excess, ours less FMM3D. `accuracy`: the
crosscheck's cells per row, ε and code (`cross-<id>.md`: the samples, every target against FMM3D at 10⁻¹², the
worst box). `notrun`: each matrix row per machine, run or not, and the follow-up of each row not run (CH9.1d,
after CH9.1a2 where marked; a row of the campaign without its outputs, or whose FMM3D tables hold no call, named with
its failed launches, each launch of runs.log resolved to its row by the stage names of `ch9-1-runs.sh`).
`splits` (Helmholtz CH9.1b, review 2026-12-14 A27 and 2026-11-19 B6; docs/helmholtz/tasks/CH9.1b.md): ours per row, ε and
split of the out-dir's `node` launches, build + evaluation and the evaluation, each the minimum over launches a and b;
per split the geometric mean over the cases of its time ÷ the case's best and the cases it is best on; the split with
the smallest mean on build + evaluation is the node's best, splits within `--tie` (3 %) of it a tie. `nodes`: per row and
ε and per node count (each `<n>=<out-dir>` of `ch9-1-runs.sh` with NODES=n, the splits' ranks the total) the best split
on build + evaluation, and the strong efficiency T₁ ÷ (n · Tₙ) against the one node's best, on build + evaluation and
on the evaluation alone (each the best split's on its own measure).
`device` (Helmholtz CH7.6, docs/helmholtz/tasks/CH7.6.md, its reading fixed before the runs): the device path's
launches (`dev-<id>-<ε>-<split>-<a|b>.md`, `ch9-1-runs.sh`'s DEVICE_SPLITS), per row and ε the smaller build + second
evaluation of a and b, labelled apart from ours on the host: its errors over the host's best split's (valid within
`--valid`, 1.01×: the device at the host's matches; outside it, its matches recomputed on its own errors from the grid,
"no call" where FMM3D has none there), its first evaluation (the kernels' compiles), the ratios to FMM3D under both
matches, to the host's best split and to the host at `--host-split` (1 × 72, one process on every core), and a table
of its placement, transfers and launches per evaluation; a launch without a row is "failed" with the `.err`'s first
error line. `kinds`: per row, ε, level and kind with work, the device's and the host's `--host-split` launch (each the
one with the smaller build + evaluation) side by side: the count (compare's "Work"), the seconds ("Levels") and the
nanoseconds per unit of work, then per kind summed over every case of the out-dir; the device's seconds include each
call's transfers.

Helmholtz CH9.1d (docs/helmholtz/tasks/CH9.1d.md): `compare` takes the potentials-only rows (`pot`, matched on φ
alone). `levels` (the H9 gate's G9): per `levels` row and ε (10⁻⁷ and 10⁻⁸), ours' best launch of the problem's plain
`node` row beside each build's timed log at that build's closest eps, the `trace` tables, then the far field summed over
the levels per case. `memory` (CH9.1a2a's Also): ours' memory per node (`mem-<id>-<ε>-<split>.md`, the Pss summed over
the node's ranks, and the ranks' Σ VmHWM) beside FMM3D's launch peak at the closest match of the problem's `node` row
(`--node-dirs`, the directories holding it), two measures. `laplace` (B14, B15; CH9.1a2b2's rows): per row, p and build,
`tools/fmm3d/run.sh`'s match (`laplace-<id>-fmm3d/matched.txt`), ours' build and evaluation (`scaling`'s summary) beside
FMM3D's fastest call and tree, with 8 vectors and on one thread. `fft` (A20): the φ step's rustfft beside the product per row,
ε and split. `boxes` (the M6's NEON rows): `helmholtz_boxes --study single` per row and ε beside another machine's crosscheck,
two box measures named. `b16` (B16): per `b16-*` row and ε the worst box and the level with the largest part of the error.
`notrun` knows the `memory` and `laplace` outputs.

Python 3.9 standard library only; imports tools/helmholtz/common.py and ch9-1-tables.py.
"""

import importlib.util
import math
import re
import sys
from pathlib import Path
from typing import Dict, List, NamedTuple, Optional

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.dont_write_bytecode = True
import common  # noqa: E402

_spec = importlib.util.spec_from_file_location("ch9_1_tables", HERE / "ch9-1-tables.py")
ch9_1 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ch9_1)

THRESHOLD = 1.1
TIMED = {"default": "timed", "fastker": "fastker-timed"}
OURS_FILE = re.compile(r"ours-(.+)-(1e-\d+)-(\d+x\d+)-([ab])\.md$")
STAGES = (  # (name, FMM3D's step, our kinds)
    ("P2M", 0, ("P2M",)),
    ("M2M", 1, ("M2M",)),
    ("M2L, lists 3 and 4 (ours M2L, P2L, M2P)", 2, ("M2L", "P2L", "M2P")),
    ("L2L", 3, ("L2L",)),
    ("L2P", 4, ("L2P",)),
    ("P2P", 5, ("P2P",)),
)


def f(x, d=None):
    """`x` to `d` decimals; without `d` a time in seconds, to the microsecond below 0.1 s and to the millisecond from
    there (Helmholtz CH9.1c2, review 2026-12-16, B40)."""
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return "–"
    if d is None:
        d = 6 if abs(x) < 0.1 else 3
    return f"{x:.{d}f}"


class Ours(NamedTuple):
    split: str
    launch: str
    build: float
    run: float
    phi: Optional[float]
    grad: Optional[float]
    memory: Optional[float]
    checksum: str = ""

    @property
    def total(self):
        return self.build + self.run


class Call(NamedTuple):
    s: float
    tree: Optional[float]
    memory: Optional[float]
    launch: str


def kind_of(split):
    return "t1" if split == "1x1" else "node"


def split_ranks(split):
    """The order of `ch9-1-runs.sh`'s SPLITS (more ranks first): a tie at the digits shown goes to the earlier split."""
    r, t = split.split("x")
    return (-int(r), int(t))


def ours_best(directory, rid) -> Dict[tuple, Ours]:
    """{(code, ε, kind): the launch with the smallest build + evaluation} of a row's `ours` launches; a tie to the split
    with more ranks, then launch a (`split_ranks`, as `splits`)."""
    best: Dict[tuple, Ours] = {}
    for path in sorted(Path(directory).glob(f"ours-{rid}-*.md")):
        m = OURS_FILE.match(path.name)
        if not m or m.group(1) != rid:
            continue
        for r in common.compare_rows(path):
            if not r.code.startswith("ours") or r.build is None or r.run is None:
                continue
            o = Ours(m.group(3), m.group(4), r.build, r.run, r.phi, r.grad, r.memory, r.checksum)
            key = (r.code, r.eps, kind_of(m.group(3)))
            if key not in best or (o.total, split_ranks(o.split), o.launch) < (
                    best[key].total, split_ranks(best[key].split), best[key].launch):
                best[key] = o
    return best


FORTRAN_REAL = re.compile(r"^[+-]?(\d+\.?\d*|\.\d+)([EeDd][+-]?\d+)?$")


def log_seconds(log, token) -> Optional[tuple]:
    """(seconds, tree seconds or None) of the last `helmholtz: token=<token>` line of FMM3D's driver log (`seconds=`
    and `tree_s=`, each possibly followed by its value as the next word), as `helmholtz_fmm3d::seconds` and
    `tree_seconds` read it; None without one."""
    found = None
    for line in Path(log).read_text(errors="replace").splitlines() if Path(log).is_file() else []:
        words = line.split()
        if words[:2] != ["helmholtz:", f"token={token}"]:
            continue
        fields = {}
        for i, w in enumerate(words):
            for key in ("seconds=", "tree_s="):
                if w.startswith(key):
                    v = w[len(key):] or (words[i + 1] if i + 1 < len(words) else "")
                    if FORTRAN_REAL.match(v):
                        fields[key] = float(v.replace("D", "E").replace("d", "e"))
        if "seconds=" in fields:
            found = (fields["seconds="], fields.get("tree_s="))
    return found


def fmm3d_calls(path) -> Dict[str, Dict[str, Call]]:
    """{build: {eps: the faster of the launches a and b}} of a `time-<id>.md` or `t1-<id>.md` (`errors`), each call's
    seconds and tree seconds from its launch's log where present (`time/<id>-<run>.log`, `t1/…`; CH9.1c2, B40)."""
    out: Dict[str, Dict[str, Call]] = {}
    path = Path(path)
    if not path.is_file():
        return out
    stage, _, rid = path.stem.partition("-")
    for t in common.tables(path):
        for r in t.rows:
            run, s = r.get("run", ""), common.number(r.get("s"))
            if not run or "eps" not in r or s is None:
                continue
            build, _, launch = run.rpartition("-")
            if launch not in ("a", "b") or not build:
                build, launch = run, ""
            tree = common.number(r.get("tree s"))
            logged = log_seconds(path.parent / stage / f"{rid}-{run}.log", r["eps"])
            if logged:
                s, tree = logged[0], logged[1] if logged[1] is not None else tree
            c = Call(s, tree, common.number(r.get("memory GB")), launch)
            cur = out.setdefault(build, {}).get(r["eps"])
            if cur is None or c.s < cur.s:
                out[build][r["eps"]] = c
    return out


def grid_of(row, rows, grid_dir) -> Dict[str, Dict[str, dict]]:
    """The grid of the row's problem (a row of the same problem's `grid-<id>.md`), as `ch9-1-tables.py eps`."""
    for r in rows:
        if r.name == row.name:
            path = Path(grid_dir) / f"grid-{r.id}.md"
            if path.is_file():
                return ch9_1.grid_cells(path)
    return {}


def n_star(build, run, call):
    """The fewest evaluations n with one build and n evaluations of ours strictly below n calls; None: never."""
    if call <= run:
        return None
    return math.floor(build / (call - run)) + 1


class Match(NamedTuple):
    build: str
    eps: str
    d: float  # log10 of the factor between this eps's errors and ours (the closest rule's d at this eps)
    call: Optional[Call]  # None: no call at this eps (not timed, or failed)


def choose(matches: Dict[str, tuple], calls: Dict[str, Dict[str, Call]]) -> Optional[Match]:
    """`matches`: {build: (eps, d at that eps, the build's closest d)}. Among the builds whose closest match is within a
    factor 10 of the closest build's, timed or not, the faster call at their eps; where none of them has one, the
    closest of them without a call; None without a match. The eligibility reads each build's closest d under both
    rules, so a within-5 % match more accurate than ours (faster, B13) keeps its build eligible."""
    if not matches:
        return None
    dmin = min(c for _, _, c in matches.values())
    near = [(b, e, d, calls.get(b, {}).get(e), c) for b, (e, d, c) in matches.items() if c <= dmin + 1]
    timed = [t for t in near if t[3] is not None]
    b, e, d, call, _ = min(timed, key=lambda t: t[3].s) if timed else min(near, key=lambda t: t[4])
    return Match(b, e, d, call)


class Case(NamedTuple):
    row: object
    code: str
    kind: str
    eps: str
    ours: Ours
    rules: Dict[str, Optional[Match]]  # "closest", "within"

    def ratio(self, rule):
        m = self.rules.get(rule)
        return self.ours.total / m.call.s if m and m.call else None

    def flagged(self, threshold):
        return [rule for rule in ("closest", "within") if (self.ratio(rule) or 0) > threshold]

    def run_key(self):
        """What makes two cases of one row and kind one run: our checksum and both matches (CH9.1c2, B40)."""
        return (self.row.id, self.kind, self.code, self.ours.checksum,
                tuple((m.build, m.eps) if m else None for m in (self.rules.get("closest"), self.rules.get("within"))))


def same_runs(found) -> Dict[int, str]:
    """{index in `found`: the ε of the run it repeats} for every case that repeats another's run (the same `run_key`,
    a checksum present), each pointing at the run's largest ε; the summaries count those once (CH9.1c2, B40)."""
    first: Dict[tuple, tuple] = {}
    for i, c in enumerate(found):
        if not c.ours.checksum:
            continue
        k = c.run_key()
        if k not in first or float(c.eps) > float(first[k][1]):
            first[k] = (i, c.eps)
    return {i: first[c.run_key()][1] for i, c in enumerate(found)
            if c.ours.checksum and first[c.run_key()][0] != i}


def cases(out_dir, opts) -> List[Case]:
    rows = ch9_1.read_matrix(opts.get("--matrix", ch9_1.DEFAULT_MATRIX))
    machine = opts.get("--machine")
    if machine not in ("K", "L", "M"):
        sys.exit("ch9-1c-tables.py: --machine K or L (the builds per row are the machine's)")
    machine = "L" if machine == "M" else machine
    grid_dir = opts.get("--grid-dir", out_dir)
    found = []
    for row in rows:
        if machine not in row.machines or not {"node", "t1"} & set(row.runs):
            continue
        best = ours_best(out_dir, row.id)
        if not best:
            continue
        grid = grid_of(row, rows, grid_dir)
        if not grid:
            print(f"{row.id}: no grid for {row.name} in {grid_dir} (--grid-dir)", file=sys.stderr)
        calls = {"node": fmm3d_calls(Path(out_dir) / f"time-{row.id}.md"),
                 "t1": fmm3d_calls(Path(out_dir) / f"t1-{row.id}.md")}
        for (code, e, kind), o in sorted(best.items(), key=lambda kv: (kv[0][0], -float(kv[0][1]), kv[0][2])):
            # Potentials only (the `pot` rows, CH9.1a2a): no ∇φ, matched on φ alone (`ch9-1-tables.py`'s distance).
            no_grad = o.grad is None and "pot" not in row.runs
            if o.phi is None or no_grad or (kind == "node") != ("node" in row.runs):
                continue
            found.append(Case(row, code, kind, e, o, match_rules(row, machine, grid, calls[kind], o.phi, o.grad)))
    return found


def match_cells(case, rule):
    m = case.rules.get(rule)
    if not m:
        return ["–", "–", "–", "–"]
    if not m.call:
        return [f"{m.build}, {m.eps} ({10 ** m.d:.1f}), no call", "–", "–", "–"]
    o = case.ours
    tree = m.call.tree
    over = o.run / (m.call.s - tree) if tree is not None and m.call.s > tree else None
    n = n_star(o.build, o.run, m.call.s)
    return [f"{m.build}, {m.eps} ({10 ** m.d:.1f}), {f(m.call.s)}, {f(tree)}", f(case.ratio(rule), 2), f(over, 2),
            "never" if n is None else str(n)]


def cmd_compare(args):
    out_dir, opts = args[0], dict(zip(args[1::2], args[2::2]))
    threshold = float(opts.get("--threshold", THRESHOLD))
    found = cases(out_dir, opts)
    print(f"Ours: build + one evaluation, the faster of launches a and b; FMM3D: the faster build's call at the match "
          f"(within a factor 10 of the closer build's match), a and b's faster; flagged above {threshold}× under "
          "either match (docs/helmholtz/tasks/CH9.1c1.md).")
    print()
    print("| row | case | code | kind | ε | split | build s | evaluate s | ours s | ours GB (growth, ranks summed) "
          "| closest: build, eps (factor), call s, tree s | ours ÷ FMM3D | evaluate ÷ (call − tree) | n* "
          "| within 5 %: build, eps (factor), call s, tree s | ours ÷ FMM3D | evaluate ÷ (call − tree) | n* "
          "| FMM3D GB (peak) | flag |")
    print("| --- | --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | ---: | ---: "
          "| ---: | ---: | --- |")
    repeats = same_runs(found)
    for i, c in enumerate(found):
        o = c.ours
        m = c.rules.get("closest") or c.rules.get("within")
        flags = c.flagged(threshold)
        flag = "**" + ", ".join(flags) + "**" if flags else ""
        if i in repeats:
            flag = (flag + " " if flag else "") + f"(= {repeats[i]})"
        print("| " + " | ".join(
            [c.row.id, c.row.case, c.code, c.kind, c.eps, o.split, f(o.build), f(o.run), f(o.total), f(o.memory, 2)]
            + match_cells(c, "closest") + match_cells(c, "within")
            + [f(m.call.memory, 2) if m and m.call else "–", flag]) + " |")
    print()
    if repeats:
        print(f"Counted once (one run at several ε: the same checksum and matches, marked \"= <ε>\"): {len(repeats)} "
              "lines left out of the summaries.")
        print()
    for kind in ("node", "t1"):
        for code in sorted({c.code for c in found if c.kind == kind}):
            group = [c for i, c in enumerate(found) if c.kind == kind and c.code == code and i not in repeats]
            parts = []
            for rule in ("closest", "within"):
                ratios = [c.ratio(rule) for c in group if c.ratio(rule)]
                parts.append(f"{rule} gmean {f(common.gmean(ratios), 2)} over {len(ratios)}"
                             + (f" ({f(min(ratios), 2)}–{f(max(ratios), 2)})" if ratios else ""))
            flagged = [f"{c.row.id} {c.eps}" for c in group if c.flagged(threshold)]
            print(f"- {kind}, {code}: {len(group)} runs; " + "; ".join(parts)
                  + f"; flagged {len(flagged)}" + (f": {', '.join(flagged)}" if flagged else ""))


def cmd_flagged(args):
    out_dir, opts = args[0], dict(zip(args[1::2], args[2::2]))
    threshold = float(opts.get("--threshold", THRESHOLD))
    seen = set()
    found = cases(out_dir, opts)
    repeats = same_runs(found)
    for i, c in enumerate(found):
        if i in repeats:
            continue
        for rule in c.flagged(threshold):
            m = c.rules[rule]
            line = f"{c.row.id} {c.kind} {m.build} {m.eps} {c.eps} {c.ours.split} {c.code.replace(' ', '')}"
            if line not in seen:
                seen.add(line)
                print(line)


# --- the trace --------------------------------------------------------------------------------------


def read_trace_list(out_dir):
    path = Path(out_dir) / "trace.txt"
    lines = []
    for line in path.read_text().splitlines() if path.is_file() else []:
        fields = line.split("#", 1)[0].split()
        if len(fields) >= 6:
            lines.append(fields[:6])
    return lines


def match_levels(ours_levels, fmm3d_levels):
    """{our level: [FMM3D levels]} by |k| w (FMM3D's |zk|, ours `abs(k) w`), nearest in log within a factor √2; the
    rest under None."""
    out: Dict[Optional[int], list] = {}
    for lv in fmm3d_levels:
        kw = math.hypot(lv["zkre"], lv["zkim"])
        if kw <= 0 or not ours_levels:
            out.setdefault(None, []).append(lv)
            continue
        near = min(ours_levels, key=lambda o: abs(math.log(o.kw / kw)) if o.kw > 0 else math.inf)
        if near.kw > 0 and abs(math.log(near.kw / kw)) <= math.log(math.sqrt(2)) + 1e-9:
            out.setdefault(near.level, []).append(lv)
        else:
            out.setdefault(None, []).append(lv)
    return out


class Trace(NamedTuple):
    stages: List[tuple]  # (name, FMM3D s, ours s)
    levels: List[tuple]  # (our level or None, our cells, FMM3D cells, excess)
    worst_stage: Optional[tuple]
    worst_level: Optional[tuple]


def trace_case(ours_path, eps, timed: common.Fmm3dTimed) -> Trace:
    """The stage and level tables of one traced case (the module documentation)."""
    levels = [lv for lv in common.compare_levels(ours_path) if lv.eps == eps]
    rows = [r for r in common.compare_rows(ours_path) if r.code.startswith("ours") and r.eps == eps]
    build = rows[0].build if rows else None
    evaluate = rows[0].run if rows else None
    stages = []
    for name, step, kinds in STAGES:
        stages.append((name, timed.steps[step], sum(lv.seconds[k] for lv in levels for k in kinds)))
    ours_sum = sum(s for _, _, s in stages)
    stages.append(("the rest of the evaluation (ours: exchanges, waits)", 0.0,
                   max(0.0, evaluate - ours_sum) if evaluate is not None else None))
    stages.append(("FMM3D's tree and lists (the call less its steps); our build", max(0.0, timed.seconds - sum(timed.steps)), build))
    worst_stage = max(((n, (o or 0.0) - t) for n, t, o in stages), key=lambda x: x[1], default=None)
    matched = match_levels(levels, timed.levels)
    table = []
    for lv in levels + [None]:
        theirs = matched.get(lv.level if lv else None, [])
        if lv is None and not theirs:
            continue
        ours_s = (lv.seconds["M2L"], lv.seconds["P2L"], lv.seconds["M2P"]) if lv else (0.0, 0.0, 0.0)
        t = [common.fmm3d_level_m2l(x) for x in theirs]
        fm = tuple(sum(x[i] for x in t) for i in range(4))
        table.append((lv, theirs, ours_s, fm, sum(ours_s) - sum(fm)))
    worst_level = max(((lv.level if lv else None, ex) for lv, _, _, _, ex in table), key=lambda x: x[1], default=None)
    return Trace(stages, table, worst_stage, worst_level)


def cmd_trace(args):
    out_dir = Path(args[0])
    for rid, kind, build, eps, ours_eps, _split in read_trace_list(out_dir):
        timed_build = TIMED.get(build, build)
        log = out_dir / "levels" / f"trace-{rid}-{kind}-{timed_build}.log"
        ours_path = out_dir / f"trace-{rid}-{kind}-{ours_eps}.md"
        print(f"### {rid}, {kind}, ε = {ours_eps}: FMM3D {build} (timed: {timed_build}) at eps = {eps}")
        print()
        timed = common.fmm3d_timed(log).get(eps) if log.is_file() else None
        has_levels = ours_path.is_file() and bool(common.compare_levels(ours_path))
        if timed is None or not has_levels:
            why = []
            if timed is None:
                why.append(f"no call at eps {eps} in {log}" if log.is_file() else f"no {log}")
            if not has_levels:
                why.append(f"no Levels table in {ours_path}")
            print("Not traced: " + "; ".join(why) + ".")
            print()
            continue
        print_trace(trace_case(ours_path, ours_eps, timed), timed)


def print_trace(t: Trace, timed: common.Fmm3dTimed):
    """A traced case's stage and level tables and its largest excess (`trace`, `levels`)."""
    print(f"FMM3D's call {f(timed.seconds)} s (the timed build's, REPEAT 1). Seconds by stage; ours by kind summed "
          "over the levels, each kind the slowest rank's, so their sum can pass the evaluation by the ranks' "
          "imbalance (the rest then 0):")
    print()
    print("| stage | FMM3D s | ours s | ours − FMM3D s |")
    print("| --- | ---: | ---: | ---: |")
    for name, theirs, ours in t.stages:
        # 0.1 ms: ours per kind comes from "Levels" at that resolution (CH9.1c2's self-review); the build to the µs.
        d = None if name.startswith("FMM3D's tree") else 4
        print(f"| {name} | {f(theirs, d)} | {f(ours, d)} | {f(None if ours is None else ours - theirs, d)} |")
    print()
    print("By level (FMM3D's matched by k w; its M2L CH6.2d's reading, setup built in every call):")
    print()
    print("| our level | k w | p | M2L | M2L s | P2L s | M2P s | FMM3D level | zkre | nterms | mode "
          "| M2L s | list 3 s | list 4 s | setup s | ours − FMM3D s |")
    print("| ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: |")
    for lv, theirs, ours_s, fm, ex in t.levels:
        mine = ([str(lv.level), f(lv.kw, 2), str(lv.p), lv.m2l] if lv else ["–", "–", "–", "–"])
        fl = [", ".join(str(int(x["ilev"])) for x in theirs) or "–",
              ", ".join(f(x["zkre"], 2) for x in theirs) or "–",
              ", ".join(str(int(x["nterms"])) for x in theirs) or "–",
              ", ".join(common_mode(x) for x in theirs) or "–"]
        print("| " + " | ".join(mine + [f(x, 4) for x in ours_s] + fl + [f(x, 4) for x in fm] + [f(ex, 4)]) + " |")
    print()
    print(excess_line(t))
    print()


def excess_line(t: Trace) -> str:
    """The stage and the level where ours exceeds FMM3D the most, or that ours is at or below it on each."""
    stage = (f"stage {t.worst_stage[0]} (+{f(t.worst_stage[1])} s)" if t.worst_stage and t.worst_stage[1] > 0
             else "no stage (ours at or below FMM3D on each)")
    level = (f"level {'unmatched' if t.worst_level[0] is None else t.worst_level[0]} (+{f(t.worst_level[1], 4)} s)"
             if t.worst_level and t.worst_level[1] > 0 else "no level (ours at or below FMM3D on each)")
    return f"Largest excess: {stage}; {level}."


def common_mode(level):
    return {0: "–", 1: "pw", 2: "ps"}.get(int(level["mode"]), str(level["mode"]))


# --- accuracy and the rows not run ------------------------------------------------------------------


def cmd_accuracy(args):
    out_dir = Path(args[0])
    print("| row | ε | code | φ | ∇φ | all φ | all ∇φ | worst box φ / ε, ∇φ / ε |")
    print("| --- | --- | --- | ---: | ---: | ---: | ---: | --- |")
    for path in sorted(out_dir.glob("cross-*.md")):
        rid = path.name[len("cross-"):-len(".md")]
        for r in common.compare_rows(path):
            print(f"| {rid} | {r.eps} | {r.code} | {f(r.phi, 2) if r.phi is None else f'{r.phi:.2e}'} "
                  f"| {'–' if r.grad is None else f'{r.grad:.2e}'} | {r.row.get('all φ', '–')} "
                  f"| {r.row.get('all ∇φ', '–')} | {r.row.get('worst box φ / ε, ∇φ / ε', '–')} |")


def expected_outputs(row) -> List[str]:
    """The glob patterns a row's runs leave in the out-dir (`ch9-1-runs.sh`'s names; ε always starts `1e-`, so no other
    row's id can match)."""
    pats = []
    for run in row.runs:
        pats += {"node": [f"ours-{row.id}-1e-*-*-a.md", f"time-{row.id}.md"],
                 "t1": [f"ours-{row.id}-1e-*-1x1-a.md", f"t1-{row.id}.md"],
                 "cross": [f"cross-{row.id}.md"],
                 "levels": [f"levels-{row.id}.md"],
                 "rustfft": [f"fft-{row.id}-1e-*.md"],
                 "boxes": [f"boxes-{row.id}-1e-*.md"],
                 # CH9.1d: the memory launches, Laplace's two (CH9.1a2b2's Also); vec8 and pot modify the row's
                 # other runs and leave nothing of their own.
                 "memory": [f"mem-{row.id}-1e-*.md"],
                 "laplace": [f"laplace-{row.id}/t9-fmm3d-*.txt", f"laplace-{row.id}-fmm3d/matched.txt"],
                 "vec8": [], "pot": []}.get(run, [f"<{run}: CH9.1a2>"])
    return pats


def present(directory, pattern) -> bool:
    """Whether an output of the pattern exists and holds what it should: FMM3D's tables (`time-`, `t1-`, `levels-`)
    at least one call, `cross-` a row of ours, Laplace's `matched.txt` a match."""
    for path in Path(directory).glob(pattern):
        if path.name.startswith(("time-", "t1-", "levels-")):
            if fmm3d_calls(path):
                return True
        elif path.name.startswith("cross-"):
            if any(r.code.startswith("ours") for r in common.compare_rows(path)):
                return True
        elif path.name == "matched.txt":
            if laplace_matches(path):
                return True
        else:
            return True
    return False


STAGE_NAMES = ("ours", "fft", "time", "t1", "cross", "levels", "boxes", "trace", "dry", "grid")


def launch_row(name, ids) -> Optional[str]:
    """The row of a launch named by `ch9-1-runs.sh` (`<stage>-<id>-…`, the grid's `<id>-grid-…`, `errors`' file names):
    the longest id that the name, its stage word stripped, equals or starts with followed by a dash."""
    head, _, rest = name.partition("-")
    for candidate in ([rest] if head in STAGE_NAMES and rest else []) + [name]:
        hits = [i for i in ids if candidate == i or candidate.startswith(i + "-")]
        if hits:
            return max(hits, key=len)
    return None


LAUNCH_LINE = re.compile(r"^(?:errors )?(\S+?)(?:\.md)?: exit ([1-9]\d*)")


def failed_launches(directory, rid, ids) -> List[str]:
    """The launches of runs.log that exited non-zero and belong to row `rid` (`launch_row`)."""
    log = Path(directory) / "runs.log"
    if not log.is_file():
        return []
    failed = []
    for m in map(LAUNCH_LINE.match, log.read_text().splitlines()):
        if m and launch_row(m.group(1), ids) == rid:
            failed.append(m.group(1))
    return failed


def row_status(row, directory, chosen, ids=()) -> tuple:
    """(status, follow-up) of a row on one machine."""
    if row.needs == "a2":
        return "not run", "CH9.1d, after CH9.1a2"
    if not chosen:
        return "not run", "CH9.1d (beyond the two-hour budget)"
    missing = [p for p in expected_outputs(row) if p.startswith("<") or not present(directory, p)]
    if not missing:
        return "run", ""
    failed = failed_launches(directory, row.id, set(ids) | {row.id})
    return ("partly run" if len(missing) < len(expected_outputs(row)) else "failed",
            "missing " + ", ".join(missing) + (f"; failed: {', '.join(failed[:4])}" + (" …" if len(failed) > 4 else "")
                                               if failed else ""))


def cmd_notrun(args):
    opts = {args[i]: args[i + 1] for i in range(len(args) - 1) if args[i].startswith("--")}
    values = {i + 1 for i in range(len(args) - 1) if args[i].startswith("--")}
    dirs = dict(a.split("=", 1) for i, a in enumerate(args)
                if "=" in a and not a.startswith("--") and i not in values)
    only = {}
    for part in opts.get("--rows", "").split(";"):
        if "=" in part:
            k, v = part.split("=", 1)
            only[k.strip()] = re.compile(v)
    rows = ch9_1.read_matrix(opts.get("--matrix", ch9_1.DEFAULT_MATRIX))
    machines = [m for m in ("K", "L") if m in dirs]
    print("| tier | row | case | runs | origin | " + " | ".join(machines) + " | follow-up |")
    print("| ---: | --- | --- | --- | --- | " + " | ".join("---" for _ in machines) + " | --- |")
    counts = {m: {} for m in machines}
    for row in rows:
        cells, follow = [], []
        for m in machines:
            if m not in row.machines:
                cells.append("–")
                continue
            chosen = only[m].search(row.id) is not None if m in only else True
            status, up = row_status(row, dirs[m], chosen, [r.id for r in rows])
            counts[m][status] = counts[m].get(status, 0) + 1
            cells.append(status)
            if up and up not in follow:
                follow.append(up if len(machines) == 1 else f"{m}: {up}")
        if all(c in ("run", "–") for c in cells):
            continue
        print(f"| {row.tier} | {row.id} | {row.case} | {','.join(row.runs)} | {row.origin} | "
              + " | ".join(cells) + f" | {'; '.join(follow)} |")
    print()
    for m in machines:
        print(f"- {m}: " + ", ".join(f"{k} {v}" for k, v in sorted(counts[m].items())))


# --- splits and nodes (CH9.1b) ------------------------------------------------------------------------


class SplitTime(NamedTuple):
    build: float  # the launch's with the smaller build + evaluation
    run: float  # the smaller evaluation of launches a and b
    total: float  # the smaller build + evaluation of launches a and b


def split_times(directory) -> Dict[tuple, SplitTime]:
    """{(row, code, ε, split): SplitTime} of an out-dir's `node` launches of ours (1 × 1 left out)."""
    found: Dict[tuple, list] = {}
    for path in sorted(Path(directory).glob("ours-*.md")):
        m = OURS_FILE.match(path.name)
        if not m or m.group(3) == "1x1":
            continue
        for r in common.compare_rows(path):
            if r.code.startswith("ours") and r.build is not None and r.run is not None:
                found.setdefault((m.group(1), r.code, r.eps, m.group(3)), []).append((r.build + r.run, r.build, r.run))
    out = {}
    for key, launches in found.items():
        total, build, _ = min(launches)
        out[key] = SplitTime(build, min(x[2] for x in launches), total)
    return out


def cmd_splits(args):
    out_dir, opts = args[0], dict(zip(args[1::2], args[2::2]))
    tie = float(opts.get("--tie", 0.03))
    times = split_times(out_dir)
    cases_ = sorted({k[:3] for k in times}, key=lambda k: (k[0], k[1], -float(k[2])))
    splits = sorted({k[3] for k in times}, key=split_ranks)
    ratios = {s: {"total": [], "run": []} for s in splits}
    best_on = {s: {"total": 0, "run": 0} for s in splits}
    print("Ours per split, each the minimum over launches a and b; ÷ best: the case's best split on the same measure "
          "(docs/helmholtz/tasks/CH9.1b.md).")
    print()
    print("| row | code | ε | " + " | ".join(f"{s} build + eval s (÷ best)" for s in splits) + " | "
          + " | ".join(f"{s} eval s (÷ best)" for s in splits) + " | best |")
    print("| --- | --- | --- | " + " | ".join("---:" for _ in splits * 2) + " | --- |")
    for case in cases_:
        here = {s: times[case + (s,)] for s in splits if case + (s,) in times}
        cells = []
        for measure in ("total", "run"):
            best = min(getattr(t, measure) for t in here.values())
            for s in splits:
                if s not in here:
                    cells.append("–")
                    continue
                v = getattr(here[s], measure)
                ratios[s][measure].append(v / best)
                if v == best:
                    best_on[s][measure] += 1
                cells.append(f"{f(v)} ({f(v / best, 2)})")
        winner = min(here, key=lambda s: here[s].total)
        print(f"| {case[0]} | {case[1]} | {case[2]} | " + " | ".join(cells) + f" | {winner} |")
    print()
    means = {s: common.gmean(ratios[s]["total"]) if ratios[s]["total"] else math.nan for s in splits}
    for s in splits:
        print(f"- {s}: build + evaluation gmean ÷ best {f(means[s], 3)} over {len(ratios[s]['total'])} cases, best on "
              f"{best_on[s]['total']}; evaluation gmean ÷ best "
              f"{f(common.gmean(ratios[s]['run']) if ratios[s]['run'] else None, 3)}, best on {best_on[s]['run']}")
    finite = [s for s in splits if not math.isnan(means[s])]
    if finite:
        top = min(finite, key=lambda s: means[s])
        ties = [s for s in finite if s != top and means[s] <= means[top] * (1 + tie)]
        print(f"- The node's best split: {top}" + (f"; within {tie:.0%} of it (a tie): {', '.join(ties)}" if ties
                                                    else f"; none within {tie:.0%} of it"))


def cmd_nodes(args):
    dirs = {}
    for a in args:
        n, _, d = a.partition("=")
        dirs[int(n)] = split_times(d)
    if 1 not in dirs:
        raise SystemExit("ch9-1c-tables.py nodes: needs 1=<one node's out-dir>")
    best: Dict[int, Dict[tuple, tuple]] = {}
    for n, times in dirs.items():
        per: Dict[tuple, tuple] = {}
        for (rid, code, eps, split), t in sorted(times.items(), key=lambda kv: split_ranks(kv[0][3])):
            key = (rid, code, eps)
            old = per.get(key)
            total = (t.total, split) if old is None or t.total < old[0][0] else old[0]
            run = (t.run, split) if old is None or t.run < old[1][0] else old[1]
            per[key] = (total, run)
        best[n] = per
    multi = sorted({k for n in best if n > 1 for k in best[n]}, key=lambda k: (k[0], k[1], -float(k[2])))
    counts = sorted(best)
    print("Ours on 1 and several Kathleen nodes (multi-node rows, labelled apart: FMM3D runs on one node); per node "
          "count the best split on build + evaluation (minimum over launches a and b) and the smallest evaluation; "
          "efficiency T₁ ÷ (n · Tₙ) against one node's best (docs/helmholtz/tasks/CH9.1b.md).")
    print()
    print("| row | code | ε | nodes | split | build + eval s | efficiency | eval split | eval s | efficiency |")
    print("| --- | --- | --- | ---: | --- | ---: | ---: | --- | ---: | ---: |")
    for key in multi:
        one = best[1].get(key)
        for n in counts:
            here = best[n].get(key)
            if here is None:
                print(f"| {key[0]} | {key[1]} | {key[2]} | {n} | – | – | – | – | – | – |")
                continue
            (total, split), (run, run_split) = here
            e_total = one[0][0] / (n * total) if one else None
            e_run = one[1][0] / (n * run) if one else None
            print(f"| {key[0]} | {key[1]} | {key[2]} | {n} | {split} | {f(total)} | {f(e_total, 2)} | {run_split} "
                  f"| {f(run)} | {f(e_run, 2)} |")


# --- the device path (CH7.6) -------------------------------------------------------------------------

DEV_FILE = re.compile(r"dev-(.+)-(1e-\d+)-(\d+x\d+)-([ab])\.md$")
# `OperatorKind::ALL`'s order: the order of the counts in `compare`'s "Work" (`Row::rank_work`). CH7.6's campaign
# binary headed that table in "Levels"' order (P2M, M2M, M2L, L2L, L2P, P2P, P2L, M2P) over counts in this one, so
# `work_table` reads it by position.
KINDS = ("P2M", "M2M", "M2L", "P2L", "L2L", "L2P", "M2P", "P2P")
# The kinds before the leaf step (step 6: L2P, M2P, P2P), each synchronous on the device: every call downloads what
# it added. The device's P2P is not (it adds into the device's output, downloaded at the end), so its time lands in
# the next call that syncs (the next level's L2P or M2P) or in the final download: the leaf step is compared as one
# sum with the evaluation's rest (the evaluation less every level call).
BEFORE_LEAVES = ("P2M", "M2M", "M2L", "P2L", "L2L")
LEAF_STEP = "L2P + M2P + P2P + rest"
VALID = 1.01


def launch_best(directory, rid, prefix, split=None) -> Dict[str, tuple]:
    """{ε: (Ours, path, CompareRow)} of a row's launches `<prefix>-<id>-<ε>-<split>-<a|b>.md` (at `split` alone where
    given): the one with the smallest build + evaluation, a tie to launch a."""
    pattern = DEV_FILE if prefix == "dev" else OURS_FILE
    best: Dict[str, tuple] = {}
    for path in sorted(Path(directory).glob(f"{prefix}-{rid}-*.md")):
        m = pattern.match(path.name)
        if not m or m.group(1) != rid or (split and m.group(3) != split):
            continue
        for r in common.compare_rows(path):
            if not r.code.startswith("ours") or None in (r.build, r.run, r.phi, r.grad):
                continue
            o = Ours(m.group(3), m.group(4), r.build, r.run, r.phi, r.grad, r.memory, r.checksum)
            cur = best.get(r.eps)
            if cur is None or (o.total, o.launch) < (cur[0].total, cur[0].launch):
                best[r.eps] = (o, path, r)
    return best


FAILURE = re.compile(r"panicked|error|failed|killed", re.I)


def failed_device(directory, rid) -> Dict[str, Dict[str, str]]:
    """{ε: {launch: the first error line of its `.err`}} for every device launch of the row without a row of ours;
    a panic's message (the line after `panicked at <place>:` since Rust 1.73) appended to its line."""
    out: Dict[str, Dict[str, str]] = {}
    for path in sorted(Path(directory).glob(f"dev-{rid}-*.md")):
        m = DEV_FILE.match(path.name)
        if not m or m.group(1) != rid or any(r.code.startswith("ours") for r in common.compare_rows(path)):
            continue
        err = path.with_suffix(".err")
        lines = err.read_text(errors="replace").splitlines() if err.is_file() else []
        i = next((i for i, ln in enumerate(lines) if FAILURE.search(ln)), None)
        text = "no output" if i is None else lines[i].strip()
        if i is not None and "panicked at" in lines[i] and i + 1 < len(lines):
            text += " " + lines[i + 1].strip()
        out.setdefault(m.group(2), {})[f"{m.group(3)}-{m.group(4)}"] = text[:160]
    return out


def first_evaluation(path, eps) -> Optional[float]:
    for r in common.build_rows(path):
        if r.get("ε") == eps:
            return common.number(r.get("first evaluation"))
    return None


def device_table(path) -> Dict[str, Dict[str, str]]:
    """{ε: row} of `compare`'s table "Device" (Helmholtz CH7.6)."""
    t = common.find_table(common.tables(path), heading="Device")
    return {r["ε"]: r for r in (t.rows if t else [])}


def work_table(path) -> Dict[tuple, Dict[str, int]]:
    """{(ε, level): {kind: count}} of `compare`'s table "Work" (Helmholtz CH7.6), its counts by position in `KINDS`
    (`OperatorKind::ALL`) order whatever the header names (CH7.6's campaign binary named them in "Levels"' order)."""
    t = common.find_table(common.tables(path), heading="Work")
    out = {}
    for r in t.rows if t else []:
        counts = [r[h] for h in t.header[2:]]
        out[(r["ε"], int(r["level"]))] = {k: int(common.number(c, 0)) for k, c in zip(KINDS, counts)}
    return out


def rules_for(row, rows, machine, grid_dir, calls, phi, grad) -> Dict[str, Optional[Match]]:
    """The two matches of `cases` at the errors (phi, grad), on the row's grid and calls."""
    return match_rules(row, machine, grid_of(row, rows, grid_dir), calls, phi, grad)


def match_rules(row, machine, grid, calls, phi, grad) -> Dict[str, Optional[Match]]:
    """The matches closest and within 5 % at the errors (phi, grad) on a row's grid, among the machine's builds."""
    closest, within = {}, {}
    for build in row.machines[machine]:
        cells = grid.get(build, {})
        c = ch9_1.closest(cells, phi, grad)
        w = ch9_1.fastest_within(cells, phi, grad)
        if c:
            closest[build] = (c[0], c[2], c[2])
        if c and w:
            within[build] = (w[0], ch9_1.distance(w[1], phi, grad), c[2])
    return {"closest": choose(closest, calls), "within": choose(within, calls)}


def ratio_cells(o: Ours, m: Optional[Match]):
    if not m or not m.call:
        return ["–" if not m else f"{m.build}, {m.eps}, no call", "–", "–"]
    tree = m.call.tree
    over = o.run / (m.call.s - tree) if tree is not None and m.call.s > tree else None
    return [f"{m.build}, {m.eps}", f(o.total / m.call.s, 2), f(over, 2)]


def cmd_device(args):
    out_dir, opts = args[0], dict(zip(args[1::2], args[2::2]))
    valid = float(opts.get("--valid", VALID))
    host_split = opts.get("--host-split", "1x72")
    machine = opts.get("--machine", "L")
    machine = "L" if machine == "M" else machine
    grid_dir = opts.get("--grid-dir", out_dir)
    rows = ch9_1.read_matrix(opts.get("--matrix", ch9_1.DEFAULT_MATRIX))
    host = {(c.row.id, c.eps): c for c in cases(out_dir, {**opts, "--machine": machine}) if c.kind == "node"}
    print(f"The device path (labelled apart), build + one evaluation, the faster of launches a and b; errors at the "
          f"samples over the host's best split's (valid ≤ {valid}: FMM3D at the host's matches, else on the device's "
          f"own); ÷ host: the host's best split, and {host_split} (docs/helmholtz/tasks/CH7.6.md).")
    print()
    print("| row | case | ε | split | build s | evaluate s | device s | first evaluation s | φ | ∇φ | ÷ host errors "
          "| closest: build, eps | device ÷ FMM3D | evaluate ÷ (call − tree) | within 5 %: build, eps | device ÷ FMM3D "
          "| evaluate ÷ (call − tree) | host best split | ÷ host best | evaluate ÷ host best's | "
          f"÷ host {host_split} | evaluate ÷ host {host_split}'s |")
    print("| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: | --- | ---: "
          "| ---: | --- | ---: | ---: | ---: | ---: |")
    ratios: Dict[str, list] = {k: [] for k in ("closest", "within", "closest run", "within run", "best", "best run",
                                               "split", "split run")}
    faster, invalid, no_host, failed, transfers, repeats = 0, [], [], [], [], 0
    for row in rows:
        if machine not in row.machines or "node" not in row.runs:
            continue
        dev = launch_best(out_dir, row.id, "dev")
        fails = failed_device(out_dir, row.id)
        one = launch_best(out_dir, row.id, "ours", host_split)
        runs: Dict[tuple, str] = {}  # one run counted once (CH9.1c2, B39): checksum and matches -> its largest ε
        for e in sorted(set(dev) | set(fails), key=lambda x: -float(x)):
            for launch, text in sorted(fails.get(e, {}).items()):
                failed.append(f"{row.id} {e} {launch} ({text})")
            if e not in dev:
                first = next(iter(sorted(fails[e].items())))[1]
                print(f"| {row.id} | {row.case} | {e} | – | failed: {first} |" + " – |" * 17)
                continue
            o, path, _ = dev[e]
            h = host.get((row.id, e))
            err = max(o.phi / h.ours.phi, o.grad / h.ours.grad) if h and h.ours.phi and h.ours.grad else None
            if h and err is not None and err <= valid:
                rules = h.rules
            else:
                (invalid if h else no_host).append(f"{row.id} {e}")
                calls = fmm3d_calls(Path(out_dir) / f"time-{row.id}.md")
                rules = rules_for(row, rows, machine, grid_dir, calls, o.phi, o.grad)
            key = (o.checksum, tuple((m.build, m.eps) if m else None
                                     for m in (rules.get("closest"), rules.get("within"))))
            again = runs.get(key) if o.checksum else None
            if o.checksum and again is None:
                runs[key] = e
            repeats += again is not None
            counted = ratios if again is None else {k: [] for k in ratios}
            for rule in ("closest", "within"):
                m = rules.get(rule)
                if m and m.call:
                    counted[rule].append(o.total / m.call.s)
                    if m.call.tree is not None and m.call.s > m.call.tree:
                        counted[rule + " run"].append(o.run / (m.call.s - m.call.tree))
            cells = []
            if h:
                counted["best"].append(o.total / h.ours.total)
                counted["best run"].append(o.run / h.ours.run)
                faster += again is None and o.total < h.ours.total
                cells += [h.ours.split, f(o.total / h.ours.total, 2), f(o.run / h.ours.run, 2)]
            else:
                cells += ["–", "–", "–"]
            if e in one:
                s = one[e][0]
                counted["split"].append(o.total / s.total)
                counted["split run"].append(o.run / s.run)
                cells += [f(o.total / s.total, 2), f(o.run / s.run, 2)]
            else:
                cells += ["–", "–"]
            shown = e if again is None else f"{e} (= {again})"
            print("| " + " | ".join([row.id, row.case, shown, o.split, f(o.build), f(o.run), f(o.total),
                                     f(first_evaluation(path, e)), f"{o.phi:.2e}", f"{o.grad:.2e}", f(err, 4)]
                                    + ratio_cells(o, rules.get("closest")) + ratio_cells(o, rules.get("within"))
                                    + cells) + " |")
            t = device_table(path).get(e)
            if t:
                transfers.append((row.id, e, t))
    print()

    def mean(key):
        v = ratios[key]
        return f"{f(common.gmean(v), 2)} over {len(v)}" + (f" ({f(min(v), 2)}–{f(max(v), 2)})" if v else "")

    # The evaluation ratios first (CH9.1c2, review 2026-12-16 B39: build + evaluation measures the one-rank build).
    print(f"- one run counted once (the same checksum and matches at several ε, marked \"= <ε>\"): {repeats} lines "
          "left out of the means")
    print(f"- device evaluation ÷ (FMM3D call − tree): closest {mean('closest run')}; within 5 % {mean('within run')}")
    print(f"- device evaluation ÷ host: best split's {mean('best run')}; {host_split}'s {mean('split run')}")
    print(f"- device ÷ FMM3D, build + evaluation: closest {mean('closest')}; within 5 % {mean('within')}")
    print(f"- device ÷ host, build + evaluation: best split {mean('best')}, faster on {faster}; {host_split} "
          f"{mean('split')}")
    print(f"- errors beyond {valid}× the host's (matches on the device's own): {len(invalid)}"
          + (f": {', '.join(invalid)}" if invalid else ""))
    print(f"- no host case (matches on the device's own errors): {len(no_host)}"
          + (f": {', '.join(no_host)}" if no_host else ""))
    print(f"- failed launches: {len(failed)}" + (f": {'; '.join(failed)}" if failed else ""))
    if transfers:
        print()
        print("The device's placement and its last evaluation's transfers and launches (compare's \"Device\" table).")
        print()
        print("| row | ε | on the device | upload MB | download MB | uploads | downloads | launches | syncs "
              "| diagonal launches | diagonal host pairs | matrix launches | plane-wave launches |")
        print("| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
        for rid, e, t in transfers:
            keys = ["evaluation upload bytes", "evaluation download bytes", "evaluation uploads",
                    "evaluation downloads", "evaluation launches", "evaluation syncs", "diagonal launches",
                    "diagonal host pairs", "matrix launches", "plane-wave launches"]
            print(f"| {rid} | {e} | {t.get('on the device', '–')} | " + " | ".join(t.get(k, "–") for k in keys) + " |")


def cmd_versus(args):
    """Ours in two out-dirs, per row, code, kind and ε, each at its best split (`ours_best`): the campaign's and its rerun
    (CH9.1c2, review 2026-12-16 B38)."""
    if len(args) < 2:
        raise SystemExit("ch9-1c-tables.py versus <old out-dir> <new out-dir>")
    old_dir, new_dir = args[0], args[1]

    def ids(directory):
        return {m.group(1) for p in Path(directory).glob("ours-*.md") if (m := OURS_FILE.match(p.name))}

    print(f"Ours in {old_dir} (old) and {new_dir} (new): build + one evaluation at each's best split, the faster of "
          "launches a and b (docs/helmholtz/tasks/CH9.1c2.md).")
    print()
    print("| row | code | kind | ε | old split | old s | new split | new s | new ÷ old | old evaluate s | new evaluate s "
          "| new ÷ old evaluate | checksums |")
    print("| --- | --- | --- | --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | --- |")
    totals, runs, differ, missing = [], [], [], []
    for rid in sorted(ids(old_dir) | ids(new_dir)):
        old, new = ours_best(old_dir, rid), ours_best(new_dir, rid)
        for key in sorted(set(old) | set(new), key=lambda k: (k[0], k[2], -float(k[1]))):
            code, e, kind = key
            o, n = old.get(key), new.get(key)
            if o is None or n is None:
                missing.append(f"{rid} {kind} {e} ({'old' if o is None else 'new'})")
                print(f"| {rid} | {code} | {kind} | {e} | " + " | ".join(
                    [o.split, f(o.total)] if o else ["–", "–"]) + " | " + " | ".join(
                    [n.split, f(n.total)] if n else ["–", "–"]) + " | – | – | – | – | – |")
                continue
            same = ("–" if not (o.checksum or n.checksum) else
                    "same" if o.checksum == n.checksum else "differ")
            if same == "differ":
                differ.append(f"{rid} {kind} {e}")
            totals.append(n.total / o.total)
            runs.append(n.run / o.run)
            print(f"| {rid} | {code} | {kind} | {e} | {o.split} | {f(o.total)} | {n.split} | {f(n.total)} "
                  f"| {f(n.total / o.total, 2)} | {f(o.run)} | {f(n.run)} | {f(n.run / o.run, 2)} | {same} |")
    print()
    if totals:
        print(f"- new ÷ old: build + evaluation gmean {f(common.gmean(totals), 3)} over {len(totals)} "
              f"({f(min(totals), 2)}–{f(max(totals), 2)}); evaluation gmean {f(common.gmean(runs), 3)} "
              f"({f(min(runs), 2)}–{f(max(runs), 2)})")
    print(f"- checksums differ: {len(differ)}" + (f": {', '.join(differ)}" if differ else ""))
    print(f"- in one out-dir only: {len(missing)}" + (f": {', '.join(missing)}" if missing else ""))


def cmd_kinds(args):
    out_dir, opts = args[0], dict(zip(args[1::2], args[2::2]))
    host_split = opts.get("--host-split", "1x72")
    only = re.compile(opts.get("--rows", "."))
    eps_only = set(opts["--eps"].split(",")) if "--eps" in opts else None
    rows = ch9_1.read_matrix(opts.get("--matrix", ch9_1.DEFAULT_MATRIX))
    groups = BEFORE_LEAVES + (LEAF_STEP,)
    totals: Dict[str, list] = {k: [0.0, 0.0, 0] for k in groups}  # device s, host s, cases
    lines, steps = [], []
    for row in rows:
        dev = launch_best(out_dir, row.id, "dev")
        one = launch_best(out_dir, row.id, "ours", host_split)
        for e in sorted(set(dev) & set(one), key=lambda x: -float(x)):
            sides = []
            for _, path, r in (dev[e], one[e]):
                levels = {lv.level: lv for lv in common.compare_levels(path) if lv.eps == e}
                sides.append((levels, work_table(path), r.run))
            (dl, dw, d_eval), (hl, hw, h_eval) = sides
            shown = only.search(row.id) and (eps_only is None or e in eps_only)
            before = [0.0, 0.0]
            for level in sorted(set(dl) & set(hl)):
                for kind in KINDS:
                    count = dw.get((e, level), {}).get(kind, 0)
                    ds, hs = dl[level].seconds.get(kind, 0.0), hl[level].seconds.get(kind, 0.0)
                    if not count and not ds and not hs:
                        continue
                    if kind in BEFORE_LEAVES:
                        totals[kind][0] += ds
                        totals[kind][1] += hs
                        before[0] += ds
                        before[1] += hs
                    if shown:
                        if hw.get((e, level), {}).get(kind, 0) != count:
                            print(f"{row.id} {e} level {level} {kind}: the work counts differ, device {count}, host "
                                  f"{hw.get((e, level), {}).get(kind, 0)}", file=sys.stderr)
                        per = (lambda sec: f"{1e9 * sec / count:.1f}" if count else "–")
                        async_p2p = kind == "P2P"
                        d_cell = "async" if async_p2p else f"{ds:.4f}"
                        d_per = "–" if async_p2p else per(ds)
                        ratio = "–" if async_p2p or not hs else f(ds / hs, 2)
                        lines.append(f"| {row.id} | {e} | {level} | {kind} | {dl[level].p} | {dl[level].m2l} | {count} "
                                     f"| {d_cell} | {hs:.4f} | {d_per} | {per(hs)} | {ratio} |")
            # The leaf step with the rest: the evaluation less the kinds before it.
            d_leaf, h_leaf = d_eval - before[0], h_eval - before[1]
            totals[LEAF_STEP][0] += d_leaf
            totals[LEAF_STEP][1] += h_leaf
            if shown:
                steps.append(f"| {row.id} | {e} | {d_eval:.4f} | {h_eval:.4f} | {before[0]:.4f} | {before[1]:.4f} "
                             f"| {d_leaf:.4f} | {h_leaf:.4f} | {f(d_leaf / h_leaf, 2) if h_leaf > 0 else '–'} |")
            for kind in groups:
                totals[kind][2] += 1
    print(f"The device and the host at {host_split} per level and kind, each the launch with the smaller build + "
          "evaluation; seconds of the last evaluation's level calls (the device's with their transfers), ns per unit "
          "of compare's \"Work\" (docs/helmholtz/tasks/CH7.6.md). The device's P2P is asynchronous (\"async\"): its "
          "time lands in the next call that syncs (the next level's L2P or M2P) or in the final download.")
    print()
    print(f"| row | ε | level | kind | p | M2L | count | device s | host {host_split} s | device ns/unit "
          f"| host ns/unit | device ÷ host |")
    print("| --- | --- | ---: | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |")
    for line in lines:
        print(line)
    print()
    print(f"The evaluation split at the leaf step: the kinds before it (P2M, M2M, M2L, P2L, L2L), and the rest ({LEAF_STEP}: "
          "the evaluation less those kinds, with the exchanges and, on the device, the charges' upload and the output's "
          "download):")
    print()
    print(f"| row | ε | device evaluation s | host {host_split} evaluation s | device before s | host before s "
          f"| device {LEAF_STEP} s | host {LEAF_STEP} s | device ÷ host |")
    print("| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for line in steps:
        print(line)
    print()
    print(f"Per kind over every case with both (the sum of the level calls' seconds; the leaf step's, the evaluation's "
          "rest):")
    print()
    print(f"| kind | cases | device s | host {host_split} s | device ÷ host |")
    print("| --- | ---: | ---: | ---: | ---: |")
    for kind in groups:
        d, h, n = totals[kind]
        print(f"| {kind} | {n} | {d:.3f} | {h:.3f} | {f(d / h, 2) if h else '–'} |")


# --- selftest ---------------------------------------------------------------------------------------

COMPARE_HEAD = ("# Helmholtz FMM beside FMM3D\n\n| Workload | N | kD | ε | code | threads | p by level | build s | run s "
                "| φ | ∇φ | all φ | all ∇φ | worst box φ / ε, ∇φ / ε | worst box / all (φ / ∇φ) of boxes | checksum "
                "| memory GB |\n| --- | ---: | --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: "
                "| --- | --- | --- | ---: |\n")
ERRORS_HEAD = ("# FMM3D's errors\n\n| Workload | N | kD | eps | run | threads | s | φ | ∇φ | φ ÷ first | ∇φ ÷ first "
               "| tree s | memory GB |\n| --- | ---: | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: "
               "| ---: |\n")


def _ours(eps, build, run, phi, grad, split="2 × 3", levels=""):
    return (COMPARE_HEAD + f"| W1 | 100 | 10 | {eps} | ours (neon) | {split} | 0×2 | {build} | {run} | {phi} | {grad} "
            f"| – | – | – | – | 0 | 0.50 (rank ≤ 0.25) |\n" + levels)


def selftest():
    import contextlib
    import io
    import tempfile

    ch9_1.selftest()
    # n*: ahead at once; after 4 (3 ÷ 1 = 3 is a tie, not ahead); a tie at 2 is not ahead, 3 is; never.
    assert n_star(1.0, 0.5, 2.0) == 1 and n_star(3.0, 0.5, 1.5) == 4 and n_star(1.0, 2.0, 1.5) is None
    assert n_star(2.0, 1.0, 2.0) == 3 and n_star(0.0, 1.0, 2.0) == 1
    calls = {"default": {"1e-3": Call(2.0, 0.1, 1.0, "a")}, "fastker": {"1e-4": Call(1.0, 0.1, 1.0, "a")}}
    # fastker faster but its match 100× off the closer default's: default.
    assert choose({"default": ("1e-3", 0.1, 0.1), "fastker": ("1e-4", 2.0, 2.0)}, calls).build == "default"
    assert choose({"default": ("1e-3", 0.1, 0.1), "fastker": ("1e-4", 0.9, 0.9)}, calls).build == "fastker"
    # A within-5 % match 200× more accurate (d 2.3) whose build's closest is near: eligible, and faster.
    assert choose({"default": ("1e-3", 0.1, 0.1), "fastker": ("1e-4", 2.3, 0.5)}, calls).build == "fastker"
    # The closer build's call missing (failed or not timed): the far build is no match; "no call" at the closer's.
    m = choose({"default": ("3e-3", 0.1, 0.1), "fastker": ("1e-4", 2.0, 2.0)}, calls)
    assert (m.build, m.eps, m.call) == ("default", "3e-3", None), m
    assert choose({}, calls) is None
    with tempfile.TemporaryDirectory() as d:
        d = Path(d)
        matrix = d / "matrix.txt"
        matrix.write_text("1 w1-10 w1@10 complex charges 1e-3,1e-6 node,cross K,L - CH9.1\n"
                          "1 t1-w1-10 w1@10 complex charges 1e-3 t1 K - CH9.1\n"
                          "3 m16-x w1@350/constant complex charges T3 cross K,L - H4 gate M16\n"
                          "2 v8-w1 w1@100 complex charges T3 node,vec8 K,L a2 CH9.1\n")
        # The grid: default at 1e-3 and 1e-5 (closest to ours at 1e-3 and 1e-6), at 3e-3 within 5 % of 1e-3's
        # errors; fastker's 1e-3 50× off ours (beyond the factor 10), its 1e-5 within it.
        (d / "grid-w1-10.md").write_text(
            ERRORS_HEAD
            + "| W1 | 100 | 10 | 1e-3 | default | 4 | 1.0 | 1.0e-4 | 2.0e-4 | 1 | 1 | 0.1 | 1.0 |\n"
            + "| W1 | 100 | 10 | 1e-5 | default | 4 | 2.0 | 1.0e-7 | 2.0e-7 | 1 | 1 | 0.1 | 1.0 |\n"
            + "| W1 | 100 | 10 | 3e-3 | default | 4 | 0.5 | 1.04e-4 | 2.08e-4 | 1 | 1 | 0.1 | 1.0 |\n"
            + "| W1 | 100 | 10 | 1e-3 | fastker | 4 | 0.9 | 5.0e-3 | 9.0e-3 | 1 | 1 | 0.1 | 1.0 |\n"
            + "| W1 | 100 | 10 | 1e-5 | fastker | 4 | 1.2 | 1.1e-7 | 2.1e-7 | 1 | 1 | 0.1 | 1.0 |\n")
        (d / "ours-w1-10-1e-3-2x3-a.md").write_text(_ours("1e-3", "0.500", "0.700", "1.0e-4", "2.0e-4"))
        (d / "ours-w1-10-1e-3-2x3-b.md").write_text(_ours("1e-3", "0.400", "0.600", "1.0e-4", "2.0e-4"))
        (d / "ours-w1-10-1e-6-2x3-a.md").write_text(_ours("1e-6", "0.500", "0.900", "1.0e-7", "2.0e-7"))
        (d / "ours-w1-10-1e-6-2x3-b.md").write_text(_ours("1e-6", "0.600", "1.000", "1.0e-7", "2.0e-7"))
        (d / "time-w1-10.md").write_text(
            ERRORS_HEAD
            + "| W1 | 100 | 10 | 1e-3 | default-a | 4 | 1.10 | 1e-4 | 2e-4 | 1 | 1 | 0.2 | 1.5 |\n"
            + "| W1 | 100 | 10 | 1e-3 | default-b | 4 | 1.00 | 1e-4 | 2e-4 | 1 | 1 | 0.2 | 1.5 |\n"
            + "| W1 | 100 | 10 | 3e-3 | default-a | 4 | 0.80 | 1e-4 | 2e-4 | 1 | 1 | 0.2 | 1.5 |\n"
            + "| W1 | 100 | 10 | 1e-5 | default-a | 4 | 1.50 | 1e-7 | 2e-7 | 1 | 1 | 0.3 | 1.5 |\n"
            + "| W1 | 100 | 10 | 1e-5 | fastker-a | 4 | failed (no output) | – | – | – | – | – | 9.0 |\n")
        opts = {"--matrix": str(matrix), "--machine": "K"}
        found = cases(d, opts)
        assert [(c.row.id, c.eps) for c in found] == [("w1-10", "1e-3"), ("w1-10", "1e-6")], found
        a, b = found
        assert (a.ours.launch, a.ours.total) == ("b", 1.0)  # b's 0.4 + 0.6 below a's 1.2
        # 1e-3: closest default at 1e-3 (fastker's closest 1e-3 is 50× off: d 1.7 > 0 + 1), call b's 1.00;
        # within 5 %: default 3e-3 (errors ≤ 1.05 × the closest's) at 0.80.
        assert a.rules["closest"].build == "default" and a.rules["closest"].call.s == 1.0
        assert a.rules["within"].build == "default" and a.rules["within"].eps == "3e-3"
        assert abs(a.ratio("closest") - 1.0) < 1e-12 and abs(a.ratio("within") - 1.25) < 1e-12
        assert a.flagged(1.1) == ["within"]
        # 1e-6: fastker failed at 1e-5, so default's 1.50; ours 1.4: 0.93, not flagged; n* ⌈0.5 / 0.6⌉ = 1.
        assert b.rules["closest"].build == "default" and abs(b.ratio("closest") - 1.4 / 1.5) < 1e-12
        assert b.flagged(1.1) == [] and match_cells(b, "closest")[3] == "1"
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            cmd_flagged([str(d), "--matrix", str(matrix), "--machine", "K"])
        assert out.getvalue() == "w1-10 node default 3e-3 1e-3 2x3 ours(neon)\n", out.getvalue()
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            cmd_compare([str(d), "--matrix", str(matrix), "--machine", "K"])
        table = {r["ε"]: r for r in common.find_table(common.tables_text(out.getvalue()), first="row").rows}
        assert table["1e-3"]["ours s"] == "1.000" and table["1e-3"]["flag"] == "**within**", table["1e-3"]
        assert table["1e-3"]["closest: build, eps (factor), call s, tree s"] == "default, 1e-3 (1.0), 1.000, 0.200"
        assert table["1e-6"]["n*"] == "1" and table["1e-6"]["flag"] == ""
        assert "- node, ours (neon): 2 runs;" in out.getvalue() and "flagged 1: w1-10 1e-3" in out.getvalue()
        assert "ours GB (growth, ranks summed)" in out.getvalue() and "FMM3D GB (peak)" in out.getvalue()
        # One run at several ε (CH9.1c2, B40): the same checksum and matches count once, at the largest ε; a match
        # that differs keeps both.
        x = a._replace(ours=a.ours._replace(checksum="c1"))
        y = x._replace(eps="1e-6")
        z = a._replace(ours=a.ours._replace(checksum=""))  # no checksum: never one run
        assert same_runs([y, x]) == {0: "1e-3"} and same_runs([x, y]) == {1: "1e-3"}
        assert same_runs([x, y._replace(rules=b.rules)]) == {} and same_runs([z, z._replace(eps="1e-6")]) == {}
        # The seconds: µs below 0.1 s, ms above; a ratio's decimals as asked.
        assert (f(0.0071234), f(0.5), f(1.2345, 2), f(None)) == ("0.007123", "0.500", "1.23", "–")
        # FMM3D's seconds from the launch's log (the last line of the token, a value as the next word), else the
        # table's; another token's line or a line without seconds is not read.
        (d / "time").mkdir()
        (d / "time" / "w1-10-default-b.log").write_text(
            "helmholtz: token=1e-3 threads=4 repeat=1 seconds=  2.0E+00 out=x tree_s=  1.0E-01\n"
            "helmholtz: token=1e-3 threads=4 repeat=1 seconds=  9.87654321E-01 out=x tree_s=  1.5D-01\n"
            "helmholtz: token=1e-30 threads=4 repeat=1 seconds=  1.0E-03 out=x\n"
            "helmholtz: token=3e-3 threads=4 repeat=1 out=x\n")
        logged = fmm3d_calls(d / "time-w1-10.md")
        assert logged["default"]["1e-3"].s == 0.987654321 and logged["default"]["1e-3"].tree == 0.15, logged
        assert logged["default"]["3e-3"].s == 0.80 and logged["default"]["1e-5"].s == 1.50, logged
        assert log_seconds(d / "time" / "w1-10-default-b.log", "1e-30") == (1.0e-3, None)
        (d / "time" / "w1-10-default-b.log").unlink()
        (d / "time").rmdir()
        # A case whose only match within the factor 10 was never timed: "no call", no ratio, no flag.
        nc = a._replace(rules={"closest": Match("default", "1e-4", 0.2, None), "within": None})
        assert match_cells(nc, "closest") == ["default, 1e-4 (1.6), no call", "–", "–", "–"] and nc.flagged(0) == []
        # The rows not run: w1-10 lacks cross; t1 not chosen on K; m16 beyond; v8 needs CH9.1a2. runs.log's failed
        # launches go to their own row only: t1-w1-10's and another w1-10…'s are not w1-10's; its grid's is.
        (d / "runs.log").write_text("cross-w1-10: exit 1, 3 s, others -% before\nours-w1-10-1e-3-2x3-a: exit 0, 1 s,\n"
                                    "t1-t1-w1-10-default-a-1e-3: exit 1, 1 s,\nours-yk-w1-10-1e-3-2x3-a: exit 2, 1 s,\n"
                                    "w1-10-grid-default-1e-9: exit 137, 9 s,\nerrors grid-w1-100.md: exit 1\n")
        ids = [r.id for r in ch9_1.read_matrix(matrix)] + ["yk-w1-10", "w1-100"]
        st = row_status(ch9_1.read_matrix(matrix)[0], d, True, ids)
        assert st == ("partly run", "missing cross-w1-10.md; failed: cross-w1-10, w1-10-grid-default-1e-9"), st
        assert failed_launches(d, "t1-w1-10", ids) == ["t1-t1-w1-10-default-a-1e-3"]
        assert failed_launches(d, "w1-100", ids) == ["grid-w1-100"]
        assert launch_row("levels-lv-w1-100-timed-1e-3", ["w1-100", "lv-w1-100"]) == "lv-w1-100"
        assert launch_row("dry-w1-100-boxes-1e-3", ["w1-10", "w1-100"]) == "w1-100"
        assert row_status(ch9_1.read_matrix(matrix)[3], d, True) == ("not run", "CH9.1d, after CH9.1a2")
        assert row_status(ch9_1.read_matrix(matrix)[2], d, False)[1].startswith("CH9.1d (beyond")
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            cmd_notrun([f"K={d}", "--rows", "K=^w1-10$", "--matrix", str(matrix)])
        assert "| 1 | t1-w1-10 |" in out.getvalue() and "- K: not run 3, partly run 1" in out.getvalue(), out.getvalue()
        # A time table whose every call failed is no output: the row is not "run".
        (d / "cross-w1-10.md").write_text(_ours("1e-3", "0.5", "0.7", "1e-4", "2e-4"))
        assert row_status(ch9_1.read_matrix(matrix)[0], d, True, ids)[0] == "run"
        saved = (d / "time-w1-10.md").read_text()
        (d / "time-w1-10.md").write_text(ERRORS_HEAD + "| W1 | 100 | 10 | 1e-3 | default-a | – | failed (no output) "
                                         "| – | – | – | – | – | 9.0 |\n")
        assert row_status(ch9_1.read_matrix(matrix)[0], d, True, ids)[:1] == ("partly run",)
        (d / "time-w1-10.md").write_text(saved)
        # accuracy: the crosscheck's cells per row, ε and code.
        (d / "cross-w1-10.md").write_text(
            COMPARE_HEAD
            + "| W1 | 100 | 10 | 1e-3 | ours (neon) | 2 × 3 | 0×2 | 0.1 | 0.1 | 5.42e-5 | 9.06e-5 | 5.72e-5 | 8.26e-5 "
              "| 2.95 / 3.87 | 0.1 / 0.2 | 0 | – |\n"
            + "| W1 | 100 | 10 | 1e-3 | FMM3D default | 4 | eps = 1e-3 | – | 1.9 | 1.23e-3 | 1.20e-3 | 1.26e-3 "
              "| 1.20e-3 | 6.73 / 5.60 | – | – | 5.3 |\n")
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            cmd_accuracy([str(d)])
        acc = common.find_table(common.tables_text(out.getvalue()), first="row").rows
        assert [(r["code"], r["φ"], r["all ∇φ"], r["worst box φ / ε, ∇φ / ε"]) for r in acc] == [
            ("ours (neon)", "5.42e-05", "8.26e-5", "2.95 / 3.87"), ("FMM3D default", "1.23e-03", "1.20e-3", "6.73 / 5.60")]

        # The trace: ours' Levels (levels 2 and 3) beside a timed log (FMM3D levels 2, 3 and 4).
        levels = ("\n## Levels\n\n| ε | level | abs(k) w | p | V pairs | M2L | P2M | M2M | M2L s | L2L | L2P | P2P | P2L "
                  "| M2P |\n| --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: "
                  "| ---: |\n"
                  "| 1e-3 | 2 | 25.00 | 28 | 10 | waves | 0.0 | 0.1 | 0.30 | 0.1 | 0.0 | 0.0 | 0.0 | 0.0 |\n"
                  "| 1e-3 | 3 | 12.50 | 16 | 10 | waves | 0.1 | 0.0 | 0.25 | 0.0 | 0.2 | 0.5 | 0.05 | 0.05 |\n")
        (d / "trace-w1-10-node-1e-3.md").write_text(_ours("1e-3", "0.500", "1.600", "1.0e-4", "2.0e-4",
                                                          levels=levels))
        (d / "levels").mkdir()
        lv = (" hfmm3d-level: ilev= {} zkre= {} zkim= 0.0 nterms= 20 mode= 1 nlams= 1 nwaves= 1 nboxes= 8 setup= 0.05 "
              "list4= 0.0 m2e= 0.05 gather= 0.1 pw_ts= 1.0 list3_ts= 0.0 ps= 0.0 ps_list3= 0.0 hf_list4= 0.0\n")
        (d / "levels" / "trace-w1-10-node-timed.log").write_text(
            "# 2026-12-14 job none\nhelmholtz: problem n=100\n"
            " hfmm3d-steps: pwlevel= -2 t1= 0.1 t2= 0.1 t3= 0.6 t4= 0.1 t5= 0.1 t6= 0.3\n"
            + lv.format(2, 24.99) + lv.format(3, 12.5) + lv.format(4, 6.25)
            + "helmholtz: token=3e-3 threads=4 repeat=1 seconds= 1.5\n")
        (d / "trace.txt").write_text("w1-10 node default 3e-3 1e-3 2x3 ours(neon)\n# a comment\nw1-10 node x\n")
        assert read_trace_list(d) == [["w1-10", "node", "default", "3e-3", "1e-3", "2x3"]]
        timed = common.fmm3d_timed(d / "levels" / "trace-w1-10-node-timed.log")["3e-3"]
        t = trace_case(d / "trace-w1-10-node-1e-3.md", "1e-3", timed)
        stages = {n: (x, y) for n, x, y in t.stages}
        assert stages["P2P"] == (0.3, 0.5) and abs(stages[STAGES[2][0]][1] - 0.65) < 1e-12
        assert abs(stages["FMM3D's tree and lists (the call less its steps); our build"][0] - 0.2) < 1e-12
        # Ours by kind (1.65) above the evaluation (1.6): no rest; the largest excess our build 0.5 over FMM3D's 0.2.
        assert abs(stages["the rest of the evaluation (ours: exchanges, waits)"][1]) < 1e-12
        assert t.worst_stage[0] == "FMM3D's tree and lists (the call less its steps); our build" and abs(t.worst_stage[1] - 0.3) < 1e-12
        # Levels: FMM3D 2 → our 2, 3 → 3, 4 unmatched; level 3's excess 0.35 − (0.15 + 0.05), level 2's 0.1.
        by = {(lv.level if lv else None): (theirs, ex) for lv, theirs, _, _, ex in t.levels}
        assert [int(x["ilev"]) for x in by[2][0]] == [2] and [int(x["ilev"]) for x in by[None][0]] == [4]
        assert abs(by[3][1] - 0.15) < 1e-12 and abs(by[2][1] - 0.1) < 1e-12 and abs(by[None][1] + 0.2) < 1e-12
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            cmd_trace([str(d)])
        assert excess_line(t) == ("Largest excess: stage FMM3D's tree and lists (the call less its steps); our build (+0.300 s); "
                                  "level 3 (+0.1500 s)."), excess_line(t)
        below = t._replace(worst_stage=("P2P", -0.1), worst_level=(3, 0.0))
        assert excess_line(below) == ("Largest excess: no stage (ours at or below FMM3D on each); no level (ours at "
                                      "or below FMM3D on each).")
        assert "Largest excess" in out.getvalue() and "| P2P | 0.3000 | 0.5000 | 0.2000 |" in out.getvalue()
        # Yukawa: k = i κ, FMM3D's zkre 0 and zkim κ w; ours abs(k) w = κ w: matched by the modulus.
        yk = [common.CompareLevel("1e-3", 2, 2.5, 10, 1, "RCR", {}), common.CompareLevel("1e-3", 3, 1.25, 8, 1, "RCR", {})]
        lv = dict(timed.levels[0], zkre=0.0, zkim=1.25)
        assert list(match_levels(yk, [lv])) == [3]
    # splits: four splits on one row at two ε; 4x10 best at 1e-3 on build + evaluation (the evaluation's best 40x1),
    # 2x20 at 1e-6; the means put 4x10 first and 2x20 within 3 %.
    with tempfile.TemporaryDirectory() as d:
        d = Path(d)
        rows = {("1e-3", "40x1"): (0.60, 0.40), ("1e-3", "4x10"): (0.30, 0.50), ("1e-3", "2x20"): (0.35, 0.50),
                ("1e-3", "1x40"): (0.50, 0.70), ("1e-6", "40x1"): (0.80, 1.00), ("1e-6", "4x10"): (0.50, 0.90),
                ("1e-6", "2x20"): (0.40, 0.95), ("1e-6", "1x40"): (0.60, 1.40)}
        for (eps, split), (build, run) in rows.items():
            (d / f"ours-w1-10-{eps}-{split}-a.md").write_text(_ours(eps, f"{build:.3f}", f"{run:.3f}", "1e-4", "2e-4"))
            # Launch b slower in total, its evaluation faster on 40x1 at 1e-3: the minimum per measure.
            b_run = run - 0.05 if (eps, split) == ("1e-3", "40x1") else run + 0.1
            (d / f"ours-w1-10-{eps}-{split}-b.md").write_text(
                _ours(eps, f"{build + 0.2:.3f}", f"{b_run:.3f}", "1e-4", "2e-4"))
        (d / "ours-w1-10-1e-3-1x1-a.md").write_text(_ours("1e-3", "9.000", "9.000", "1e-4", "2e-4"))
        # compare's choice and splits' agree on a tie: 2x20 and 1x40 equal at 1e-3 in a separate row, 2x20 (more ranks).
        (d / "ours-w2-10-1e-3-1x40-a.md").write_text(_ours("1e-3", "0.300", "0.300", "1e-4", "2e-4"))
        (d / "ours-w2-10-1e-3-2x20-a.md").write_text(_ours("1e-3", "0.300", "0.300", "1e-4", "2e-4"))
        assert ours_best(d, "w2-10")[("ours (neon)", "1e-3", "node")].split == "2x20"
        for path in d.glob("ours-w2-10-*"):
            path.unlink()
        t = split_times(d)
        assert len(t) == 8 and abs(t[("w1-10", "ours (neon)", "1e-3", "40x1")].run - 0.35) < 1e-12
        assert abs(t[("w1-10", "ours (neon)", "1e-3", "4x10")].total - 0.80) < 1e-12
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            cmd_splits([str(d)])
        text = out.getvalue()
        assert "| w1-10 | ours (neon) | 1e-3 | 1.000 (1.25) | 0.800 (1.00) | 0.850 (1.06) | 1.200 (1.50) " in text, text
        # 4x10: 1.00 and 1.40 ÷ 1.35 → gmean √(1.037) ≈ 1.018; 2x20: 1.0625 and 1.00 → 1.031: within 3 % of 1.018.
        assert "- The node's best split: 4x10; within 3% of it (a tie): 2x20" in text, text
        assert "- 40x1: build + evaluation" in text and "best on 1" in text
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            cmd_splits([str(d), "--tie", "0.01"])
        assert "- The node's best split: 4x10; none within 1% of it" in out.getvalue()
        # nodes: two nodes at 40x1 per node (80x1) 0.55 s, 4x10 (8x10) 0.45 s, both evaluations 0.25 s; one node's
        # best 0.80 (4x10), its smallest evaluation 0.35: efficiency 0.80 ÷ (2 · 0.45) and 0.35 ÷ (2 · 0.25).
        two = d / "n2"
        two.mkdir()
        (two / "ours-w1-10-1e-3-80x1-a.md").write_text(_ours("1e-3", "0.300", "0.250", "1e-4", "2e-4"))
        (two / "ours-w1-10-1e-3-8x10-a.md").write_text(_ours("1e-3", "0.200", "0.250", "1e-4", "2e-4"))
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            cmd_nodes([f"1={d}", f"2={two}"])
        text = out.getvalue()
        assert "| w1-10 | ours (neon) | 1e-3 | 1 | 4x10 | 0.800 | 1.00 | 40x1 | 0.350 | 1.00 |" in text, text
        # 80x1 and 8x10 tie on the evaluation (0.25): the split with more ranks.
        assert "| w1-10 | ours (neon) | 1e-3 | 2 | 8x10 | 0.450 | 0.89 | 80x1 | 0.250 | 0.70 |" in text, text
        assert "| w1-10 | ours (neon) | 1e-6 |" not in text  # one node only: not a multi-node case
        # A node count without the case shows "–"; a multi-node case without one node's has no efficiency.
        four = d / "n4"
        four.mkdir()
        (four / "ours-w1-30-1e-3-160x1-a.md").write_text(_ours("1e-3", "0.100", "0.100", "1e-4", "2e-4"))
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            cmd_nodes([f"1={d}", f"2={two}", f"4={four}"])
        text = out.getvalue()
        assert "| w1-10 | ours (neon) | 1e-3 | 4 | – | – | – | – | – | – |" in text, text
        assert "| w1-30 | ours (neon) | 1e-3 | 1 | – |" in text and "| w1-30 | ours (neon) | 1e-3 | 2 | – |" in text
        assert "| w1-30 | ours (neon) | 1e-3 | 4 | 160x1 | 0.200 | – | 160x1 | 0.100 | – |" in text, text
    selftest_ch9_1d()
    selftest_device()
    print("ch9-1c-tables.py selftest: ok")


def selftest_ch9_1d():
    """CH9.1d's commands: potentials only in `compare`, `levels` (G9), `memory`, `laplace`, the rows' outputs."""
    import contextlib
    import io
    import tempfile

    with tempfile.TemporaryDirectory() as d:
        d = Path(d)
        matrix = d / "matrix.txt"
        matrix.write_text("1 w1-10 w1@10 complex charges 1e-7 node K,L - CH9.1\n"
                          "1 lv-w1-10 w1@10 complex charges 1e-7 levels K,L - CH9.1\n"
                          "1 mem-w1-10 w1@10 complex charges 1e-7 memory K,L - CH9.1\n"
                          "2 pot-w1-10 w1@10 complex charges 1e-7 node,pot K,L - CH9.1\n"
                          "3 b15-x laplace:sphere:1000/constant real charges p8 laplace K,L - B15\n")
        rows = ch9_1.read_matrix(matrix)
        opts = {"--matrix": str(matrix), "--machine": "K"}
        # The grid: default's 1e-7 closest to ours' errors; potentials only on their own grid (∇φ "–").
        (d / "grid-w1-10.md").write_text(
            ERRORS_HEAD + "| W1 | 100 | 10 | 1e-7 | default | 4 | 1.0 | 1.0e-7 | 2.0e-7 | 1 | 1 | 0.1 | 1.0 |\n"
            + "| W1 | 100 | 10 | 1e-9 | default | 4 | 2.0 | 1.0e-9 | 2.0e-9 | 1 | 1 | 0.1 | 1.0 |\n")
        (d / "grid-pot-w1-10.md").write_text(
            ERRORS_HEAD + "| W1 | 100 | 10 | 1e-7 | default | 4 | 0.6 | 1.1e-7 | – | 1 | 1 | 0.1 | 1.0 |\n")
        levels = ("\n## Levels\n\n| ε | level | abs(k) w | p | V pairs | M2L | P2M | M2M | M2L s | L2L | L2P | P2P | P2L "
                  "| M2P |\n| --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: "
                  "| ---: |\n"
                  "| 1e-7 | 2 | 25.00 | 28 | 10 | waves | 0.0 | 0.1 | 0.30 | 0.1 | 0.0 | 0.0 | 0.0 | 0.0 |\n")
        (d / "ours-w1-10-1e-7-4x10-a.md").write_text(_ours("1e-7", "0.500", "0.700", "1.0e-7", "2.0e-7", levels=levels))
        (d / "ours-pot-w1-10-1e-7-4x10-a.md").write_text(_ours("1e-7", "0.400", "0.300", "1.0e-7", "–"))
        (d / "time-w1-10.md").write_text(
            ERRORS_HEAD + "| W1 | 100 | 10 | 1e-7 | default-a | 4 | 1.50 | 1e-7 | 2e-7 | 1 | 1 | 0.2 | 2.5 |\n")
        (d / "time-pot-w1-10.md").write_text(
            ERRORS_HEAD + "| W1 | 100 | 10 | 1e-7 | default-a | 4 | 1.00 | 1.1e-7 | – | 1 | 1 | 0.2 | 2.0 |\n")
        # Potentials only: a case, matched on φ alone; the node row's case unchanged.
        found = {c.row.id: c for c in cases(d, opts)}
        assert set(found) == {"w1-10", "pot-w1-10"}, found
        assert found["pot-w1-10"].rules["closest"].eps == "1e-7"
        assert abs(found["pot-w1-10"].ratio("closest") - 0.7) < 1e-12
        # levels: the timed build's log at the closest eps; ours' level 2 (0.30 s) against FMM3D's (0.1 + 0.05 setup).
        (d / "levels").mkdir()
        lv = (" hfmm3d-level: ilev= 2 zkre= 25.0 zkim= 0.0 nterms= 20 mode= 1 nlams= 1 nwaves= 1 nboxes= 8 setup= 0.05 "
              "list4= 0.0 m2e= 0.05 gather= 0.05 pw_ts= 1.0 list3_ts= 0.0 ps= 0.0 ps_list3= 0.0 hf_list4= 0.0\n")
        (d / "levels" / "lv-w1-10-timed.log").write_text(
            "helmholtz: problem n=100\n hfmm3d-steps: pwlevel= -2 t1= 0.1 t2= 0.1 t3= 0.2 t4= 0.1 t5= 0.1 t6= 0.3\n"
            + lv + "helmholtz: token=1e-7 threads=4 repeat=1 seconds= 1.2\n")
        opts["--eps"] = "1e-7"
        found = level_cases(d, opts)
        assert [(r.id, e, b, eps, why) for r, e, b, eps, _, _, why in found] == [
            ("lv-w1-10", "1e-7", "default", "1e-7", None),
            ("lv-w1-10", "1e-7", "fastker", None, "no grid of fastker")], found
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            cmd_levels([str(d), "--matrix", str(matrix), "--machine", "K", "--eps", "1e-7"])
        text = out.getvalue()
        assert "| lv-w1-10 | 1e-7 | default | 1e-7 | 4x10 | 0.3000 | 0.1500 | 2.00 |" in text, text
        assert "Not traced: no grid of fastker." in text
        # memory: ours' Pss beside FMM3D's peak at the closest match of the problem's node row.
        (d / "mem-mem-w1-10-1e-7-4x10.md").write_text(
            "# x\n\n## Node memory\n\nOurs.\n\n| ε | nodes | ranks | samples | Pss before GB | Pss peak GB | Pss end GB "
            "| peak growth GB | end growth GB | Σ VmHWM GB | used peak growth GB | used end growth GB | shared |\n"
            "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |\n"
            "| 1e-7 | 1 | 4 | 100 | 0.372 | 3.061 | 3.061 | 2.690 | 2.690 | 3.412 | 2.760 | 2.760 | – |\n")
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            cmd_memory([str(d), "--matrix", str(matrix), "--machine", "K"])
        assert "| mem-w1-10 | 1e-7 | 4x10 | 3.061 | 2.690 | 3.412 | default, 1e-7 | 2.50 |" in out.getvalue(), \
            out.getvalue()
        # laplace: matched.txt, ours' three summaries, FMM3D's node, vec and one-thread files.
        lo, lf = d / "laplace-b15-x", d / "laplace-b15-x-fmm3d"
        lo.mkdir()
        lf.mkdir()
        (lf / "matched.txt").write_text(
            "matched: variant=default dist=sphere n=1000 p=8 ours_phi_l2=4.5e-7 ours_grad_l2=1.3e-6 ours_split=4x10 "
            "eps=2e-3 fmm3d_phi_l2=3.8e-6 fmm3d_grad_l2=9.6e-6 nterms=11 ndiv=100\n")
        stem = "t9-fmm3d-sphere-n1000-constant-f64-p8-auto"  # the density in the name (not random)
        (lo / f"{stem}-N1-4x10.txt").write_text(
            "Errors against the direct sum (8 charge vectors, 1000 sampled targets, root mean squares): φ L2 4.465e-7, "
            "max 1e-6; ∇φ L2 1.348e-6, max 3e-6. The direct sum: …\nsummary: p=8 wall_ms=150.0 build_ms=750.0\n")
        lb = d / "laplace-b15-x-batched"
        lb.mkdir()
        (lb / "t9-fmm3d-sphere-n1000-constant-f64-p8-batched-N1-4x10.txt").write_text(
            "Errors against the direct sum (8 charge vectors, 1000 sampled targets, root mean squares): φ L2 4.704e-7, "
            "max 1e-6; ∇φ L2 1.349e-6, max 3e-6.\n")
        (lb / "t9-fmm3d-sphere-n1000-constant-f64-p8-batched-N1-4x10-rhs8.txt").write_text("no errors\n")
        (lo / f"{stem}-N1-4x10-rhs8.txt").write_text("summary: p=8 wall_ms=900.0 rhs=8 build_ms=700.0\n")
        (lo / f"{stem}-r1x1.txt").write_text("summary: p=8 wall_ms=3000.0 build_ms=2000.0\n")
        (lf / "time-default-sphere-n1000-t40.txt").write_text(
            "fmm3d: eps=2e-3 n=1000 threads=40 tree_s=.2 calls=8 call_min_s=.8 call_median_s=.9\n")
        (lf / "time-default-sphere-n1000-t40-vec-eps2e-3.txt").write_text(
            "fmm3d: eps=2e-3 n=1000 threads=40 tree_s=.2 calls=0 vec_nd=8 vec_s=1.8\n")
        (lf / "time-default-sphere-n1000-t1.txt").write_text(
            "fmm3d: eps=2e-3 n=1000 threads=1 tree_s=.4 calls=3 call_min_s=10.0 vec_s=29.0\n")
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            cmd_laplace([str(d)])
        # (0.75 + 0.15) ÷ 0.8; 0.15 ÷ 0.6; 0.9 ÷ 1.8; (2 + 3) ÷ 10.
        assert ("| b15-x | 8 | default | 4.5e-7, 1.3e-6 | 2e-3: 3.8e-6, 9.6e-6 | 0.750 | 0.150 | 0.800 | 0.200 | 1.12 "
                "| 0.25 | 0.50 | 0.50 |") in out.getvalue(), out.getvalue()
        # B15: the default's errors beside Batched's, one line per p and split (rhs8 has no errors).
        assert ("| b15-x | 8 | 4x10 | 4.465e-07, 1.348e-06 | 4.704e-07, 1.349e-06 | 0.95, 1.00 |"
                in out.getvalue()), out.getvalue()
        # The rows' outputs: memory and laplace are run; vec8 and pot add none of their own.
        # fft: the product and rustfft forms, the smaller launch of each; errors within 1 %.
        (d / "fft-fft-x-1e-6-4x10-product-a.md").write_text(_ours("1e-6", "1.000", "2.000", "1.00e-7", "2.00e-7"))
        (d / "fft-fft-x-1e-6-4x10-product-b.md").write_text(_ours("1e-6", "1.000", "3.000", "1.00e-7", "2.00e-7"))
        (d / "fft-fft-x-1e-6-4x10-rustfft-a.md").write_text(_ours("1e-6", "1.000", "1.000", "1.005e-7", "2.00e-7"))
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            cmd_fft([str(d)])
        assert "| fft-x | 1e-6 | 4x10 | 3.000, 2.000 | 2.000, 1.000 | 0.67, 0.50 | yes |" in out.getvalue(), out.getvalue()
        # boxes: the defaults' run of a box study beside the crosscheck of the same row and ε.
        bx = d / "bx"
        bx.mkdir()
        (bx / "boxes-w1-10-1e-7.md").write_text(
            "Reference: the direct sum at 100 of 100 targets (every point), 0.1 s.\n\n"
            "| run | p by level | leaves | §9.1 φ, ∇φ | all φ, ∇φ | worst box / ε | worst / ℓ2 | boxes > ε φ, ∇φ "
            "| build, evaluate s |\n| --- | --- | ---: | --- | --- | --- | --- | --- | --- |\n"
            "| ε = 1e-7, defaults | 0×2, 9 | 8 | 1.0e-8, 2.0e-8 | 1.5e-8, 2.5e-8 | 3.00, 4.00 | 2, 2 | 0, 1 of 8 "
            "| 0.10, 0.20 |\n")
        (d / "cross-w1-10.md").write_text(_ours("1e-7", "0.5", "0.7", "1.1e-8", "2.1e-8").replace(
            "| – | – | – | – | 0 |", "| 1.2e-8 | 2.2e-8 | 3.10 / 4.10 | – | 0 |"))
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            cmd_boxes([str(bx), "--cross-dir", str(d)])
        assert ("| w1-10 | 1e-7 | 1.00e-08, 2.00e-08 | 1.50e-08, 2.50e-08 | 3.00, 4.00 | 1.10e-08, 2.10e-08 "
                "| 1.2e-8, 2.2e-8 | 3.10, 4.10 |") in out.getvalue(), out.getvalue()
        assert "every point" in out.getvalue()
        # b16: the worst box and the level with the largest part of the error.
        (bx / "boxes-b16-w1-500-1e-6.md").write_text(
            (bx / "boxes-w1-10-1e-7.md").read_text().replace("ε = 1e-7", "ε = 1e-6")
            + "\n| level | p | M2L | raised to | V pairs | share φ | share ∇φ |\n| ---: | ---: | --- | ---: | ---: | ---: | ---: |\n"
              "| 2 | 129 | diagonal 34/34 | 138 | 2504 | 0.399 | 0.190 |\n| 6 | 17 | RCR | 30 | 582702 | 0.165 | 0.524 |\n"
              "| rest | | | | | 0.002 | 0.002 |\n")
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            cmd_b16([str(bx)])
        assert ("| b16-w1-500 | 1e-6 | 3.00, 4.00 | 2 (0.399, diagonal 34/34) | 6 (0.524, RCR) |"
                in out.getvalue()), out.getvalue()
        # mem-w1-10's output is `mem-<id>-…` (`ch9-1-runs.sh`'s `memory`): mem-mem-w1-10-1e-7-4x10.md.
        assert row_status(rows[2], d, True) == ("run", "")
        assert row_status(rows[4], d, True) == ("run", ""), row_status(rows[4], d, True)
        assert expected_outputs(rows[3]) == ["ours-pot-w1-10-1e-*-*-a.md", "time-pot-w1-10.md"]
        (lf / "matched.txt").write_text("")
        assert row_status(rows[4], d, True)[0] == "partly run"


def _device_output(eps, code, build, run, phi, grad, first, seconds, counts, device=None):
    """A `compare` output of CH7.6's form: the main row, Build, Levels and Work (one level, 2), Device where given."""
    text = (COMPARE_HEAD + f"| W1 | 100 | 10 | {eps} | {code} | 1 × 6 | 0×2, 9 | {build} | {run} | {phi} | {grad} "
            f"| – | – | – | – | 0 | – |\n\n## Build\n\nOurs.\n\n| ε | build | evaluation | first evaluation |\n"
            f"| --- | ---: | ---: | ---: |\n| {eps} | {build} | {run} | {first} |\n\n## Levels\n\nOurs.\n\n"
            "| ε | level | abs(k) w | p | V pairs | M2L | P2M | M2M | M2L s | L2L | L2P | P2P | P2L | M2P |\n"
            "| --- | ---: | ---: | ---: | ---: | --- |" + " ---: |" * 8 + "\n"
            f"| {eps} | 2 | 2.50 | 9 | 40 | waves | " + " | ".join(f"{x:.4f}" for x in seconds) + " |\n\n"
            "## Work\n\nOurs.\n\n| ε | level | P2M | M2M | M2L | L2L | L2P | P2P | P2L | M2P |\n"
            "| --- | ---: |" + " ---: |" * 8 + "\n"
            f"| {eps} | 2 | " + " | ".join(str(c) for c in counts) + " |\n")
    if device:
        text += ("\n## Device\n\nThe device.\n\n| ε | on the device | evaluation upload bytes | evaluation download bytes "
                 "| evaluation uploads | evaluation downloads | evaluation launches | evaluation syncs | diagonal launches "
                 "| diagonal host pairs | matrix launches | plane-wave launches |\n| --- | --- |" + " ---: |" * 10 + "\n"
                 f"| {eps} | {device} | 5.0 | 2.5 | 7 | 4 | 12 | 4 | 0 | 0 | 0 | 8 |\n")
    return text


def selftest_device():
    """`device` and `kinds` (Helmholtz CH7.6) on hand-made outputs."""
    import contextlib
    import io
    import tempfile

    with tempfile.TemporaryDirectory() as d:
        d = Path(d)
        matrix = d / "matrix.txt"
        matrix.write_text("1 w1-10 w1@10 complex charges 1e-3,1e-6 node L - CH9.1\n")
        (d / "grid-w1-10.md").write_text(
            ERRORS_HEAD
            + "| W1 | 100 | 10 | 1e-3 | default | 4 | 1.0 | 1.0e-4 | 2.0e-4 | 1 | 1 | 0.1 | 1.0 |\n"
            + "| W1 | 100 | 10 | 1e-5 | default | 4 | 2.0 | 1.0e-7 | 2.0e-7 | 1 | 1 | 0.1 | 1.0 |\n"
            + "| W1 | 100 | 10 | 1e-4 | default | 4 | 1.5 | 1.0e-6 | 2.0e-6 | 1 | 1 | 0.1 | 1.0 |\n")
        (d / "time-w1-10.md").write_text(
            ERRORS_HEAD
            + "| W1 | 100 | 10 | 1e-3 | default-a | 4 | 1.00 | 1e-4 | 2e-4 | 1 | 1 | 0.2 | 1.5 |\n"
            + "| W1 | 100 | 10 | 1e-5 | default-a | 4 | 2.00 | 1e-7 | 2e-7 | 1 | 1 | 0.5 | 1.5 |\n")
        # Levels' seconds in its own order (P2M, M2M, M2L, L2L, L2P, P2P, P2L, M2P); Work's counts in `KINDS` order
        # (P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P) under the campaign binary's header in Levels' order.
        sec = [0.01, 0.0, 0.04, 0.0, 0.02, 0.10, 0.0, 0.0]
        counts = [100, 0, 40, 0, 0, 100, 0, 5000]
        # The host: 2 × 3 (best split) and 1 × 6 at both ε; the device at 1 × 6.
        for e, (phi, grad) in {"1e-3": ("1.0e-4", "2.0e-4"), "1e-6": ("1.0e-7", "2.0e-7")}.items():
            (d / f"ours-w1-10-{e}-2x3-a.md").write_text(_ours(e, "0.400", "0.600", phi, grad))
            (d / f"ours-w1-10-{e}-1x6-a.md").write_text(
                _device_output(e, "ours (neon)", "0.500", "0.800", phi, grad, "0.900", sec, counts))
        # 1e-3: launch b the faster (0.2 + 0.3), errors 1.005× the host's: valid, at the host's match (default 1e-3,
        # call 1.00): 0.50; ÷ host best 0.5; ÷ 1 × 6 0.5 / 1.3.
        dev_sec = [0.002, 0.0, 0.01, 0.0, 0.004, 0.02, 0.0, 0.0]
        (d / "dev-w1-10-1e-3-1x6-a.md").write_text(_device_output(
            "1e-3", "ours cuda (neon)", "0.300", "0.300", "1.005e-4", "2.0e-4", "5.0", dev_sec, counts, "P2M, M2L"))
        (d / "dev-w1-10-1e-3-1x6-b.md").write_text(_device_output(
            "1e-3", "ours cuda (neon)", "0.200", "0.300", "1.005e-4", "2.0e-4", "4.0", dev_sec, counts, "P2M, M2L"))
        # 1e-6: a failed (no row, a panic in its .err); b's errors 10× the host's: its own match, default 1e-4,
        # which has no call.
        (d / "dev-w1-10-1e-6-1x6-a.md").write_text("")
        (d / "dev-w1-10-1e-6-1x6-a.err").write_text(
            "oracle: read\nthread 'main' panicked at src/x.rs:1:2:\nout of memory\n")
        (d / "dev-w1-10-1e-6-1x6-b.md").write_text(_device_output(
            "1e-6", "ours cuda (neon)", "0.200", "0.300", "1.0e-6", "2.0e-6", "4.0", dev_sec, counts))
        # 1e-8: every launch failed.
        (d / "dev-w1-10-1e-8-1x6-a.md").write_text("")
        (d / "dev-w1-10-1e-8-1x6-a.err").write_text("FAILED: exit 124 after 7200 s\n")
        assert failed_device(d, "w1-10") == {
            "1e-6": {"1x6-a": "thread 'main' panicked at src/x.rs:1:2: out of memory"},
            "1e-8": {"1x6-a": "FAILED: exit 124 after 7200 s"}}, failed_device(d, "w1-10")
        best = launch_best(d, "w1-10", "dev")
        assert best["1e-3"][0].launch == "b" and best["1e-3"][0].total == 0.5
        assert launch_best(d, "w1-10", "ours", "1x6")["1e-3"][0].total == 1.3
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            cmd_device([str(d), "--matrix", str(matrix), "--machine", "L", "--host-split", "1x6"])
        text = out.getvalue()
        t = {r["ε"]: r for r in common.find_table(common.tables_text(text), first="row").rows}
        r3 = t["1e-3"]
        assert (r3["device s"], r3["first evaluation s"], r3["÷ host errors"]) == ("0.500", "4.000", "1.0050"), r3
        assert (r3["closest: build, eps"], r3["device ÷ FMM3D"], r3["÷ host best"]) == ("default, 1e-3", "0.50", "0.50")
        assert r3["evaluate ÷ (call − tree)"] == "0.37" and r3["÷ host 1x6"] == "0.38", r3
        r6 = t["1e-6"]
        assert r6["÷ host errors"] == "10.0000" and r6["closest: build, eps"] == "default, 1e-4, no call", r6
        assert t["1e-8"]["build s"] == "failed: FAILED: exit 124 after 7200 s", t["1e-8"]
        # The failed row has the header's cells, no more (the rows' dicts would drop extra ones).
        lines = [ln for ln in text.splitlines() if ln.startswith("| row |") or ln.startswith("| w1-10 | w1@10 | 1e-8 |")]
        assert len(common.cells(lines[0])) == len(common.cells(lines[1])), lines
        assert "errors beyond 1.01× the host's (matches on the device's own): 1: w1-10 1e-6" in text, text
        # Both failed launches listed, the one beside a successful b (1e-6) too.
        assert ("- failed launches: 2: w1-10 1e-6 1x6-a (thread 'main' panicked at src/x.rs:1:2: out of memory); "
                "w1-10 1e-8 1x6-a (FAILED: exit 124 after 7200 s)") in text, text
        assert "faster on 2" in text and "- no host case (matches on the device's own errors): 0" in text, text
        assert "| w1-10 | 1e-3 | P2M, M2L | 5.0 | 2.5 | 7 | 4 | 12 | 4 | 0 | 0 | 0 | 8 |" in text, text
        # The summary leads with the evaluation ratios (CH9.1c2, B39): 1e-3's 0.3 ÷ (1.00 − 0.2) = 0.375, 0.37
        # half-even; 1e-6 has no call.
        lines = text.splitlines()
        at = {k: next(i for i, ln in enumerate(lines) if ln.startswith(k)) for k in (
            "- device evaluation ÷ (FMM3D call − tree)", "- device ÷ FMM3D, build + evaluation")}
        assert at["- device evaluation ÷ (FMM3D call − tree)"] < at["- device ÷ FMM3D, build + evaluation"], text
        assert "- device evaluation ÷ (FMM3D call − tree): closest 0.37 over 1 (0.37–0.37)" in text, text
        assert "left out of the means" in text and "- one run counted once" in text, text
        # One run at two ε (the same checksum and the same matches): counted once, at the larger ε.
        (d / "ours-w1-10-1e-4-2x3-a.md").write_text(_ours("1e-4", "0.400", "0.600", "1.0e-4", "2.0e-4"))
        (d / "dev-w1-10-1e-4-1x6-a.md").write_text(_device_output(
            "1e-4", "ours cuda (neon)", "0.200", "0.300", "1.005e-4", "2.0e-4", "4.0", dev_sec, counts))
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            cmd_device([str(d), "--matrix", str(matrix), "--machine", "L", "--host-split", "1x6"])
        text = out.getvalue()
        assert "| w1-10 | w1@10 | 1e-4 (= 1e-3) |" in text and ": 1 lines left out of the means" in text, text
        assert "closest 0.37 over 1 (0.37–0.37)" in text and "faster on 2" in text, text
        for name in ("ours-w1-10-1e-4-2x3-a.md", "dev-w1-10-1e-4-1x6-a.md"):
            (d / name).unlink()
        # versus: one agreeing case, one differing checksum, one in the old out-dir only.
        old, new = d / "old", d / "new"
        old.mkdir()
        new.mkdir()
        (old / "ours-w1-10-1e-3-2x3-a.md").write_text(_ours("1e-3", "0.400", "0.600", "1.0e-4", "2.0e-4"))
        (new / "ours-w1-10-1e-3-2x3-a.md").write_text(_ours("1e-3", "0.300", "0.500", "1.0e-4", "2.0e-4"))
        (old / "ours-w1-10-1e-6-2x3-a.md").write_text(_ours("1e-6", "0.400", "0.600", "1.0e-7", "2.0e-7"))
        (new / "ours-w1-10-1e-6-2x3-a.md").write_text(
            _ours("1e-6", "0.400", "0.600", "1.0e-7", "2.0e-7").replace("| 0 | 0.50", "| 1 | 0.50"))
        (old / "ours-w1-10-1e-8-2x3-a.md").write_text(_ours("1e-8", "0.400", "0.600", "1.0e-7", "2.0e-7"))
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            cmd_versus([str(old), str(new)])
        text = out.getvalue()
        assert ("| w1-10 | ours (neon) | node | 1e-3 | 2x3 | 1.000 | 2x3 | 0.800 | 0.80 | 0.600 | 0.500 | 0.83 "
                "| same |") in text, text
        assert "- checksums differ: 1: w1-10 node 1e-6" in text, text
        assert "- in one out-dir only: 1: w1-10 node 1e-8 (new)" in text, text
        assert "build + evaluation gmean 0.894 over 2" in text, text
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            cmd_kinds([str(d), "--matrix", str(matrix), "--host-split", "1x6", "--eps", "1e-3"])
        text = out.getvalue()
        # M2L at level 2: 40 pairs, device 0.01 s (250,000 ns per pair), host 0.04 s (1,000,000 ns): 0.25.
        assert "| w1-10 | 1e-3 | 2 | M2L | 9 | waves | 40 | 0.0100 | 0.0400 | 250000.0 | 1000000.0 | 0.25 |" in text, text
        assert "| w1-10 | 1e-6 |" not in text
        # Work read by position: L2P 100 points, P2P 5000 interactions; the device's P2P asynchronous.
        assert "| w1-10 | 1e-3 | 2 | L2P | 9 | waves | 100 | 0.0040 | 0.0200 | 40000.0 | 200000.0 | 0.20 |" in text, text
        assert "| w1-10 | 1e-3 | 2 | P2P | 9 | waves | 5000 | async | 0.1000 | – | 20000.0 | – |" in text, text
        # The leaf step: evaluation less P2M + M2L, device 0.300 − 0.012, host 0.800 − 0.050.
        assert "| w1-10 | 1e-3 | 0.3000 | 0.8000 | 0.0120 | 0.0500 | 0.2880 | 0.7500 | 0.38 |" in text, text
        # Every case with both sides in the sums: M2L 0.01 + 0.01 against 0.04 + 0.04; the leaf step 2 × 0.288
        # against 2 × 0.75.
        assert "| M2L | 2 | 0.020 | 0.080 | 0.25 |" in text, text
        assert f"| {LEAF_STEP} | 2 | 0.576 | 1.500 | 0.38 |" in text, text
        assert "| P2P |" not in text.split("Per kind")[1], text


# --- CH9.1d: the M2L per level (G9), the memory per node, Laplace's rows --------------------------------------------


BOXES_FILE = re.compile(r"boxes-(.+)-(1e-\d+)\.md$")


def cmd_boxes(args):
    """CH9.1d's M6 rows (the user, 2026-12-18): ours' `helmholtz_boxes --study single` per row and ε (the defaults' run:
    §9.1's samples, its reference's targets and its worst box) beside another machine's crosscheck of the same row and ε
    (`--cross-dir`: ours at the samples, at every target against FMM3D at 10⁻¹², the worst box against it). Two box
    measures, named."""
    box_dir, opts = Path(args[0]), dict(zip(args[1::2], args[2::2]))
    cross_dir = Path(opts["--cross-dir"]) if "--cross-dir" in opts else None
    print("| row | ε | here: §9.1 φ, ∇φ | here: the reference's targets φ, ∇φ | here: worst box / ε φ, ∇φ | there: samples φ, ∇φ "
          "| there: every target φ, ∇φ | there: worst box / ε φ, ∇φ |")
    print("| --- | --- | --- | --- | --- | --- | --- | --- |")
    found = []
    for path in box_dir.glob("boxes-*.md"):
        m = BOXES_FILE.match(path.name)
        runs = common.boxes_runs(path) if m else []
        if runs:
            found.append((m.group(1), m.group(2), runs[0], common.boxes_reference(path)))
    references = set()
    for rid, e, run, ref in sorted(found, key=lambda x: (x[0], -float(x[1]))):
        references.add(ref)
        there = ["–", "–", "–"]
        if cross_dir is not None and (cross_dir / f"cross-{rid}.md").is_file():
            for r in common.compare_rows(cross_dir / f"cross-{rid}.md"):
                if r.code.startswith("ours") and r.eps == e:
                    there = [f"{r.phi:.2e}, {r.grad:.2e}" if r.phi is not None and r.grad is not None else "–",
                             f"{r.row.get('all φ', '–')}, {r.row.get('all ∇φ', '–')}",
                             r.row.get("worst box φ / ε, ∇φ / ε", "–").replace(" / ", ", ")]
        ref_all = ", ".join("–" if x is None else f"{x:.2e}" for x in run.all)
        print(f"| {rid} | {e} | {run.s91[0]:.2e}, {run.s91[1]:.2e} | {ref_all} | {run.worst[0]:.2f}, {run.worst[1]:.2f} "
              f"| {there[0]} | {there[1]} | {there[2]} |")
    print()
    print("Here's reference (`helmholtz_boxes`' \"all\"): " + "; ".join(sorted(str(r) for r in references)) + ".")


def cmd_b16(args):
    """B16 (review 2026-11-25): CH4.4b's mapping under the default (`helmholtz_boxes --study levels,m2l`, the step d's
    `b16-*` rows): per row and ε the defaults' run's worst box (§9.1's box measure over the reference's targets) and the
    level with the largest part of the error (each level's share of Σ|e|², the run minus the run with that level raised
    and on RCR), with its M2L."""
    out_dir = Path(args[0])
    print("| row | ε | worst box / ε φ, ∇φ | level with the largest share of φ (share, M2L) | of ∇φ (share, M2L) |")
    print("| --- | --- | --- | --- | --- |")
    for path in sorted(out_dir.glob("boxes-b16-*.md"), key=lambda q: (q.name.rsplit("-", 1)[0], -float(
            BOXES_FILE.match(q.name).group(2)))):
        m = BOXES_FILE.match(path.name)
        runs = common.boxes_runs(path)
        if not m or not runs:
            continue
        parts = None
        for t in common.tables(path):
            if t.rows and "share ∇φ" in t.rows[0] and "raised to" in t.rows[0]:
                parts = [r for r in t.rows if r.get("level", "").isdigit()]
        cells = []
        for key in ("share φ", "share ∇φ"):
            if not parts:
                cells.append("–")
                continue
            r = max(parts, key=lambda r: common.number(r.get(key)) or 0.0)
            cells.append(f"{r['level']} ({r[key]}, {r['M2L']})")
        w = runs[0].worst
        print(f"| {m.group(1)} | {m.group(2)} | {w[0]:.2f}, {w[1]:.2f} | {cells[0]} | {cells[1]} |")


FFT_FILE = re.compile(r"fft-(.+)-(1e-\d+)-(\d+x\d+)-(product|rustfft)-([ab])\.md$")


def cmd_fft(args):
    """A20: the φ step's two forms per row (`fft-` rows of `ch9-1-runs.sh`'s `rustfft` run), ε and split: build +
    evaluation and the evaluation, each the smaller of launches a and b, rustfft's over the product's, and whether the
    errors agree (the φ step changes the rounding, not the method: the samples' errors within 1 %)."""
    out_dir = Path(args[0])
    best: Dict[tuple, Ours] = {}
    for path in sorted(out_dir.glob("fft-*.md")):
        m = FFT_FILE.match(path.name)
        if not m:
            continue
        for r in common.compare_rows(path):
            if not r.code.startswith("ours") or r.build is None or r.run is None:
                continue
            o = Ours(m.group(3), m.group(5), r.build, r.run, r.phi, r.grad, r.memory, r.checksum)
            key = (m.group(1), m.group(2), m.group(3), m.group(4))
            if key not in best or o.total < best[key].total:
                best[key] = o
    print("| row | ε | split | product: build + evaluate s, evaluate s | rustfft: build + evaluate s, evaluate s "
          "| rustfft ÷ product (total, evaluate) | errors within 1 % |")
    print("| --- | --- | --- | --- | --- | --- | --- |")
    for (rid, e, split, phi) in sorted(best, key=lambda k: (k[0], -float(k[1]), k[2], k[3])):
        if phi != "product" or (rid, e, split, "rustfft") not in best:
            continue
        a, b = best[(rid, e, split, "product")], best[(rid, e, split, "rustfft")]
        same = all(x is not None and y is not None and abs(x / y - 1) <= 0.01 for x, y in ((a.phi, b.phi), (a.grad, b.grad)))
        print(f"| {rid} | {e} | {split} | {f(a.total)}, {f(a.run)} | {f(b.total)}, {f(b.run)} "
              f"| {f(b.total / a.total, 2)}, {f(b.run / a.run, 2)} | {'yes' if same else 'no'} |")


def m2l_totals(t: Trace) -> tuple:
    """(ours M2L + P2L + M2P, FMM3D M2L + list 3 + list 4 + setup) summed over a traced case's levels."""
    return (sum(sum(o) for _, _, o, _, _ in t.levels), sum(sum(x) for _, _, _, x, _ in t.levels))


def level_cases(out_dir, opts):
    """Per `levels` row of the out-dir, ε of `--eps` (default 10⁻⁷ and 10⁻⁸, G9) and build of the machine: (row, ε,
    build, FMM3D's closest eps, our output, its timed call or None, a reason when not traced). Ours is the best
    launch (`ours_best`) of a `node` row of the same problem at ε; FMM3D's eps the build's closest on the grid at our
    errors, its call the timed build's log (`levels/<id>-<timed build>.log`)."""
    out_dir = Path(out_dir)
    rows = ch9_1.read_matrix(opts.get("--matrix", ch9_1.DEFAULT_MATRIX))
    machine = opts.get("--machine", "K")
    grid_dir = opts.get("--grid-dir", str(out_dir))
    found = []
    for row in rows:
        if "levels" not in row.runs or machine not in row.machines:
            continue
        grid = grid_of(row, rows, grid_dir)
        for e in opts.get("--eps", "1e-7,1e-8").split(","):
            ours = None
            # The problem's plain `node` rows (not those with 8 vectors or potentials only, whose runs differ).
            for nr in (r for r in rows if r.name == row.name and "node" in r.runs and not ch9_1.MODIFIERS & set(r.runs)):
                for (code, eps, kind), o in ours_best(out_dir, nr.id).items():
                    if eps == e and kind == "node" and (ours is None or o.total < ours[1].total):
                        ours = (nr.id, o)
            for build in row.machines[machine]:
                if ours is None:
                    found.append((row, e, build, None, None, None, f"no ours at {e} of {row.name}"))
                    continue
                nid, o = ours
                path = out_dir / f"ours-{nid}-{e}-{o.split}-{o.launch}.md"
                c = ch9_1.closest(grid.get(build, {}), o.phi, o.grad)
                if c is None:
                    found.append((row, e, build, None, path, None, f"no grid of {build}"))
                    continue
                log = out_dir / "levels" / f"{row.id}-{TIMED.get(build, build)}.log"
                timed = common.fmm3d_timed(log).get(c[0]) if log.is_file() else None
                found.append((row, e, build, c[0], path, timed, None if timed else f"no call at {c[0]} in {log}"))
    return found


def cmd_levels(args):
    """G9 (review 2026-12-16; the H9 gate): proposal §9.2's H6 row per level, FMM3D's timed builds at the closest
    match beside ours' "Levels" at the same ε."""
    out_dir, opts = args[0], dict(zip(args[1::2], args[2::2]))
    summary = []
    for row, e, build, eps, path, timed, why in level_cases(out_dir, opts):
        print(f"### {row.id}, ε = {e}: FMM3D {build} (timed: {TIMED.get(build, build)}) at eps = {eps or '–'}")
        print()
        if why or not path or not common.compare_levels(path):
            print(f"Not traced: {why or f'no Levels table in {path}'}.")
            print()
            continue
        t = trace_case(path, e, timed)
        print_trace(t, timed)
        ours_m2l, theirs = m2l_totals(t)
        split = OURS_FILE.match(path.name)
        summary.append((row.id, e, build, eps, split.group(3) if split else "–", ours_m2l, theirs))
    if summary:
        print("The far field summed over the levels: ours M2L + P2L + M2P against FMM3D's M2L + list 3 + list 4 + setup "
              "(CH6.2d's reading), seconds:")
        print()
        print("| row | ε | build | eps | ours' split | ours s | FMM3D s | ours ÷ FMM3D |")
        print("| --- | --- | --- | --- | --- | ---: | ---: | ---: |")
        for rid, e, build, eps, split, o, t in summary:
            print(f"| {rid} | {e} | {build} | {eps} | {split} | {f(o, 4)} | {f(t, 4)} | "
                  f"{f(o / t if t > 0 else None, 2)} |")


def node_memory(path) -> Dict[str, Dict[str, str]]:
    """{ε: row} of a `mem-` output's table "Node memory" (`helmholtz_fmm3d --node-memory`, CH9.1a2a)."""
    t = common.find_table(common.tables(path), first="ε")
    for table in common.tables(path):
        if table.rows and "Pss peak GB" in table.rows[0]:
            t = table
    return {r["ε"]: r for r in (t.rows if t else []) if "Pss peak GB" in r}


MEM_FILE = re.compile(r"mem-(.+)-(1e-\d+)-(\d+x\d+)\.md$")


def cmd_memory(args):
    """CH9.1a2a's Also: ours' memory per node beside FMM3D's launch peak at the closest match of the problem's `node`
    row, two measures named."""
    mem_dir, opts = Path(args[0]), dict(zip(args[1::2], args[2::2]))
    rows = ch9_1.read_matrix(opts.get("--matrix", ch9_1.DEFAULT_MATRIX))
    by_name = {}
    for d in opts.get("--node-dirs", str(mem_dir)).split(","):
        for c in cases(d, opts):
            if c.kind == "node":
                by_name.setdefault((c.row.name, c.eps), c)
    print("Ours: the node's proportional set sizes summed over its ranks (`--node-memory`, shared pages once), at "
          "their peak, and the ranks' VmHWM summed (shared pages once per rank), GB; FMM3D: the launch's peak "
          "resident size (`maxrss.py`) of its call at the closest match of the problem's `node` row, GB. Two "
          "measures, not one ratio.")
    print()
    print("| row | ε | split | ours Pss peak GB | ours peak growth GB | ours Σ VmHWM GB | FMM3D build, eps "
          "| FMM3D peak GB |")
    print("| --- | --- | --- | ---: | ---: | ---: | --- | ---: |")
    for path in sorted(mem_dir.glob("mem-*.md")):
        m = MEM_FILE.match(path.name)
        if not m:
            continue
        row = next((r for r in rows if r.id == m.group(1)), None)
        cell = node_memory(path).get(m.group(2))
        if row is None or cell is None:
            continue
        c = by_name.get((row.name, m.group(2)))
        cl = c.rules.get("closest") if c else None
        print(f"| {row.id} | {m.group(2)} | {m.group(3)} | {cell.get('Pss peak GB', '–')} "
              f"| {cell.get('peak growth GB', '–')} | {cell.get('Σ VmHWM GB', '–')} "
              f"| {f'{cl.build}, {cl.eps}' if cl else '–'} "
              f"| {f(cl.call.memory, 2) if cl and cl.call else '–'} |")


MATCHED = re.compile(r"^matched: (.*)$")


def laplace_matches(path) -> List[Dict[str, str]]:
    """The `matched:` lines of `tools/fmm3d/run.sh match` (variant, dist, n, p, ours' and FMM3D's errors, eps)."""
    out = []
    for line in Path(path).read_text(errors="replace").splitlines() if Path(path).is_file() else []:
        m = MATCHED.match(line.strip())
        if m:
            out.append(dict(kv.split("=", 1) for kv in m.group(1).split() if "=" in kv))
    return out


def scaling_summary(path) -> Dict[str, str]:
    """The last `summary:` line of a `scaling` report, as {key: value}."""
    found = {}
    for line in Path(path).read_text(errors="replace").splitlines() if Path(path).is_file() else []:
        if line.startswith("summary: "):
            found = dict(kv.split("=", 1) for kv in line[len("summary: "):].split() if "=" in kv)
    return found


def fmm3d_laplace_calls(path) -> Dict[str, Dict[str, float]]:
    """{eps: {"call", "tree", "vec"}} of a `tools/fmm3d/run.sh time` file (the `fmm3d: eps=…` lines; seconds)."""
    out: Dict[str, Dict[str, float]] = {}
    for line in Path(path).read_text(errors="replace").splitlines() if Path(path).is_file() else []:
        if not line.startswith("fmm3d: eps="):
            continue
        kv = dict(w.split("=", 1) for w in line.split()[1:] if "=" in w)
        cell = out.setdefault(kv["eps"], {})
        for key, name in (("call_min_s", "call"), ("tree_s", "tree"), ("vec_s", "vec")):
            if key in kv and common.number(kv[key]) is not None:
                cell[name] = float(kv[key])
    return out


def first_glob(directory, pattern) -> Path:
    """The first file of the pattern in the directory (sorted), or a path that does not exist."""
    found = sorted(Path(directory).glob(pattern))
    return found[0] if found else Path(directory) / pattern


SCALING_ERRORS = re.compile(r"^Errors against the direct sum .*?φ L2 (\S+?),.*?∇φ L2 (\S+?),")


def scaling_errors(path) -> Optional[tuple]:
    """(φ, ∇φ) relative ℓ2 at the samples of a `scaling` report's errors line, or None."""
    for line in Path(path).read_text(errors="replace").splitlines() if Path(path).is_file() else []:
        m = SCALING_ERRORS.match(line)
        if m:
            return float(m.group(1)), float(m.group(2))
    return None


def cmd_laplace_strategies(out_dir):
    """B15's own question: ours' errors at the samples under the default (PlaneWave) beside Batched (T9's strategy, its
    default multiply-add), per p, from `laplace-<id>/` and `laplace-<id>-batched/` (`ch9-1d-runs.sh`'s step d)."""
    rows = []
    for batched in sorted(Path(out_dir).glob("laplace-*-batched")):
        rid = batched.name[len("laplace-"):-len("-batched")]
        for path in sorted(batched.glob("t9-fmm3d-*-batched-N1-*.txt")):
            if path.name.endswith("-rhs8.txt"):
                continue
            m = re.search(r"-p(\d+)-batched-N1-(\d+x\d+)\.txt$", path.name)
            auto = first_glob(Path(out_dir) / f"laplace-{rid}",
                              path.name.replace("-batched-N1-", "-auto-N1-"))
            a, b = scaling_errors(auto), scaling_errors(path)
            if m and a and b:
                rows.append((rid, m.group(1), m.group(2), a, b))
    if not rows:
        return
    print()
    print("B15: ours' errors at the 1,000 samples (8 vectors' RMS, `scaling`), the default (Auto → PlaneWave) beside "
          "Batched (T9's strategy), and their ratio:")
    print()
    print("| row | p | split | default φ, ∇φ | Batched φ, ∇φ | default ÷ Batched φ, ∇φ |")
    print("| --- | ---: | --- | --- | --- | --- |")
    for rid, p, split, a, b in rows:
        print(f"| {rid} | {p} | {split} | {a[0]:.3e}, {a[1]:.3e} | {b[0]:.3e}, {b[1]:.3e} "
              f"| {a[0] / b[0]:.2f}, {a[1] / b[1]:.2f} |")


def cmd_laplace(args):
    """B14 and B15 (Helmholtz CH9.1a2b2's rows): ours under Laplace's defaults (`t9-fmm3d`, T9_STRATEGY=auto) beside
    `lfmm3d` at T9's match (FMM3D's φ error closest to ours), per p and build: the node (ours' split, FMM3D every core),
    8 vectors in one call, one thread. Ours: build and evaluation apart (`scaling`'s build_ms, wall_ms); FMM3D: the
    fastest of its calls, its tree apart."""
    out_dir = Path(args[0])
    print("| row | p | build | ours φ, ∇φ | FMM3D eps: φ, ∇φ | ours build s | ours evaluate s | FMM3D call s "
          "| tree s | (build + evaluate) ÷ call | evaluate ÷ (call − tree) | 8 vectors: ours ÷ FMM3D "
          "| one thread: (build + evaluate) ÷ call |")
    print("| --- | ---: | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for matched in sorted(out_dir.glob("laplace-*-fmm3d/matched.txt")):
        rid = matched.parent.name[len("laplace-"):-len("-fmm3d")]
        ours_dir = out_dir / f"laplace-{rid}"
        for m in laplace_matches(matched):
            dist, n, p, split, eps, variant = m["dist"], m["n"], m["p"], m["ours_split"], m["eps"], m["variant"]
            # `t9-fmm3d-<dist>-n<n>[-<density>]-f64-p<p>-auto-…` (the density named unless random, CH9.1a2b2).
            stem = f"t9-fmm3d-{dist}-n{n}*-f64-p{p}-auto"
            node = scaling_summary(first_glob(ours_dir, f"{stem}-N1-{split}.txt"))
            rhs8 = scaling_summary(first_glob(ours_dir, f"{stem}-N1-{split}-rhs8.txt"))
            one = scaling_summary(first_glob(ours_dir, f"{stem}-r1x1.txt"))
            times = {}
            for path in sorted(matched.parent.glob(f"time-{variant}-{dist}-n{n}-t*.txt")):
                for e, cell in fmm3d_laplace_calls(path).items():
                    kind = "t1" if path.stem.endswith("-t1") else "node"
                    for k, v in cell.items():
                        times.setdefault((kind, e), {})[k] = v
            call = times.get(("node", eps), {})
            t1 = times.get(("t1", eps), {})

            def sec(summary, key):
                v = common.number(summary.get(key))
                return None if v is None else v / 1000

            b, r = sec(node, "build_ms"), sec(node, "wall_ms")
            ratio = (b + r) / call["call"] if b is not None and r is not None and call.get("call") else None
            over = (r / (call["call"] - call["tree"]) if r is not None and call.get("call") and
                    call.get("tree") is not None and call["call"] > call["tree"] else None)
            vec = (sec(rhs8, "wall_ms") / call["vec"] if sec(rhs8, "wall_ms") is not None and call.get("vec")
                   else None)
            b1, r1 = sec(one, "build_ms"), sec(one, "wall_ms")
            solo = (b1 + r1) / t1["call"] if b1 is not None and r1 is not None and t1.get("call") else None
            print(f"| {rid} | {p} | {variant} | {m.get('ours_phi_l2', '–')}, {m.get('ours_grad_l2', '–')} "
                  f"| {eps}: {m.get('fmm3d_phi_l2', '–')}, {m.get('fmm3d_grad_l2', '–')} | {f(b)} | {f(r)} "
                  f"| {f(call.get('call'))} | {f(call.get('tree'))} | {f(ratio, 2)} | {f(over, 2)} | {f(vec, 2)} "
                  f"| {f(solo, 2)} |")
    cmd_laplace_strategies(out_dir)


def main():
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit(2)
    command, args = sys.argv[1], sys.argv[2:]
    commands = {"compare": cmd_compare, "flagged": cmd_flagged, "trace": cmd_trace, "accuracy": cmd_accuracy,
                "notrun": cmd_notrun, "splits": cmd_splits, "nodes": cmd_nodes, "device": cmd_device,
                "kinds": cmd_kinds, "versus": cmd_versus, "levels": cmd_levels, "memory": cmd_memory,
                "laplace": cmd_laplace, "fft": cmd_fft, "boxes": cmd_boxes, "b16": cmd_b16}
    if command == "selftest":
        selftest()
    elif command in commands and (args or command == "selftest"):
        commands[command](args)
    else:
        print(__doc__)
        sys.exit(2)


if __name__ == "__main__":
    main()
