#!/usr/bin/env python3
"""tools/helmholtz/ch9-1c-tables.py: the tables of Helmholtz CH9.1c's report (docs/helmholtz/tasks/CH9.1c1.md) from
the output directories of tools/helmholtz/ch9-1-runs.sh (CH9.1b on Kathleen, CH7.6 on locust).

    python3 tools/helmholtz/ch9-1c-tables.py compare <out-dir> [--grid-dir D] [--machine K] [--threshold 1.1]
        [--matrix M]
    python3 tools/helmholtz/ch9-1c-tables.py flagged <out-dir> [the same options]      # trace.txt's lines
    python3 tools/helmholtz/ch9-1c-tables.py trace <out-dir> [--matrix M]
    python3 tools/helmholtz/ch9-1c-tables.py accuracy <out-dir>
    python3 tools/helmholtz/ch9-1c-tables.py notrun K=<dir> L=<dir> [--rows "K=<regex>;L=<regex>"] [--matrix M]
    python3 tools/helmholtz/ch9-1c-tables.py selftest

The reading, fixed before the campaign's runs (the record's "How the comparison reads"):
- **ours** per row, code (`ours (avx512)`, `ours (neon)`; a device code of CH7.6 apart), ε and kind (`node` at the
  campaign's split, `t1` at 1 × 1): the smallest `build s` + `run s` (one evaluation, the second of the launch's two)
  over the launches a and b (`ours-<id>-<ε>-<split>-<a|b>.md`), CH4.5's reading;
- **FMM3D** per build and eps: the smaller call of the launches a and b (`time-<id>.md`; one thread `t1-<id>.md`),
  its tree (`tree s`) apart;
- **the matches**: CH9.1a1's (`ch9-1-tables.py eps`): closest, and fastest within 5 % (B13), on the grid of
  `--grid-dir` (default the out-dir; locust's from Kathleen's); per match the faster build among those whose match
  is within a factor 10 of the closer build's (CH4.5's `fastest`);
- **the flag**: ours ÷ FMM3D's faster build above `--threshold` (1.1) under either match. Beside it our evaluation
  over FMM3D's call less its tree, and n*, the evaluations after which one build and n evaluations of ours are
  ahead of n FMM3D calls: ⌈build ÷ (call − evaluation)⌉, "never" where our evaluation is not below the call.

`compare` prints the table and a summary per kind. `flagged` prints the trace list, one line per flagged case and
match: `<id> <node|t1> <build> <eps> <ε> <code>` (`ch9-1-runs.sh`'s stage `trace` reads `<out-dir>/trace.txt`).
`trace` reads the trace stage's outputs (`trace-<id>-<kind>-<ε>.md`, ours with the "Levels" table; the timed
build's log `levels/trace-<id>-<kind>-<timed build>.log`) and prints per traced case the time by stage (FMM3D's
six step timers, `hfmm3d.f`'s steps 1–6, and its tree and setup as the call less the steps, beside ours by kind
summed over the levels and our build) and by level (FMM3D's level matched to ours by k w, the box side times Re k,
nearest in log k w within a factor √2; FMM3D's M2L, list 3, list 4 and setup, CH6.2d's reading, beside our M2L,
P2L and M2P), naming the stage and the level with the largest excess, ours less FMM3D. `accuracy`: the
crosscheck's cells per row, ε and code (`cross-<id>.md`: the samples, every target against FMM3D at 10⁻¹², the
worst box). `notrun`: each matrix row per machine, run or not, and the follow-up of each row not run (CH9.1d,
after CH9.1a2 where marked; a row of the campaign without its outputs named with its failed launches).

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


def f(x, d=3):
    return "–" if x is None or (isinstance(x, float) and math.isnan(x)) else f"{x:.{d}f}"


class Ours(NamedTuple):
    split: str
    launch: str
    build: float
    run: float
    phi: Optional[float]
    grad: Optional[float]
    memory: Optional[float]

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


def ours_best(directory, rid) -> Dict[tuple, Ours]:
    """{(code, ε, kind): the launch with the smallest build + evaluation} of a row's `ours` launches."""
    best: Dict[tuple, Ours] = {}
    for path in sorted(Path(directory).glob(f"ours-{rid}-*.md")):
        m = OURS_FILE.match(path.name)
        if not m or m.group(1) != rid:
            continue
        for r in common.compare_rows(path):
            if not r.code.startswith("ours") or r.build is None or r.run is None:
                continue
            o = Ours(m.group(3), m.group(4), r.build, r.run, r.phi, r.grad, r.memory)
            key = (r.code, r.eps, kind_of(m.group(3)))
            if key not in best or o.total < best[key].total:
                best[key] = o
    return best


def fmm3d_calls(path) -> Dict[str, Dict[str, Call]]:
    """{build: {eps: the faster of the launches a and b}} of a `time-<id>.md` or `t1-<id>.md` (`errors`)."""
    out: Dict[str, Dict[str, Call]] = {}
    if not Path(path).is_file():
        return out
    for t in common.tables(path):
        for r in t.rows:
            run, s = r.get("run", ""), common.number(r.get("s"))
            if not run or "eps" not in r or s is None:
                continue
            build, _, launch = run.rpartition("-")
            if launch not in ("a", "b") or not build:
                build, launch = run, ""
            c = Call(s, common.number(r.get("tree s")), common.number(r.get("memory GB")), launch)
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
    """The evaluations after which one build and n evaluations of ours are below n calls; None: never."""
    if call <= run:
        return None
    return max(1, math.ceil(build / (call - run) - 1e-12))


class Match(NamedTuple):
    build: str
    eps: str
    d: float  # log10 of the factor between the errors (closest's d)
    call: Call


def choose(matches: Dict[str, tuple], calls: Dict[str, Dict[str, Call]]) -> Optional[Match]:
    """The faster build among those whose match (eps, d) is within a factor 10 of the closer one's and has a call."""
    timed = [(b, e, d, calls.get(b, {}).get(e)) for b, (e, d) in matches.items()]
    timed = [t for t in timed if t[3] is not None]
    if not timed:
        return None
    dmin = min(t[2] for t in timed)
    b, e, d, c = min((t for t in timed if t[2] <= dmin + 1), key=lambda t: t[3].s)
    return Match(b, e, d, c)


class Case(NamedTuple):
    row: object
    code: str
    kind: str
    eps: str
    ours: Ours
    rules: Dict[str, Optional[Match]]  # "closest", "within"

    def ratio(self, rule):
        m = self.rules.get(rule)
        return self.ours.total / m.call.s if m else None

    def flagged(self, threshold):
        return [rule for rule in ("closest", "within") if (self.ratio(rule) or 0) > threshold]


def cases(out_dir, opts) -> List[Case]:
    rows = ch9_1.read_matrix(opts.get("--matrix", ch9_1.DEFAULT_MATRIX))
    machine = opts.get("--machine", "K")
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
        calls = {"node": fmm3d_calls(Path(out_dir) / f"time-{row.id}.md"),
                 "t1": fmm3d_calls(Path(out_dir) / f"t1-{row.id}.md")}
        for (code, e, kind), o in sorted(best.items(), key=lambda kv: (kv[0][0], -float(kv[0][1]), kv[0][2])):
            if o.phi is None or o.grad is None or (kind == "node") != ("node" in row.runs):
                continue
            closest, within = {}, {}
            for build in row.machines[machine]:
                cells = grid.get(build, {})
                c = ch9_1.closest(cells, o.phi, o.grad)
                w = ch9_1.fastest_within(cells, o.phi, o.grad)
                if c:
                    closest[build] = (c[0], c[2])
                if w:
                    within[build] = (w[0], ch9_1.distance(w[1], o.phi, o.grad))
            found.append(Case(row, code, kind, e, o, {"closest": choose(closest, calls[kind]),
                                                       "within": choose(within, calls[kind])}))
    return found


def match_cells(case, rule):
    m = case.rules.get(rule)
    if not m:
        return ["–", "–", "–", "–"]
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
    print("| row | case | code | kind | ε | split | build s | evaluate s | ours s | ours GB "
          "| closest: build, eps (factor), call s, tree s | ours ÷ FMM3D | evaluate ÷ (call − tree) | n* "
          "| within 5 %: build, eps (factor), call s, tree s | ours ÷ FMM3D | evaluate ÷ (call − tree) | n* "
          "| FMM3D GB | flag |")
    print("| --- | --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | ---: | ---: "
          "| ---: | ---: | --- |")
    for c in found:
        o = c.ours
        m = c.rules.get("closest") or c.rules.get("within")
        flags = c.flagged(threshold)
        print("| " + " | ".join(
            [c.row.id, c.row.case, c.code, c.kind, c.eps, o.split, f(o.build), f(o.run), f(o.total), f(o.memory, 2)]
            + match_cells(c, "closest") + match_cells(c, "within")
            + [f(m.call.memory, 2) if m else "–", "**" + ", ".join(flags) + "**" if flags else ""]) + " |")
    print()
    for kind in ("node", "t1"):
        for code in sorted({c.code for c in found if c.kind == kind}):
            group = [c for c in found if c.kind == kind and c.code == code]
            parts = []
            for rule in ("closest", "within"):
                ratios = [c.ratio(rule) for c in group if c.ratio(rule)]
                parts.append(f"{rule} gmean {f(common.gmean(ratios), 2)} over {len(ratios)}"
                             + (f" ({f(min(ratios), 2)}–{f(max(ratios), 2)})" if ratios else ""))
            flagged = [f"{c.row.id} {c.eps}" for c in group if c.flagged(threshold)]
            print(f"- {kind}, {code}: {len(group)} cases; " + "; ".join(parts)
                  + f"; flagged {len(flagged)}" + (f": {', '.join(flagged)}" if flagged else ""))


def cmd_flagged(args):
    out_dir, opts = args[0], dict(zip(args[1::2], args[2::2]))
    threshold = float(opts.get("--threshold", THRESHOLD))
    seen = set()
    for c in cases(out_dir, opts):
        for rule in c.flagged(threshold):
            m = c.rules[rule]
            line = f"{c.row.id} {c.kind} {m.build} {m.eps} {c.eps} {c.code.replace(' ', '')}"
            if line not in seen:
                seen.add(line)
                print(line)


# --- the trace --------------------------------------------------------------------------------------


def read_trace_list(out_dir):
    path = Path(out_dir) / "trace.txt"
    lines = []
    for line in path.read_text().splitlines() if path.is_file() else []:
        fields = line.split("#", 1)[0].split()
        if len(fields) >= 5:
            lines.append(fields[:5])
    return lines


def match_levels(ours_levels, fmm3d_levels):
    """{our level: [FMM3D levels]} by k w (FMM3D's `zkre`), nearest in log within a factor √2; the rest under None."""
    out: Dict[Optional[int], list] = {}
    for lv in fmm3d_levels:
        if lv["zkre"] <= 0 or not ours_levels:
            out.setdefault(None, []).append(lv)
            continue
        near = min(ours_levels, key=lambda o: abs(math.log(o.kw / lv["zkre"])) if o.kw > 0 else math.inf)
        if near.kw > 0 and abs(math.log(near.kw / lv["zkre"])) <= math.log(math.sqrt(2)) + 1e-9:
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
    stages.append(("FMM3D's tree, lists and setup; our build", max(0.0, timed.seconds - sum(timed.steps)), build))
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
    for rid, kind, build, eps, ours_eps in read_trace_list(out_dir):
        timed_build = TIMED.get(build, build)
        log = out_dir / "levels" / f"trace-{rid}-{kind}-{timed_build}.log"
        ours_path = out_dir / f"trace-{rid}-{kind}-{ours_eps}.md"
        print(f"### {rid}, {kind}, ε = {ours_eps}: FMM3D {build} (timed: {timed_build}) at eps = {eps}")
        print()
        timed = common.fmm3d_timed(log).get(eps) if log.is_file() else None
        if timed is None or not ours_path.is_file() or not common.compare_levels(ours_path):
            print(f"Not traced: {'no ' + str(log) if timed is None else ''} "
                  f"{'' if ours_path.is_file() and common.compare_levels(ours_path) else 'no Levels table in ' + str(ours_path)}")
            print()
            continue
        t = trace_case(ours_path, ours_eps, timed)
        print(f"FMM3D's call {f(timed.seconds)} s (the timed build's, REPEAT 1). Seconds by stage; ours by kind summed "
              "over the levels, each kind the slowest rank's, so their sum can pass the evaluation by the ranks' "
              "imbalance (the rest then 0):")
        print()
        print("| stage | FMM3D s | ours s | ours − FMM3D s |")
        print("| --- | ---: | ---: | ---: |")
        for name, theirs, ours in t.stages:
            print(f"| {name} | {f(theirs)} | {f(ours)} | {f(None if ours is None else ours - theirs)} |")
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
    """The glob patterns a row's runs leave in the out-dir (`ch9-1-runs.sh`'s names)."""
    pats = []
    for run in row.runs:
        pats += {"node": [f"ours-{row.id}-*-*-a.md", f"time-{row.id}.md"],
                 "t1": [f"ours-{row.id}-*-1x1-a.md", f"t1-{row.id}.md"],
                 "cross": [f"cross-{row.id}.md"],
                 "levels": [f"levels-{row.id}.md"],
                 "rustfft": [f"fft-{row.id}-*.md"],
                 "boxes": [f"boxes-{row.id}-*.md"]}.get(run, [f"<{run}: CH9.1a2>"])
    return pats


def failed_launches(directory, rid) -> List[str]:
    log = Path(directory) / "runs.log"
    if not log.is_file():
        return []
    pat = re.compile(r"^(\S*-" + re.escape(rid) + r"(?:-\S+)?): exit ([1-9]\d*),")
    return [m.group(1) for m in map(pat.match, log.read_text().splitlines()) if m]


def row_status(row, directory, chosen) -> tuple:
    """(status, follow-up) of a row on one machine."""
    if row.needs == "a2":
        return "not run", "CH9.1d, after CH9.1a2"
    if not chosen:
        return "not run", "CH9.1d (beyond the two-hour budget)"
    missing = [p for p in expected_outputs(row) if p.startswith("<") or not list(Path(directory).glob(p))]
    if not missing:
        return "run", ""
    failed = failed_launches(directory, row.id)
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
            status, up = row_status(row, dirs[m], chosen)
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
    assert n_star(1.0, 0.5, 2.0) == 1 and n_star(3.0, 0.5, 1.5) == 3 and n_star(1.0, 2.0, 1.5) is None
    assert n_star(2.0, 1.0, 2.0) == 2
    calls = {"default": {"1e-3": Call(2.0, 0.1, 1.0, "a")}, "fastker": {"1e-4": Call(1.0, 0.1, 1.0, "a")}}
    # fastker faster but its match 100× off the closer default's: default.
    assert choose({"default": ("1e-3", 0.1), "fastker": ("1e-4", 2.0)}, calls).build == "default"
    assert choose({"default": ("1e-3", 0.1), "fastker": ("1e-4", 0.9)}, calls).build == "fastker"
    assert choose({"default": ("3e-3", 0.1)}, calls) is None
    with tempfile.TemporaryDirectory() as d:
        d = Path(d)
        matrix = d / "matrix.txt"
        matrix.write_text("1 w1-10 w1@10 complex charges 1e-3,1e-6 node,cross K,L - CH9.1\n"
                          "1 t1-w1-10 w1@10 complex charges 1e-3 t1 K - CH9.1\n"
                          "3 m16-x w1@350/constant complex charges T3 cross K,L - H4 gate M16\n"
                          "2 v8-w1 w1@100 complex charges T3 vec8 K,L a2 CH9.1\n")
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
        assert out.getvalue() == "w1-10 node default 3e-3 1e-3 ours(neon)\n", out.getvalue()
        with contextlib.redirect_stdout(io.StringIO()):
            cmd_compare([str(d), "--matrix", str(matrix)])
        # The rows not run: w1-10 lacks cross; t1 not chosen on K; m16 beyond; v8 needs CH9.1a2.
        (d / "runs.log").write_text("cross-w1-10: exit 1, 3 s, others -% before\nours-w1-10-1e-3-2x3-a: exit 0, 1 s,\n")
        st = row_status(ch9_1.read_matrix(matrix)[0], d, True)
        assert st == ("partly run", "missing cross-w1-10.md; failed: cross-w1-10"), st
        assert row_status(ch9_1.read_matrix(matrix)[3], d, True) == ("not run", "CH9.1d, after CH9.1a2")
        assert row_status(ch9_1.read_matrix(matrix)[2], d, False)[1].startswith("CH9.1d (beyond")
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            cmd_notrun([f"K={d}", "--rows", "K=^w1-10$", "--matrix", str(matrix)])
        assert "| 1 | t1-w1-10 |" in out.getvalue() and "- K: not run 3, partly run 1" in out.getvalue(), out.getvalue()

        # The trace: ours' Levels (levels 2 and 3) beside a timed log (FMM3D levels 2, 3 and 4).
        levels = ("\n## Levels\n\n| ε | level | k w | p | V pairs | M2L | P2M | M2M | M2L s | L2L | L2P | P2P | P2L "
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
        (d / "trace.txt").write_text("w1-10 node default 3e-3 1e-3 ours(neon)\n# a comment\n")
        assert read_trace_list(d) == [["w1-10", "node", "default", "3e-3", "1e-3"]]
        timed = common.fmm3d_timed(d / "levels" / "trace-w1-10-node-timed.log")["3e-3"]
        t = trace_case(d / "trace-w1-10-node-1e-3.md", "1e-3", timed)
        stages = {n: (x, y) for n, x, y in t.stages}
        assert stages["P2P"] == (0.3, 0.5) and abs(stages[STAGES[2][0]][1] - 0.65) < 1e-12
        assert abs(stages["FMM3D's tree, lists and setup; our build"][0] - 0.2) < 1e-12
        # Ours by kind (1.65) above the evaluation (1.6): no rest; the largest excess our build 0.5 over FMM3D's 0.2.
        assert abs(stages["the rest of the evaluation (ours: exchanges, waits)"][1]) < 1e-12
        assert t.worst_stage[0] == "FMM3D's tree, lists and setup; our build" and abs(t.worst_stage[1] - 0.3) < 1e-12
        # Levels: FMM3D 2 → our 2, 3 → 3, 4 unmatched; level 3's excess 0.35 − (0.15 + 0.05), level 2's 0.1.
        by = {(lv.level if lv else None): (theirs, ex) for lv, theirs, _, _, ex in t.levels}
        assert [int(x["ilev"]) for x in by[2][0]] == [2] and [int(x["ilev"]) for x in by[None][0]] == [4]
        assert abs(by[3][1] - 0.15) < 1e-12 and abs(by[2][1] - 0.1) < 1e-12 and abs(by[None][1] + 0.2) < 1e-12
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            cmd_trace([str(d)])
        assert excess_line(t) == ("Largest excess: stage FMM3D's tree, lists and setup; our build (+0.300 s); "
                                  "level 3 (+0.1500 s)."), excess_line(t)
        below = t._replace(worst_stage=("P2P", -0.1), worst_level=(3, 0.0))
        assert excess_line(below) == ("Largest excess: no stage (ours at or below FMM3D on each); no level (ours at "
                                      "or below FMM3D on each).")
        assert "Largest excess" in out.getvalue() and "| P2P | 0.300 | 0.500 | 0.200 |" in out.getvalue()
    print("ch9-1c-tables.py selftest: ok")


def main():
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit(2)
    command, args = sys.argv[1], sys.argv[2:]
    commands = {"compare": cmd_compare, "flagged": cmd_flagged, "trace": cmd_trace, "accuracy": cmd_accuracy,
                "notrun": cmd_notrun}
    if command == "selftest":
        selftest()
    elif command in commands and (args or command == "selftest"):
        commands[command](args)
    else:
        print(__doc__)
        sys.exit(2)


if __name__ == "__main__":
    main()
