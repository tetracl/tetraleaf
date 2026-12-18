#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch8-7-tables.py: the tables of Helmholtz CH8.7's report
(tetraleaf-validate/results/helmholtz-ch8-7.md) from `tools/helmholtz/tasks/ch8-7-campaign.sh`'s outputs.

    python3 tools/helmholtz/tasks/ch8-7-tables.py <root>
    python3 tools/helmholtz/tasks/ch8-7-tables.py selftest

<root> holds `kathleen-<n>n/<part>/` (n = 2, 4; parts cut, avx2, cap, split, untimed), each file one launch of
`helmholtz_accuracy` named `<setting>-<case>.r<ranks>x<threads>.<launch>.md` (ch8-7-runs.sh; settings off, on,
avx2off, avx2on, cap1024, cap4096, mem). The launches are read by ch8-2-tables.py's `launch` (the same harness
output), with the "Work model" table's `boxes left` and `locals copied` (CH8.6b) and the run row's errors. Every time
is the slowest rank's last evaluation of three (`evaluate s`); a setting's time is the median of its launches, its
spread the largest over the smallest minus one, a pair's margin max(2 %, the larger of the two spreads). Sections,
each a Markdown table:

1. The cut (the plan's question 2, fixed before the runs): per case, node count and class, the cut on against off;
   the cut becomes the default if at 4 × 40 it is faster beyond the margin on every case and class run (W1 kD 500,
   W2 kD 500, the Plummer sphere; AVX2 on W1 and the Plummer sphere), and at 2 × 40 no case is slower beyond it;
2. The cap (the plan's question 3): W1 kD 1000, 4 GiB against 1 GiB per node at 2 × 40 and 4 × 40; 4 GiB stays if it
   is no slower beyond the margin at both;
3. The split: 40 × 1 against 4 × 10 at 4 nodes under `Assigned`, reported (A27);
4. The evaluation by stage: per case, nodes, split and setting the evaluation, the busiest rank's net compute and
   its max over mean, the build, its `plan` and `replan` parts, the boxes left and the locals copied (medians);
5. Untimed: ε 10⁻⁸ and complex k at 160 and 40 ranks: the checksums, the sampled errors over ε, the node's peak Pss,
   the top's and the exchange's buffers per node;
6. Bits: every case's checksums over every launch of its class, W1's against CH8.1d's (and so CH8.2's, CH8.6's).

Python 3.9 standard library only; imports `common.py` and ch8-2-tables.py (its launch reader and helpers).
"""

import importlib.util
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import common  # noqa: E402

_SPEC = importlib.util.spec_from_file_location("ch8_2_tables", HERE / "ch8-2-tables.py")
ch82 = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(ch82)

CASES = dict(
    ch82.CASES,
    w2k500="W2 kD = 500",
    w4p="W4 Plummer, N = 10⁷, kD = 100",
    w4ps="W4 Plummer, N = 10⁵, kD = 10",
    e8="W1 kD = 500, ε 10⁻⁸",
    cplx="W1 kD = 500 + 10i",
    e8s="W1 kD = 100, ε 10⁻⁸",
    cplxs="W1 kD = 100 + 10i",
)
CH8_1D = ch82.CH8_1D
LEAST_GAIN = 0.02
f, pct, table, median, spread, group = ch82.f, ch82.pct, ch82.table, ch82.median, ch82.spread, ch82.group
CUT_ON = {"on", "avx2on"}
CAP = {"cap1024": 1024, "cap4096": 4096}


def launch(path):
    """One output's values (ch8-2-tables.py's) with the `Global` counts and the run row's errors, or None."""
    values = ch82.launch(path)
    if values is None:
        return None
    work = common.find_table(common.tables(path), heading="Work model").rows[0]
    values["left"] = int(common.number(work.get("boxes left"), 0))
    values["copied"] = int(common.number(work.get("locals copied"), 0))
    values["assignment"] = work.get("global locals", "–")
    values["replan"] = values["build_parts"].get("replan s")
    values["plan"] = values["build_parts"].get("plan s")
    worst = common.accuracy_worst(path)
    values["worst"] = worst[0] if worst else None
    values["cut_on"] = values["setting"] in CUT_ON
    # The harness prints `on` for the cut on and no block moved, `recut` where it moved blocks.
    values["recut"] = values["cut"] == "recut"
    if (values["cut"] in ("on", "recut")) != values["cut_on"]:
        raise SystemExit(f"{path}: the cut {values['cut']!r}, the file name says {values['setting']!r}")
    if values["ranks"] > 1 and values["assignment"] != "assigned":
        raise SystemExit(f"{path}: built {values['assignment']!r}, not the default `assigned`")
    return values


def read(root):
    """Every launch under <root>/kathleen-<n>n/<part>/, by part."""
    parts = defaultdict(list)
    for directory in sorted(Path(root).glob("kathleen-*n/*")):
        for path in sorted(directory.glob("*.md")):
            values = launch(path)
            if values is not None:
                values["part"] = directory.name
                parts[directory.name].append(values)
    return parts


def pair(a, b):
    """(median a, median b, b / a − 1, margin) of two settings' evaluation times."""
    t_a, t_b = median(a), median(b)
    margin = max(LEAST_GAIN, spread(a) or 0, spread(b) or 0)
    return t_a, t_b, t_b / t_a - 1, margin


# The launches the cut's verdict needs: (case, nodes, class), three of each setting.
CUT_EXPECTED = ([(c, 4, "avx512") for c in ("w1k500", "w2k500", "w4p")] + [(c, 4, "avx2") for c in ("w1k500", "w4p")]
                + [(c, 2, "avx512") for c in ("w1k500", "w2k500", "w4p")])
CAP_EXPECTED = [("w1k1000", n) for n in (2, 4)]


def missing_cut(launches):
    have = defaultdict(int)
    for v in launches:
        have[(v["case"], v["nodes"], v["p2p"], v["cut_on"])] += 1
    return [(c, n, p, "on" if on else "off") for (c, n, p) in CUT_EXPECTED for on in (False, True)
            if have[(c, n, p, on)] < 3]


def cut(parts):
    """The rows of the cut's reading and the verdict (True: the cut becomes the default)."""
    launches = parts.get("cut", []) + parts.get("avx2", [])
    rows, verdict = [], not missing_cut(launches)
    for (case, nodes, p2p), runs in sorted(group(launches, "case", "nodes", "p2p").items()):
        off = [v["evaluate"] for v in runs if not v["cut_on"]]
        on = [v["evaluate"] for v in runs if v["cut_on"]]
        if not off or not on:
            continue
        t_off, t_on, change, margin = pair(off, on)
        if nodes == 4:
            ok, condition = change < -margin, "faster"
        else:
            ok, condition = change <= margin, "no slower"
        verdict = verdict and ok
        build_off = median(v["build"] for v in runs if not v["cut_on"])
        build_on = median(v["build"] for v in runs if v["cut_on"])
        moved = sum(1 for v in runs if v["cut_on"] and v.get("recut"))
        rows.append([CASES.get(case, case), nodes, p2p or "–", f"{len(off)}/{len(on)}", f(t_off), f(t_on),
                     pct(change), pct(margin), "pass" if ok else "fail", condition, f(build_off), f(build_on),
                     f"{moved}/{len(on)}"])
    header = ["case", "nodes", "P2P", "launches off/on", "off s", "on s", "change", "margin", "verdict", "condition",
              "build off s", "build on s", "recut"]
    return table(header, rows), verdict


def missing_cap(launches):
    have = defaultdict(int)
    for v in launches:
        have[(v["case"], v["nodes"], v["setting"])] += 1
    return [(c, n, s) for (c, n) in CAP_EXPECTED for s in CAP if have[(c, n, s)] < 3]


def cap(parts):
    """The rows of the cap's reading and the verdict (True: 4 GiB stays)."""
    launches = parts.get("cap", [])
    rows, verdict = [], not missing_cap(launches)
    for (case, nodes), runs in sorted(group(launches, "case", "nodes").items()):
        small = [v["evaluate"] for v in runs if v["setting"] == "cap1024"]
        large = [v["evaluate"] for v in runs if v["setting"] == "cap4096"]
        if not small or not large:
            continue
        t_1, t_4, change, margin = pair(small, large)
        ok = change <= margin
        verdict = verdict and ok
        top = {s: median(v["top_node"] for v in runs if v["setting"] == s) for s in CAP}
        boxes = {s: median(v["top_boxes"] for v in runs if v["setting"] == s) for s in CAP}
        rows.append([CASES.get(case, case), nodes, f"{len(small)}/{len(large)}", f(t_1), f(t_4), pct(change),
                     pct(margin), "pass" if ok else "fail", f(boxes["cap1024"], 0), f(boxes["cap4096"], 0),
                     f(top["cap1024"], 0), f(top["cap4096"], 0)])
    header = ["case", "nodes", "launches 1/4 GiB", "1 GiB s", "4 GiB s", "change", "margin", "verdict",
              "top boxes 1 GiB", "top boxes 4 GiB", "top MiB/node 1 GiB", "top MiB/node 4 GiB"]
    return table(header, rows), verdict


def split(parts):
    rows = []
    launches = parts.get("split", [])
    for case, runs in sorted(group(launches, "case").items()):
        wide = [v["evaluate"] for v in runs if v["threads"] == 1]
        deep = [v["evaluate"] for v in runs if v["threads"] > 1]
        if not wide or not deep:
            continue
        t_w, t_d, change, margin = pair(wide, deep)
        rows.append([CASES.get(case[0], case[0]), f"{len(wide)}/{len(deep)}", f(t_w), f(t_d), pct(change),
                     pct(margin)])
    return table(["case", "launches", "40 × 1 s", "4 × 10 s", "4 × 10 against 40 × 1", "margin"], rows)


def stages(parts):
    rows = []
    launches = [v for p in ("cut", "avx2", "cap", "split") for v in parts.get(p, [])]
    keys = ("case", "nodes", "per_node", "threads", "p2p", "setting")
    for (case, nodes, per_node, threads, p2p, setting), runs in sorted(group(launches, *keys).items()):
        rows.append([CASES.get(case, case), nodes, f"{per_node} × {threads}", p2p or "–", setting, len(runs),
                     f(median(v["evaluate"] for v in runs)), f(median(v["net_max"] for v in runs)),
                     f(median(v["net_imbalance"] for v in runs)), f(median(v["build"] for v in runs)),
                     f(median(v["plan"] for v in runs)), f(median(v["replan"] for v in runs)), runs[0]["left"],
                     runs[0]["copied"]])
    return table(["case", "nodes", "split per node", "P2P", "setting", "launches", "evaluate s",
                  "busiest net compute s", "net max / mean", "build s", "plan s", "replan s", "boxes left",
                  "locals copied"], rows)


def untimed(parts):
    rows = []
    for v in sorted(parts.get("untimed", []), key=lambda v: (v["case"], -v["ranks"])):
        rows.append([CASES.get(v["case"], v["case"]), v["ranks"], v["nodes"], v["checksum"], "–" if v["worst"] is None else f"{v['worst']:.3g}",
                     f(v["pss"], 2), f(v["top_node"], 0), f(v["buffers_node"], 0), v["left"], v["copied"]])
    return table(["case", "ranks", "nodes", "checksum", "worst error / ε", "Pss peak GB (node)", "top MiB/node",
                  "exchange buffers MiB/node", "boxes left", "locals copied"], rows)


def untimed_verdict(parts):
    """Per untimed case: the checksums equal over its rank counts and every sampled error within ε."""
    out = {}
    for (case,), runs in group(parts.get("untimed", []), "case").items():
        same = len({v["checksum"] for v in runs}) == 1 and len({v["ranks"] for v in runs}) > 1
        within = all(v["worst"] is not None and v["worst"] <= 1 for v in runs)
        out[case] = same and within
    return out


def bits(parts):
    rows = []
    every = [v for launches in parts.values() for v in launches]
    for (case, p2p), launches in sorted(group(every, "case", "p2p").items()):
        sums = sorted({v["checksum"] for v in launches})
        expected = CH8_1D.get(case) if p2p not in ("neon", "avx2") else None
        same = len(sums) == 1 and (expected is None or sums[0] == expected)
        rows.append([CASES.get(case, case), p2p or "–", len(launches), ", ".join(sums), expected or "–",
                     "same" if same else "DIFFER"])
    return table(["case", "P2P", "launches", "checksums", "CH8.1d's", "bits"], rows)


def selftest():
    def run(case, nodes, p2p, on, t, **extra):
        return dict({"case": case, "nodes": nodes, "p2p": p2p, "cut_on": on, "evaluate": t, "build": 10.0,
                     "setting": ("avx2on" if on else "avx2off") if p2p == "avx2" else ("on" if on else "off"),
                     "per_node": 40, "threads": 1}, **extra)

    def cut_launches(t_on, over=None):
        out = []
        for key in CUT_EXPECTED:
            case, nodes, p2p = key
            t = (over or {}).get(key, t_on(nodes))
            out += [run(case, nodes, p2p, False, e) for e in (1.0, 1.005, 1.01)]
            out += [run(case, nodes, p2p, True, e) for e in (t, 1.002 * t, 1.004 * t)]
        return out

    faster = cut_launches(lambda n: 0.9 if n == 4 else 1.0)
    assert cut({"cut": faster})[1] is True
    # One case at 4 × 40 not faster beyond the margin fails.
    assert cut({"cut": cut_launches(lambda n: 0.9 if n == 4 else 1.0, {("w4p", 4, "avx2"): 0.99})})[1] is False
    # Slower beyond the margin at 2 × 40 fails; within it passes.
    assert cut({"cut": cut_launches(lambda n: {4: 0.9, 2: 1.05}[n])})[1] is False
    assert cut({"cut": cut_launches(lambda n: {4: 0.9, 2: 1.015}[n])})[1] is True
    # A large spread widens the margin: 10 % faster within a 12 % spread fails.
    wide = [dict(v, evaluate=1.12) if not v["cut_on"] and v["evaluate"] == 1.01 and v["case"] == "w2k500"
            and v["nodes"] == 4 else v for v in faster]
    assert cut({"cut": wide})[1] is False
    # A missing launch gives no verdict for the default.
    assert cut({"cut": faster[:-1]})[1] is False and missing_cut(faster[:-1])

    def cap_launches(t4):
        out = []
        for case, nodes in CAP_EXPECTED:
            base = {"case": case, "nodes": nodes, "top_node": 100.0, "top_boxes": 10.0}
            out += [dict(base, setting="cap1024", evaluate=e) for e in (1.0, 1.01, 1.0)]
            out += [dict(base, setting="cap4096", evaluate=e * t4[nodes]) for e in (1.0, 1.01, 1.0)]
        return out

    assert cap({"cap": cap_launches({2: 1.0, 4: 0.97})})[1] is True
    assert cap({"cap": cap_launches({2: 1.05, 4: 0.97})})[1] is False
    assert cap({"cap": cap_launches({2: 1.015, 4: 1.0})})[1] is True
    assert cap({"cap": cap_launches({2: 1.0, 4: 1.0})[:-1]})[1] is False

    same = [{"case": "e8", "ranks": r, "checksum": "ab", "worst": 0.5} for r in (160, 40)]
    assert untimed_verdict({"untimed": same}) == {"e8": True}
    differ = [dict(same[0]), dict(same[1], checksum="cd")]
    assert untimed_verdict({"untimed": differ}) == {"e8": False}
    above = [dict(same[0], worst=1.2), same[1]]
    assert untimed_verdict({"untimed": above}) == {"e8": False}
    print("ch8-7-tables.py selftest: ok")


def main(argv):
    if argv[1:] == ["selftest"]:
        selftest()
        return
    parts = read(argv[1])
    text, verdict = cut(parts)
    print("## 1. The cut\n")
    print(text)
    gone = missing_cut(parts.get("cut", []) + parts.get("avx2", []))
    print(f"\nmissing launches: {gone or 'none'}")
    outcome = "the cut becomes the default" if verdict else "the cut stays off"
    print(f"\nverdict: {'no verdict (launches missing)' if gone else outcome}\n")
    text, verdict = cap(parts)
    print("## 2. The cap\n")
    print(text)
    gone = missing_cap(parts.get("cap", []))
    print(f"\nmissing launches: {gone or 'none'}")
    outcome = "4 GiB stays the default" if verdict else "4 GiB slower beyond the margin: the PR asks"
    print(f"\nverdict: {'no verdict (launches missing)' if gone else outcome}\n")
    print("## 3. The split (4 nodes, Assigned)\n")
    print(split(parts))
    print("\n## 4. The evaluation by stage\n")
    print(stages(parts))
    print("\n## 5. Untimed: 10⁻⁸ and complex k\n")
    print(untimed(parts))
    print(f"\nverdicts: {untimed_verdict(parts)}\n")
    print("## 6. Bits\n")
    print(bits(parts))


if __name__ == "__main__":
    main(sys.argv)
