#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch8-2-tables.py: the tables of Helmholtz CH8.2's report
(tetraleaf-validate/results/helmholtz-ch8-2.md) from `tools/helmholtz/tasks/ch8-2-campaign.sh`'s outputs.

    python3 tools/helmholtz/tasks/ch8-2-tables.py <root> [<neon-dir>]
    python3 tools/helmholtz/tasks/ch8-2-tables.py gates <new-dir> <archived-dir> [<new-dir> <archived-dir>…]
    python3 tools/helmholtz/tasks/ch8-2-tables.py selftest

<root> holds `kathleen-<n>n/<part>/` (n = 1, 2, 4; parts strong, weak, cut, cap, memory, routing, counted), each file
one launch of `helmholtz_accuracy` named `<setting>-<case>.r<ranks>x<threads>.<launch>.md` (ch8-2-runs.sh); <neon-dir>,
if given, holds locust's cut launches (W3 at kD = 500, 72 × 1, the plan's question 1). Every time is the slowest rank's
last evaluation of three (`evaluate s`), the median of a setting's launches; "spread" is a setting's largest over its
smallest launch. Sections, each a Markdown table:

1. Strong scaling (timed across nodes): per case and split the evaluation at 1, 2 and 4 nodes, the efficiency 1→2 and
   1→4 (speed-up over the node ratio), the build;
2. The evaluation by stage: per case at 40 × 1 the busiest rank's level-call compute net of the diagonal form's
   barriers, the measured compute's max over mean, the rest of the evaluation (exchanges, waits) and the build's parts
   that grow with the ranks (medians of the two launches); and the `Global` rows: from the first launch's "Work model per
   rank", per rank the modelled compute and the modelled seconds of the rows no block holds (the mean, the busiest rank's
   by the model, the `Global` rows' mean, least and largest, their share of the busiest rank's and of all);
3. Weak scaling: W1 at about 12,400 points per rank and W3 at 1.25 × 10⁴ per rank, 1, 2, 4 nodes;
4. Memory per rank and per node (sampled, not timed; and the counted, oversubscribed launches);
5. The work-weighted cut (the reading: the busiest net compute at least 2 % lower on every class, workload and node
   count, the evaluation not slower beyond the spread), with the `Global` rows and per-call terms' spread against 2 % of
   the busiest rank's modelled compute (CH8.1c's reading);
6. The byte cap (the reading: keep 1 GiB unless a larger setting's evaluation is lower by more than max(2 %, the larger
   spread) with the node's peak Pss at most 96 GB), with the exchange's and the top's buffers per node;
7. The routing: the direct exchange against the tree (traffic and time);
8. Bits: every case's checksums over every launch, per machine class.

`gates` compares our rows of `helmholtz_fmm3d compare` outputs (`tools/fmm3d/run.sh`'s `helmholtz-<case>.md`) in each
<new-dir> with the same file in its <archived-dir> (the earlier gates' runs): φ, ∇φ and the checksum per ε, and lists
FMM3D's failed calls in both.

Python 3.9 standard library only; imports `common.py`.
"""

import re
import statistics
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import common  # noqa: E402

_NAME = re.compile(
    r"^(?P<setting>[a-z0-9]+)-(?P<case>[a-z0-9]+)\.r(?P<ranks>\d+)x(?P<threads>\d+)\.(?P<launch>\d+)\.md$"
)
CASES = {
    "w1k100": "W1 kD = 100",
    "w1k250": "W1 kD = 250",
    "w1k354": "W1 kD = 354",
    "w1k500": "W1 kD = 500",
    "w1k1000": "W1 kD = 1000",
    "w3hk500": "W3 kD = 500, N = 0.5 M",
    "w3k500": "W3 kD = 500, N = 1 M",
    "w3dk500": "W3 kD = 500, N = 2 M",
}
# CH8.1d's checksums on Kathleen (its report), by case: the same settings, so the same bits.
CH8_1D = {"w1k500": "43c84381e23db8ea", "w1k1000": "674f1ef4da0032c2", "w3k500": "90a8b29d243bb93b"}
NODE_GB = 192.0
LEAST_GAIN = 0.02


def launch(path):
    """One output's values, or None (a file of another name, or a launch without its tables)."""
    match = _NAME.match(path.name)
    if not match:
        return None
    found = common.tables(path)
    work = common.find_table(found, heading="Work model")
    top = common.find_table(found, heading="Top and stores per rank and node")
    build = common.find_table(found, heading="Build")
    first = common.find_table(found, first="Workload")
    if not (work and work.rows and top and top.rows and build and build.rows and first and first.rows):
        return None
    w, t, b = work.rows[0], top.rows[0], build.rows[0]
    number = common.number
    return {
        "path": path,
        "setting": match["setting"],
        "case": match["case"],
        "ranks": int(match["ranks"]),
        "threads": int(match["threads"]),
        "launch": int(match["launch"]),
        "nodes": int(number(t["nodes"], 0)),
        "per_node": int(number(t["ranks per node"], 0)),
        "p2p": first.rows[0].get("P2P", ""),
        "evaluate": number(w["evaluate s"]),
        "checksum": w["checksum"],
        "net_max": number(w["net max s"]),
        "measured_imbalance": number(w["measured max / mean"]),
        "net_imbalance": number(w["net max / mean"]),
        "modelled_imbalance": number(w["modelled max / mean, model"]),
        "cut": w["cut"],
        "global_max": number(w.get("global modelled s max")),
        "fixed_spread": number(w.get("global + per-call spread s")),
        "per_call_max": number(w.get("per-call s max")),
        "modelled_max": number(w.get("modelled max s")),
        "routing": w.get("routing", "–"),
        "build": number(b["build s"]),
        "build_parts": {k: number(v) for k, v in b.items() if k.endswith(" s")},
        "top_boxes": number(t["top boxes"]),
        "top_rank": number(t["top MiB rank max"]),
        "top_node": number(t["top MiB node max"]),
        "stores_rank": number(t["stores MiB rank max"]),
        "stores_node": number(t["stores MiB node max"]),
        "pss": number(t["Pss peak GB"]),
        "threshold": t.get("top threshold", "–"),
        "exchange": number(t.get("exchange MiB received")),
        "messages": number(t.get("exchange messages received")),
        "buffers_rank": number(t.get("exchange buffers MiB rank max")),
        "buffers_node": number(t.get("exchange buffers MiB node max")),
    }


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


def group(launches, *keys):
    out = defaultdict(list)
    for v in launches:
        out[tuple(v[k] for k in keys)].append(v)
    return out


def median(values):
    values = [v for v in values if v is not None]
    return statistics.median(values) if values else None


def spread(values):
    values = [v for v in values if v]
    return max(values) / min(values) - 1 if values else None


def f(value, digits=3):
    return "–" if value is None else f"{value:.{digits}f}"


def pct(value):
    return "–" if value is None else f"{100 * value:.1f} %"


def split_name(v):
    return f"{v['per_node']} × {v['threads']}"


def table(header, rows):
    lines = ["| " + " | ".join(header) + " |", "| " + " | ".join("---" for _ in header) + " |"]
    lines += ["| " + " | ".join(str(c) for c in row) + " |" for row in rows]
    return "\n".join(lines)


def strong(parts):
    rows = []
    by = group(parts.get("strong", []), "case", "per_node", "threads")
    for (case, per_node, threads), launches in sorted(by.items(), key=lambda kv: (kv[0][0], -kv[0][1])):
        nodes = group(launches, "nodes")
        t = {n: median(v["evaluate"] for v in nodes.get((n,), [])) for n in (1, 2, 4)}
        b = {n: median(v["build"] for v in nodes.get((n,), [])) for n in (1, 2, 4)}
        e2 = t[1] / (2 * t[2]) if t[1] and t[2] else None
        e4 = t[1] / (4 * t[4]) if t[1] and t[4] else None
        rows.append(
            [CASES.get(case, case), f"{per_node} × {threads}"]
            + [f(t[n]) for n in (1, 2, 4)]
            + [f(e2), f(e4)]
            + [f(b[n]) for n in (1, 2, 4)]
            + [", ".join(pct(spread([v["evaluate"] for v in nodes.get((n,), [])])) for n in (1, 2, 4))]
        )
    return table(
        ["case", "split per node", "1 node s", "2 nodes s", "4 nodes s", "eff. 1→2", "eff. 1→4", "build 1 s",
         "build 2 s", "build 4 s", "spread at 1, 2, 4"],
        rows,
    )


def stages(parts):
    rows = []
    launches = [v for v in parts.get("strong", []) if v["threads"] == 1]
    for (case, nodes), group_ in sorted(group(launches, "case", "nodes").items()):
        evaluate = median(v["evaluate"] for v in group_)
        net = median(v["net_max"] for v in group_)
        parts_ = ["octree s", "routes s", "plan s", "evaluator s"]
        build = {p: median(v["build_parts"].get(p) for v in group_) for p in parts_}
        rows.append(
            [CASES.get(case, case), nodes, group_[0]["ranks"], f(evaluate), f(net),
             f(median(v["net_imbalance"] for v in group_)), f(evaluate - net if evaluate and net else None),
             pct((evaluate - net) / evaluate if evaluate and net else None)]
            + [f(build[p]) for p in parts_]
            + [f(median(v["build"] for v in group_))]
        )
    return table(
        ["case", "nodes", "ranks", "evaluate s", "busiest net compute s", "net max / mean", "rest s", "rest share",
         "octree s", "routes s", "plan s", "evaluator s", "build s"],
        rows,
    )


def global_rows(parts):
    rows = []
    launches = [v for v in parts.get("strong", []) if v["threads"] == 1 and v["launch"] == 1]
    for v in sorted(launches, key=lambda v: (v["case"], v["nodes"])):
        table_ = common.find_table(common.tables(v["path"]), heading="Work model per rank")
        ranks = [(common.number(r["modelled s"]), common.number(r["global modelled s"])) for r in table_.rows]
        modelled = [m for m, _ in ranks]
        rest = [g for _, g in ranks]
        busiest = max(ranks)
        rows.append([CASES.get(v["case"], v["case"]), v["nodes"], len(ranks), f(statistics.mean(modelled)),
                     f(busiest[0]), f(statistics.mean(rest)), f(min(rest)), f(max(rest)),
                     pct(busiest[1] / busiest[0]), pct(sum(rest) / sum(modelled))])
    return table(["case", "nodes", "ranks", "modelled mean s", "modelled max s", "Global mean s", "Global min s",
                  "Global max s", "Global / busiest", "Global / all"], rows)


def gates(pairs):
    rows, failed = [], []
    total = same = 0
    for new, old in pairs:
        for path in sorted(Path(new).glob("helmholtz-*.md")):
            archived = Path(old) / path.name
            ours = {r.eps: r for r in common.compare_rows(path) if r.code.startswith("ours")}
            before = {r.eps: r for r in common.compare_rows(archived) if r.code.startswith("ours")} \
                if archived.exists() else {}
            for name, file_ in (("now", path), ("gate", archived)):
                if file_.exists():
                    failed += [(path.name, name, r.eps, r.code) for r in common.compare_rows(file_)
                               if not r.code.startswith("ours") and "failed" in r.row.get("run s", "")]
            for eps, b in before.items():
                total += 1
                a = ours.get(eps)
                ok = a is not None and (a.phi, a.grad, a.checksum) == (b.phi, b.grad, b.checksum)
                same += ok
                if not ok:
                    rows.append([path.name, eps, a and a.checksum, b.checksum])
    text = f"our rows: {total}, identical to the gate's: {same}\n"
    if rows:
        text += table(["file", "ε", "checksum now", "at the gate"], rows) + "\n"
    text += "FMM3D's failed calls: " + ("; ".join(" ".join(x) for x in failed) or "none")
    return text


def weak(parts):
    series = {
        "W1, ~12,400 points per rank": {1: "w1k250", 2: "w1k354", 4: "w1k500"},
        "W3 kD = 500, 1.25 × 10⁴ points per rank": {1: "w3hk500", 2: "w3k500", 4: "w3dk500"},
    }
    pool = [v for v in parts.get("weak", []) + parts.get("strong", []) if v["threads"] == 1 and v["setting"] == "base"]
    rows = []
    for name, cases in series.items():
        t = {}
        for n, case in cases.items():
            t[n] = median(v["evaluate"] for v in pool if v["case"] == case and v["nodes"] == n)
        rows.append([name] + [f(t[n]) for n in (1, 2, 4)] + [f(t[1] / t[4] if t[1] and t[4] else None)])
    return table(["series", "1 node s", "2 nodes s", "4 nodes s", "1 → 4 (1 is perfect)"], rows)


def memory(parts):
    rows = []
    for part in ("memory", "counted"):
        for v in sorted(parts.get(part, []), key=lambda v: (v["case"], v["setting"], v["ranks"])):
            rows.append(
                [part, CASES.get(v["case"], v["case"]), v["setting"], v["nodes"], v["ranks"], v["per_node"],
                 f(v["pss"]), f(v["stores_rank"], 1), f(v["stores_node"], 1), f(v["top_rank"], 1),
                 f(v["top_node"], 1), f(v["buffers_rank"], 1), f(v["buffers_node"], 1), v["threshold"],
                 int(v["top_boxes"] or 0), v["checksum"]]
            )
    return table(
        ["part", "case", "setting", "nodes", "ranks", "per node", "Pss peak GB", "stores MiB rank", "stores MiB node",
         "top MiB rank", "top MiB node", "exchange buffers MiB rank", "exchange buffers MiB node", "threshold",
         "R boxes", "checksum"],
        rows,
    )


def cut(parts, neon=()):
    rows, verdicts = [], []
    launches = list(parts.get("cut", [])) + list(neon)
    cut_on = {"base": False, "cuton": True, "avx2": False, "avx2on": True}
    for (case, nodes, p2p), group_ in sorted(group(launches, "case", "nodes", "p2p").items()):
        off = [v for v in group_ if not cut_on.get(v["setting"], False)]
        on = [v for v in group_ if cut_on.get(v["setting"], False)]
        if not off or not on:
            continue
        n_off, n_on = median(v["net_max"] for v in off), median(v["net_max"] for v in on)
        e_off, e_on = median(v["evaluate"] for v in off), median(v["evaluate"] for v in on)
        s = max(spread([v["evaluate"] for v in off]) or 0, spread([v["evaluate"] for v in on]) or 0)
        gain = 1 - n_on / n_off
        passed = gain >= LEAST_GAIN and e_on <= e_off * (1 + s)
        verdicts.append(passed)
        fixed = max((v["fixed_spread"] or 0) / (v["modelled_max"] or 1) for v in group_)
        rows.append(
            [CASES.get(case, case), nodes, p2p, f(n_off, 4), f(n_on, 4), pct(gain), f(e_off), f(e_on),
             f(e_on / e_off, 4), pct(s), "/".join(sorted({v["cut"] for v in on})),
             f(median(v["net_imbalance"] for v in off)), f(median(v["net_imbalance"] for v in on)), pct(fixed),
             "pass" if passed else "fail"]
        )
    text = table(
        ["case", "nodes", "P2P", "busiest net s off", "on", "gain", "evaluate s off", "on", "on / off", "spread",
         "cut", "net max/mean off", "on", "Global + per-call spread / busiest modelled", "reading"],
        rows,
    )
    return text, (all(verdicts) if verdicts else None)


def cap(parts):
    rows = []
    timed = group(parts.get("cap", []), "case", "nodes")
    sampled = group(parts.get("memory", []), "case", "nodes", "setting")
    names = {"base": "mem", "cap4096": "mem4096", "capoff": "memoff"}
    for (case, nodes), group_ in sorted(timed.items()):
        by = group(group_, "setting")
        t = {s: median(v["evaluate"] for v in by.get((s,), [])) for s in names}
        sp = {s: spread([v["evaluate"] for v in by.get((s,), [])]) for s in names}
        for s in names:
            mem = sampled.get((case, nodes, names[s]), [])
            m = mem[0] if mem else {}
            gain = 1 - t[s] / t["base"] if t[s] and t["base"] else None
            bound = max(LEAST_GAIN, sp[s] or 0, sp["base"] or 0)
            # The plan's bound holds on every memory run of the setting (both node counts, both cases).
            pss = m.get("pss")
            worst = max((v["pss"] or 0 for (c, n, st), vs in sampled.items() if st == names[s] for v in vs),
                        default=None)
            raise_ = s != "base" and gain is not None and gain > bound and worst is not None and worst <= NODE_GB / 2
            rows.append(
                [CASES.get(case, case), nodes, s, f(t[s]), pct(sp[s]), pct(gain) if s != "base" else "–",
                 f(pss), f(m.get("top_node"), 1), f(m.get("buffers_node"), 1), f(m.get("exchange"), 1),
                 m.get("threshold", "–"), "raise" if raise_ else ("keep" if s != "base" else "–")]
            )
    return table(
        ["case", "nodes", "setting", "evaluate s", "spread", "faster than 1 GiB by", "Pss peak GB", "top MiB node",
         "exchange buffers MiB node", "exchange MiB received (all ranks)", "threshold", "reading"],
        rows,
    )


def routing(parts):
    rows = []
    for v in sorted(parts.get("routing", []), key=lambda v: v["setting"]):
        rows.append([CASES.get(v["case"], v["case"]), v["ranks"], v["routing"], f(v["evaluate"]),
                     f(v["exchange"], 1), int(v["messages"] or 0), f(v["buffers_rank"], 1), v["checksum"]])
    return table(["case", "ranks", "routing", "evaluate s", "exchange MiB received (all ranks)", "messages received",
                  "values moved MiB rank max", "checksum"], rows)


def bits(parts, neon=()):
    rows = []
    every = [v for vs in parts.values() for v in vs] + list(neon)
    # One class per row: each class has its own leaf sizes and kernels, so its own bits. CH8.1d's checksums are
    # AVX-512's (Kathleen's default class).
    for (case, p2p), group_ in sorted(group(every, "case", "p2p").items()):
        sums = sorted({v["checksum"] for v in group_})
        expected = CH8_1D.get(case) if p2p not in ("neon", "avx2") else None
        ok = len(sums) == 1 and (expected is None or sums == [expected])
        rows.append([CASES.get(case, case), p2p, len(group_), ", ".join(sums), expected or "–",
                     "same" if ok else "DIFFER"])
    return table(["case", "P2P", "launches", "checksums", "CH8.1d's", "bits"], rows)


def selftest():
    assert _NAME.match("cuton-w3k500.r80x1.2.md")["setting"] == "cuton"
    assert _NAME.match("base-w1k1000.r16x10.1.md")["threads"] == "10"
    assert _NAME.match("env.txt") is None
    assert spread([1.0, 1.1]) - 0.1 < 1e-12 and median([3.0, 1.0, None]) == 2.0
    a = {"case": "w1k500", "nodes": 2, "p2p": "avx512", "setting": "base", "net_max": 1.0, "evaluate": 1.5,
         "fixed_spread": 0.001, "modelled_max": 1.2, "cut": "off", "net_imbalance": 1.2}
    b = dict(a, setting="cuton", net_max=0.97, evaluate=1.49, cut="recut", net_imbalance=1.15)
    _, verdict = cut({"cut": [a, b]})
    assert verdict is True
    _, verdict = cut({"cut": [a, dict(b, net_max=0.99)]})
    assert verdict is False
    print("ch8-2-tables.py selftest: ok")


def main(argv):
    if argv[1:] == ["selftest"]:
        selftest()
        return
    if argv[1:2] == ["gates"]:
        print(gates(list(zip(argv[2::2], argv[3::2]))))
        return
    root = argv[1]
    parts = read(root)
    neon = []
    if len(argv) > 2:
        for path in sorted(Path(argv[2]).glob("*.md")):
            v = launch(path)
            if v is not None:
                neon.append(v)
    print("## 1. Strong scaling\n")
    print(strong(parts))
    print("\n## 2. The evaluation by stage (40 × 1)\n")
    print(stages(parts))
    print("\n### The `Global` rows (40 × 1, the first launch)\n")
    print(global_rows(parts))
    print("\n## 3. Weak scaling\n")
    print(weak(parts))
    print("\n## 4. Memory per rank and per node\n")
    print(memory(parts))
    text, verdict = cut(parts, neon)
    print("\n## 5. The work-weighted cut\n")
    print(text)
    print(f"\nThe reading: {'on' if verdict else 'off' if verdict is not None else 'not run'}")
    print("\n## 6. The byte cap\n")
    print(cap(parts))
    print("\n## 7. The routing\n")
    print(routing(parts))
    print("\n## 8. Bits\n")
    print(bits(parts, neon))


if __name__ == "__main__":
    main(sys.argv)
