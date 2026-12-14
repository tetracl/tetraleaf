#!/usr/bin/env python3
"""tools/helmholtz/ch8-6-tables.py: the tables of Helmholtz CH8.6b's report
(tetraleaf-validate/results/helmholtz-ch8-6.md) from `tools/helmholtz/ch8-6-campaign.sh`'s outputs.

    python3 tools/helmholtz/ch8-6-tables.py <root>
    python3 tools/helmholtz/ch8-6-tables.py selftest

<root> holds `kathleen-<n>n/<part>/` (n = 1, 2, 4; parts strong, split, avx2), each file one launch of
`helmholtz_accuracy` named `<setting>-<case>.r<ranks>x<threads>.<launch>.md` (ch8-6-runs.sh; settings shared,
assigned, avx2s, avx2a). The launches are read by ch8-2-tables.py's `launch` (the same harness output), with the
"Work model" table's columns of CH8.6b added (`global locals`, `boxes left`, `locals copied`). Every time is the
slowest rank's last evaluation of three (`evaluate s`); a setting's time is the median of its launches and its spread
the largest over the smallest. Sections, each a Markdown table:

1. The reading (the plan's question 3, fixed before the runs): per case, node count, split and class, `Assigned`
   against `Shared`: the change of the evaluation and the margin max(2 %, the larger of the two settings' spreads);
   `Assigned` becomes the default if at 4 × 40 it is lower by more than the margin on every case and class run, and at
   1 and 2 nodes no slower beyond it;
2. Strong scaling of both settings at 40 × 1: the evaluation at 1, 2, 4 nodes and the efficiency 1→2, 1→4;
3. The evaluation by stage: the busiest rank's level-call compute net of the barriers, its max over mean, the rest of
   the evaluation (exchanges, the copies' waits), the build and its plan part, per setting (medians);
4. The `Global` rows: from each setting's first launch's "Work model per rank", the busiest rank's modelled compute,
   the `Global` rows' mean, least and largest, their share of the busiest rank's, and the boxes left and the locals
   copied per evaluation (summed over the ranks);
5. Bits: every case's checksums over every launch of its class (settings, node counts, splits), AVX-512's against
   CH8.1d's (and so CH8.2's).

Python 3.9 standard library only; imports `common.py` and ch8-2-tables.py (its launch reader and helpers).
"""

import importlib.util
import statistics
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import common  # noqa: E402

_SPEC = importlib.util.spec_from_file_location("ch8_2_tables", HERE / "ch8-2-tables.py")
ch82 = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(ch82)

CASES = ch82.CASES
CH8_1D = ch82.CH8_1D
LEAST_GAIN = 0.02
ASSIGNED = {"shared": False, "assigned": True, "avx2s": False, "avx2a": True}
f, pct, table, median, spread, group = ch82.f, ch82.pct, ch82.table, ch82.median, ch82.spread, ch82.group


def launch(path):
    """One output's values (ch8-2-tables.py's) with the assignment and its counts, or None."""
    values = ch82.launch(path)
    if values is None:
        return None
    work = common.find_table(common.tables(path), heading="Work model")
    row = work.rows[0]
    values["assignment"] = row.get("global locals", "–")
    values["left"] = int(common.number(row.get("boxes left"), 0))
    values["copied"] = int(common.number(row.get("locals copied"), 0))
    values["plan"] = values["build_parts"].get("plan s")
    values["assigned"] = ASSIGNED.get(values["setting"], False)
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


def every(parts):
    return [v for launches in parts.values() for v in launches]


def reading(parts):
    """The rows of the reading and the verdict (True: `Assigned` becomes the default)."""
    rows, verdict = [], True
    at_four = False
    keys = ("case", "nodes", "per_node", "threads", "p2p")
    for (case, nodes, per_node, threads, p2p), launches in sorted(group(every(parts), *keys).items()):
        shared = [v["evaluate"] for v in launches if not v["assigned"]]
        assigned = [v["evaluate"] for v in launches if v["assigned"]]
        if not shared or not assigned:
            continue
        t_s, t_a = median(shared), median(assigned)
        margin = max(LEAST_GAIN, spread(shared) or 0, spread(assigned) or 0)
        change = t_a / t_s - 1
        if nodes == 4 and per_node == 40:
            at_four = True
            ok = change < -margin
        else:
            ok = change <= margin
        verdict = verdict and ok
        rows.append([CASES.get(case, case), nodes, f"{per_node} × {threads}", p2p or "–", f(t_s), f(t_a),
                     pct(change), pct(margin), "pass" if ok else "fail",
                     "required" if nodes == 4 and per_node == 40 else "no slower"])
    verdict = verdict and at_four
    header = ["case", "nodes", "split per node", "P2P", "Shared s", "Assigned s", "change", "margin", "verdict",
              "condition"]
    return table(header, rows), verdict


def strong(parts):
    rows = []
    launches = [v for v in parts.get("strong", []) if v["threads"] == 1]
    for (case, assigned), group_ in sorted(group(launches, "case", "assigned").items()):
        nodes = group(group_, "nodes")
        t = {n: median(v["evaluate"] for v in nodes.get((n,), [])) for n in (1, 2, 4)}
        e2 = t[1] / (2 * t[2]) if t[1] and t[2] else None
        e4 = t[1] / (4 * t[4]) if t[1] and t[4] else None
        rows.append([CASES.get(case, case), "Assigned" if assigned else "Shared"] + [f(t[n]) for n in (1, 2, 4)]
                    + [f(e2), f(e4)])
    return table(["case", "setting", "1 node s", "2 nodes s", "4 nodes s", "eff. 1→2", "eff. 1→4"], rows)


def stages(parts):
    rows = []
    launches = [v for v in every(parts) if v["part"] in ("strong", "split")]
    keys = ("case", "nodes", "per_node", "threads", "assigned")
    for (case, nodes, per_node, threads, assigned), group_ in sorted(group(launches, *keys).items()):
        evaluate = median(v["evaluate"] for v in group_)
        net = median(v["net_max"] for v in group_)
        rows.append([CASES.get(case, case), nodes, f"{per_node} × {threads}", "Assigned" if assigned else "Shared",
                     f(evaluate), f(net), f(median(v["net_imbalance"] for v in group_)),
                     f(evaluate - net if evaluate and net else None), f(median(v["global_max"] for v in group_)),
                     f(median(v["modelled_max"] for v in group_)), f(median(v["build"] for v in group_)),
                     f(median(v["plan"] for v in group_))])
    return table(["case", "nodes", "split per node", "setting", "evaluate s", "busiest net compute s",
                  "net max / mean", "rest s", "Global modelled s max", "modelled max s", "build s", "plan s"], rows)


def global_rows(parts):
    rows = []
    launches = [v for v in every(parts) if v["launch"] == 1]
    for v in sorted(launches, key=lambda v: (v["case"], v["part"], v["nodes"], v["assigned"])):
        table_ = common.find_table(common.tables(v["path"]), heading="Work model per rank")
        ranks = [(common.number(r["modelled s"]), common.number(r["global modelled s"])) for r in table_.rows]
        modelled = [m for m, _ in ranks]
        rest = [g for _, g in ranks]
        busiest = max(ranks)
        rows.append([CASES.get(v["case"], v["case"]), v["part"], v["nodes"], len(ranks),
                     "Assigned" if v["assigned"] else "Shared", f(statistics.mean(modelled)), f(busiest[0]),
                     f(statistics.mean(rest)), f(min(rest)), f(max(rest)), pct(busiest[1] / busiest[0]),
                     v["left"], v["copied"]])
    return table(["case", "part", "nodes", "ranks", "setting", "modelled mean s", "modelled max s", "Global mean s",
                  "Global min s", "Global max s", "Global / busiest", "boxes left", "locals copied"], rows)


def bits(parts):
    rows = []
    for (case, p2p), launches in sorted(group(every(parts), "case", "p2p").items()):
        sums = sorted({v["checksum"] for v in launches})
        expected = CH8_1D.get(case) if p2p not in ("neon", "avx2") else None
        same = len(sums) == 1 and (expected is None or sums[0] == expected)
        rows.append([CASES.get(case, case), p2p or "–", len(launches), ", ".join(sums), expected or "–",
                     "same" if same else "DIFFER"])
    return table(["case", "P2P", "launches", "checksums", "CH8.1d's", "bits"], rows)


def selftest():
    base = {"case": "w1k500", "nodes": 4, "per_node": 40, "threads": 1, "p2p": "avx512", "part": "strong"}
    shared = [dict(base, assigned=False, evaluate=e) for e in (1.00, 1.01)]
    faster = [dict(base, assigned=True, evaluate=e) for e in (0.90, 0.91)]
    _, verdict = reading({"strong": shared + faster})
    assert verdict is True
    close = [dict(base, assigned=True, evaluate=e) for e in (0.99, 0.995)]
    _, verdict = reading({"strong": shared + close})
    assert verdict is False
    # At 2 nodes slower beyond the margin fails; within it passes.
    two = dict(base, nodes=2)
    slow = [dict(two, assigned=False, evaluate=1.0), dict(two, assigned=True, evaluate=1.05)]
    _, verdict = reading({"strong": shared + faster + slow})
    assert verdict is False
    near = [dict(two, assigned=False, evaluate=1.0), dict(two, assigned=True, evaluate=1.01)]
    _, verdict = reading({"strong": shared + faster + near})
    assert verdict is True
    # Without a 4 × 40 row there is no verdict for the default.
    _, verdict = reading({"strong": near})
    assert verdict is False
    print("ch8-6-tables.py selftest: ok")


def main(argv):
    if argv[1:] == ["selftest"]:
        selftest()
        return
    parts = read(argv[1])
    text, verdict = reading(parts)
    print("## 1. The reading\n")
    print(text)
    print(f"\nverdict: {'Assigned becomes the default' if verdict else 'Assigned stays opt-in'}\n")
    print("## 2. Strong scaling (40 × 1)\n")
    print(strong(parts))
    print("\n## 3. The evaluation by stage\n")
    print(stages(parts))
    print("\n## 4. The Global rows\n")
    print(global_rows(parts))
    print("\n## 5. Bits\n")
    print(bits(parts))


if __name__ == "__main__":
    main(sys.argv)
