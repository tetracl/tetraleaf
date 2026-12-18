#!/usr/bin/env python3
"""tools/helmholtz/cha-7d2-tables.py: the tables of Helmholtz CHA.7d2's report
(tetraleaf-validate/results/helmholtz-cha-7d2.md) from `tools/helmholtz/tasks/cha-7d2-runs.sh`'s outputs.

    python3 tools/helmholtz/cha-7d2-tables.py <out-dir>…

For every `ver-*` and `fit-*` output of the directories (each a `helmholtz_accuracy --work --levels` launch):

1. "The model per case": the machine class, ranks, stage, the busiest rank's compute net of the diagonal
   form's barriers, the measured and modelled max over mean, the model's largest deviation from a rank's
   net compute, the model over the measured summed over the ranks, and the reading of the plan (within
   target: every rank within 10 %, the max over mean within 0.05);
2. "Per kind": per case and kind the model's seconds over the measured, summed over the ranks (M2L net of
   the barriers), and over the ranks the smallest and largest of the per-rank ratio ("Work model per rank").

Python 3.9 standard library only; imports `common.py`.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common  # noqa: E402

KINDS = ["P2M", "M2M", "M2L", "P2L", "L2L", "L2P", "M2P", "P2P"]


def case_rows(path):
    found = common.tables(path)
    model = common.find_table(found, "Work model")
    per_rank = common.find_table(found, "Work model per rank")
    work = common.find_table(found, "Work per level and kind")
    if model is None or not model.rows or "deviation, model" not in model.header:
        return None
    row = model.rows[0]
    return found, row, per_rank, work


def stage(path):
    return Path(path).name.split(".")[0]


def main(dirs):
    paths = sorted(p for d in dirs for p in Path(d).glob("*.md") if p.name.startswith(("ver-", "fit-")))
    print("## The model per case")
    print()
    print(
        "| class | ranks | stage | net max s | measured max / mean | modelled max / mean | deviation | "
        "modelled / measured | within target |"
    )
    print("| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | --- |")
    kinds_out = []
    for path in paths:
        got = case_rows(path)
        if got is None:
            continue
        found, row, per_rank, work = got
        cls = common.machine_class(path)
        if "--p2p avx2" in Path(path).with_suffix(".err").read_text(encoding="utf-8", errors="replace"):
            cls = "x86 (AVX2)"
        ranks = common.rank_threads(row)
        measured = common.number(row["net max / mean"])
        modelled = common.number(row["modelled max / mean, model"])
        deviation = common.number(row["deviation, model"])
        ratio = common.number(row["modelled / measured, model"])
        ok = deviation <= 0.10 and abs(measured - modelled) <= 0.05
        print(
            f"| {cls} | {ranks} | {stage(path)} | {common.number(row['net max s']):.4f} | {measured:.3f} "
            f"| {modelled:.3f} | {deviation:.3f} | {ratio:.3f} | {'yes' if ok else 'no'} |"
        )
        # Per kind: summed over the ranks from "Work per level and kind", the spread from per rank
        # (outputs before the binary of c4989cc9 lack the model's columns there: no row).
        if "modelled s" not in work.header:
            continue
        sums = {k: [0.0, 0.0] for k in KINDS}
        for r in work.rows:
            k = r["kind"]
            seconds = common.number(r["seconds"], 0.0)
            if k == "M2L":
                seconds -= common.number(r["barriers s"], 0.0)
            sums[k][0] += seconds
            sums[k][1] += common.number(r["modelled s"], 0.0)
        spread = {k: [] for k in KINDS}
        if per_rank is not None:
            for r in per_rank.rows:
                for k in KINDS:
                    # The table's fifth column is the setting "M2L": the kind's is "M2L (2)".
                    v = common.number(r["M2L (2)" if k == "M2L" else k])
                    if v is not None:
                        spread[k].append(v)
        cells = []
        for k in KINDS:
            m, f = sums[k]
            if m <= 0 and f <= 0:
                cells.append("–")
                continue
            if f <= 0:
                # Calls timed on levels whose leaves hold no points of the kind's count.
                cells.append(f"uncounted {m:.4f} s")
                continue
            total = f"{f / m:.2f}" if m > 0 else "∞"
            s = spread[k]
            s = [v for v in s if v > 0]
            cells.append(f"{total} ({min(s):.2f}–{max(s):.2f})" if s else total)
        kinds_out.append(f"| {cls} | {ranks} | {stage(path)} | " + " | ".join(cells) + " |")
    print()
    print("## Per kind")
    print()
    print("| class | ranks | stage | " + " | ".join(KINDS) + " |")
    print("| --- | ---: | --- | " + " | ".join("---:" for _ in KINDS) + " |")
    for line in kinds_out:
        print(line)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    main(sys.argv[1:])
