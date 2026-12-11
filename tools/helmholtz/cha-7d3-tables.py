#!/usr/bin/env python3
"""tools/helmholtz/cha-7d3-tables.py: the tables of Helmholtz CHA.7d3's report
(tetraleaf-validate/results/helmholtz-cha-7d3.md) from `tools/helmholtz/cha-7d3-runs.sh`'s outputs.

    python3 tools/helmholtz/cha-7d3-tables.py <out-dir>…

1. and 2. CHA.7d2's tables (`cha-7d2-tables.py`: "The model per case" and "Per kind"), over every `ver-*` and
   `fit-*` output of the directories, each directory a launch;
3. "Per class and layout": over the `ver-*` outputs, per cost class (`common.cost_class`: x86, AVX2, NEON) and
   ranks, the cases and launches, the largest deviation of a rank's modelled compute from its measured compute
   net of the barriers, the largest |modelled − measured| of the max over mean, and the cases within the plan's
   reading (every rank within 10 %, the max over mean within 0.05) of all.

Python 3.9 standard library only; imports `common.py`.
"""

import importlib.util
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import common  # noqa: E402

_spec = importlib.util.spec_from_file_location("cha_7d2_tables", HERE / "cha-7d2-tables.py")
base = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(base)


def main(dirs):
    base.main(dirs)
    summary = defaultdict(lambda: [0.0, 0.0, 0, 0, set()])
    for d in dirs:
        for path in sorted(Path(d).glob("ver-*.md")):
            got = base.case_rows(path)
            if got is None:
                continue
            _found, row, _per_rank, _work = got
            key = (common.cost_class(path), common.rank_threads(row))
            measured = common.number(row["net max / mean"])
            modelled = common.number(row["modelled max / mean, model"])
            deviation = common.number(row["deviation, model"])
            entry = summary[key]
            entry[0] = max(entry[0], deviation)
            entry[1] = max(entry[1], abs(modelled - measured))
            entry[2] += deviation <= 0.10 and abs(measured - modelled) <= 0.05
            entry[3] += 1
            entry[4].add(base.stage(path))
    print()
    print("## Per class and layout")
    print()
    print("| class | ranks | cases | launches | largest deviation | largest max / mean difference | within target |")
    print("| --- | ---: | --- | ---: | ---: | ---: | ---: |")
    for (cls, ranks), (dev, mm, ok, n, stages) in sorted(summary.items()):
        print(f"| {cls} | {ranks} | {', '.join(sorted(stages))} | {n} | {dev:.3f} | {mm:.3f} | {ok} of {n} |")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    main(sys.argv[1:])
