#!/usr/bin/env python3
"""tools/helmholtz/group-c-tables.py: the report tables of Helmholtz group C's runs
(docs/helmholtz/tasks/group-c.md; tools/helmholtz/group-c-runs.sh), from the outputs' directories:

    python3 tools/helmholtz/group-c-tables.py drift <out-dir>…
    python3 tools/helmholtz/group-c-tables.py selftest

drift: per case (ε, layout) and round, the evaluation seconds of each run in its launch (the harness's
"evaluate s", the slowest rank's mean over the evaluations after the first, CH4.3b2c's reading), the
ratio of the second, third and fourth run to the first, and the pages of the example's processes per
NUMA node from the sampler beside the launch (`numastat -p`, MB; the median over the samples while the
example held more than half its peak), node 0's share. Then per case the medians over the rounds.

Python 3.9 standard library only.
"""

import re
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common  # noqa: E402

_NAME = re.compile(r"^w3-200-(?P<eps>[0-9e.-]+)-(?P<layout>.+)-r(?P<round>\d+)$")


def numa_share(path):
    """(node 0 MB, node 1 MB, node 0's share) of the samples while the processes held more than half
    their largest total, medians; None without samples."""
    samples = []
    if not path.exists():
        return None
    for line in path.read_text().splitlines():
        parts = line.split()
        if len(parts) == 4 and parts[0] == "Total":
            n0, n1, total = (common.number(p, 0.0) for p in parts[1:])
            samples.append((n0, n1, total))
    if not samples:
        return None
    peak = max(t for _, _, t in samples)
    held = [s for s in samples if s[2] > peak / 2]
    n0 = statistics.median(s[0] for s in held)
    n1 = statistics.median(s[1] for s in held)
    return n0, n1, n0 / (n0 + n1) if n0 + n1 > 0 else 0.0


def evaluations(path):
    """The "evaluate s" of each run of a launch, in order."""
    return [common.number(r["evaluate s"]) for r in common.accuracy_rows(path)]


def drift(dirs):
    rows = {}
    for d in dirs:
        for md in sorted(Path(d).glob("drift/*.md")):
            m = _NAME.match(md.stem)
            if not m:
                continue
            times = evaluations(md)
            if not times:
                continue
            numa = numa_share(md.with_suffix(".numa"))
            rows.setdefault((m["eps"], m["layout"]), []).append((int(m["round"]), times, numa))
    print("| ε | layout | round | evaluate s, runs in launch order | ÷ first | node 0 MB | node 1 MB | node 0 share |")
    print("| --- | --- | ---: | --- | --- | ---: | ---: | ---: |")
    summary = []
    for (eps, layout), runs in sorted(rows.items()):
        for rnd, times, numa in sorted(runs):
            ratios = ", ".join(f"{t / times[0]:.3f}" for t in times[1:]) or "–"
            n0, n1, share = numa if numa else (None, None, None)
            print(
                f"| {eps} | {layout} | {rnd} | {', '.join(f'{t:.3f}' for t in times)} | {ratios} | "
                + (f"{n0:.0f} | {n1:.0f} | {share:.2f} |" if numa else "– | – | – |")
            )
        width = max(len(t) for _, t, _ in runs)
        med = [statistics.median(t[i] for _, t, _ in runs if len(t) > i) for i in range(width)]
        shares = [n[2] for _, _, n in runs if n]
        summary.append((eps, layout, med, statistics.median(shares) if shares else None))
    print()
    print("| ε | layout | evaluate s, medians over rounds | last ÷ first | node 0 share |")
    print("| --- | --- | --- | ---: | ---: |")
    for eps, layout, med, share in summary:
        last = med[-1] / med[0] if len(med) > 1 else float("nan")
        print(
            f"| {eps} | {layout} | {', '.join(f'{t:.3f}' for t in med)} | {last:.3f} | "
            + (f"{share:.2f} |" if share is not None else "– |")
        )


def selftest():
    import tempfile

    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp) / "x.numa"
        p.write_text(
            "## 01:00\nTotal 1.0 1.0 2.0\n## 01:01\nTotal 90.0 10.0 100.0\n## 01:02\nTotal 80.0 20.0 100.0\n"
        )
        n0, n1, share = numa_share(p)
        assert (n0, n1) == (85.0, 15.0) and abs(share - 0.85) < 1e-12
        assert numa_share(Path(tmp) / "none.numa") is None
        assert _NAME.match("w3-200-1e-6-1x40-interleave-off4-r2")["layout"] == "1x40-interleave-off4"
    print("selftest: ok")


def main(argv):
    if len(argv) < 2:
        print(__doc__)
        return 2
    stage = argv[1]
    if stage == "selftest":
        selftest()
    elif stage == "drift":
        drift(argv[2:])
    else:
        print(f"unknown stage {stage}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
