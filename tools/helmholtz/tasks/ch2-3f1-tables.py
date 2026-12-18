#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch2-3f1-tables.py: the tables of Helmholtz CH2.3f1's report
(tetraleaf-validate/results/helmholtz-ch2-3f1.md), what Yukawa's degree term compensates and the
levels under Auto per machine class, from the outputs of tools/helmholtz/tasks/ch2-3f1-runs.sh (one
directory per class, its launch names ending with the class):

    python3 tools/helmholtz/tasks/ch2-3f1-tables.py m24 <dir>
    python3 tools/helmholtz/tasks/ch2-3f1-tables.py study <dir> [m24|rescan|rescan2]
    python3 tools/helmholtz/tasks/ch2-3f1-tables.py classes <dir>…
    python3 tools/helmholtz/tasks/ch2-3f1-tables.py rescans <dir>…
    python3 tools/helmholtz/tasks/ch2-3f1-tables.py selftest

- `m24`: per κD and ε, the worst box of ∇φ over ε and the relative ℓ2 of ∇φ over every target over
  ε, for each M24 setting (Rotation, PlaneWave and Auto under the plateau and the default; the
  plateau with a level's M2L left out, where the ℓ2 is that level's part of the field, the run's
  error less the plateau's being negligible beside it).
- `study`: the launches with `--study levels` and `--raise-by` (`m24-*-raise-*`, `rescan-*` or
  `rescan2-*`):
  per launch each level's share of ∇φ's Σ|e|², and the run rows (each level raised to the rule's
  degree at ε/1000, every level raised, the binding level raised by d), with their degrees, worst
  ∇φ box and ℓ2 over ε; and the smallest raise d that brings the worst box within 100 ε and the ℓ2
  within ε.
- `rescans`: the rescans (`rescan-*`, `rescan2-*`) side by side, one column per directory (class): per
  case the run's worst ∇φ box and ℓ2 over ε, the binding level and its M2L, the smallest raise.
- `classes`: per tree, κD and rule, over the six ε, the largest worst box and ℓ2 of ∇φ over ε (each
  with its ε) and of φ (review 2026-12-03, A17: potentials only), one column group per directory (class); the cases
  above ε or, at κD ≤ 500, above §9.1's bound of 100 ε.

Python 3.9 standard library only; on tools/helmholtz/common.py.
"""
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

BOUND = 100.0
RULES = {"plateau": "plateau", "default": "default"}


def run_rows(path):
    """Every run row of a `helmholtz_boxes` output (the nine-cell rows of its first table, whose
    first cell names the run: `ε = …`, `level l at p …`, `every level raised …`), in order, as
    dicts: label, eps, p, s91 [φ, ∇φ], all [φ, ∇φ], worst [φ, ∇φ] (over ε)."""
    rows = []
    eps = None
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        if not line.startswith("| "):
            continue
        c = common.cells(line)
        if len(c) != 9 or not re.match(r"(ε = |levels? \[?[0-9, ]+\]? at |every level)", c[0]):
            continue
        try:
            s91 = [float(v) for v in c[3].split(",")]
            worst = [float(v) for v in c[5].split(",")]
            alls = [common.number(v) for v in c[4].split(",")]
        except ValueError:
            continue
        e = common.eps_token(c[0])
        eps = e or eps
        rows.append({"label": c[0], "eps": e or eps, "p": c[1], "s91": s91, "all": alls,
                     "worst": worst})
    return rows


def over(row, eps=None):
    """(worst ∇φ box over ε, ℓ2 of ∇φ over every target over ε, worst φ box over ε) of a row."""
    e = float(eps or row["eps"])
    l2 = row["all"][1] if row["all"][1] is not None else row["s91"][1]
    return row["worst"][1], l2 / e, row["worst"][0]


def phi_over(row):
    """φ's relative ℓ2 over every target (the samples' where not printed) over ε."""
    l2 = row["all"][0] if row["all"][0] is not None else row["s91"][0]
    return l2 / float(row["eps"])


def fmt(x):
    if x is None:
        return "–"
    if x >= 100:
        return f"{x:.0f}"
    if x >= 10:
        return f"{x:.1f}"
    return f"{x:.2f}"


def m24(directory):
    d = Path(directory)
    files = sorted(d.glob("m24-*.md"))
    kappas = sorted({int(f.name.split("-")[1]) for f in files})
    for kappa in kappas:
        settings = []
        for f in sorted(d.glob(f"m24-{kappa}-*.md")):
            if "-raise-" in f.name:
                continue
            name = re.sub(rf"^m24-{kappa}-(.*)-[^-]+\.md$", r"\1", f.name)
            settings.append((name, {r["eps"]: r for r in run_rows(f)}))
        order = ["rot-plateau", "rot-default", "pw-plateau", "pw-default", "auto-plateau",
                 "auto-default"]
        settings.sort(key=lambda s: (order.index(s[0]) if s[0] in order else 99, s[0]))
        print(f"\nκD = {kappa}: worst ∇φ box / ε | ℓ2 ∇φ / ε (every target)\n")
        print("| ε | " + " | ".join(s for s, _ in settings) + " |")
        print("| --- |" + " --- |" * len(settings))
        epss = sorted({e for _, rows in settings for e in rows}, key=float, reverse=True)
        for e in epss:
            out = []
            for _, rows in settings:
                r = rows.get(e)
                if r is None:
                    out.append("–")
                    continue
                w, l2, _ = over(r)
                out.append(common.bold(f"{fmt(w)} \\| {fmt(l2)}", w > BOUND or l2 > 1.0))
            print(f"| {e} | " + " | ".join(out) + " |")


def shares(path):
    """Each level's share of ∇φ's Σ|e|² from the level study's table."""
    found = {}
    for table in common.tables(path):
        if "share ∇φ" in table.header:
            for r in table.rows:
                found[r["level"]] = (r.get("p"), r.get("M2L"), r["share ∇φ"])
    return found


def study(directory, kind="rescan"):
    d = Path(directory)
    pattern = {"rescan": "rescan-*.md", "rescan2": "rescan2-*.md"}.get(kind, "m24-*-raise-*.md")
    for f in sorted(d.glob(pattern)):
        rows = run_rows(f)
        if not rows:
            continue
        base = rows[0]
        e = base["eps"]
        w0, l0, _ = over(base)
        print(f"\n{f.name}: {base['label']}, p {base['p']}: worst {fmt(w0)} ε, ℓ2 {fmt(l0)} ε")
        s = shares(f)
        if s and w0 < 1.0 and l0 < 0.05:
            print("shares of ∇φ: not meaningful (the run's error is near rounding)")
        elif s:
            print("shares of ∇φ: " + ", ".join(f"{lv} ({m2l} p {p}): {sh}"
                                               for lv, (p, m2l, sh) in s.items()))
        print("\n| run | p by level | worst ∇φ / ε | ℓ2 ∇φ / ε |\n| --- | --- | ---: | ---: |")
        first_ok = None
        for r in rows[1:]:
            w, l2, _ = over(r, e)
            print(f"| {r['label']} | {r['p']} | {fmt(w)} | {fmt(l2)} |")
            m = re.search(r"\(\+(\d+)\)|at \+(\d+)", r["label"])
            if m and first_ok is None and w <= BOUND and l2 <= 1.0:
                first_ok = int(m.group(1) or m.group(2))
        if w0 <= BOUND and l0 <= 1.0:
            verdict = "none needed (the run is within)"
        elif first_ok is not None:
            verdict = f"+{first_ok}"
        else:
            verdict = "none of the raises"
        print(f"\nsmallest raise within ε and the bound: {verdict}")


def rescan_verdict(path):
    """(the run's worst ∇φ / ε, ℓ2 / ε, the binding level and its M2L (largest share of ∇φ), the
    smallest raise within ε and the bound: 0 when the run is within, None when no raise is) of a
    rescan launch."""
    rows = run_rows(path)
    if not rows:
        return None
    base = rows[0]
    w0, l0, _ = over(base)
    level = ""
    s = shares(path)
    ranked = sorted(((common.number(sh, 0.0), lv, m2l) for lv, (_, m2l, sh) in s.items()
                     if lv != "rest"), reverse=True)
    if ranked and ranked[0][0] > 0 and not (w0 < 1.0 and l0 < 0.05):
        level = f"{ranked[0][1]} {ranked[0][2]}"
    if w0 <= BOUND and l0 <= 1.0:
        return w0, l0, level, 0
    for r in rows[1:]:
        m = re.search(r"\(\+(\d+)\)|at \+(\d+)", r["label"])
        w, l2, _ = over(r, base["eps"])
        if m and w <= BOUND and l2 <= 1.0:
            return w0, l0, level, int(m.group(1) or m.group(2))
    return w0, l0, level, None


def rescans(directories):
    data = {}
    names = []
    for directory in directories:
        d = Path(directory)
        names.append(d.name)
        for f in sorted(d.glob("rescan*-w*.md")):
            m = re.match(r"rescan2?-(.*)-(\d+)-(1e-\d)(-l[\d-]+)?-[^-]+\.md$", f.name)
            if not m:
                continue
            v = rescan_verdict(f)
            if v is not None:
                data[(m.group(1), int(m.group(2)), m.group(3), m.group(4) or "", d.name)] = v
    keys = sorted({k[:4] for k in data}, key=lambda k: (k[0], k[1], -float(k[2]), k[3]))
    print("Per case and class, under the defaults on the plateau: the worst ∇φ box / ε, ℓ2 / ε; the "
          "binding level and its M2L; the smallest raise within ε and the bound (`within`: none "
          "needed; `–`: none of +1…+8).\n")
    print("| tree | κD | ε | raised | " + " | ".join(names) + " |")
    print("| --- | ---: | --- | --- |" + " --- |" * len(names))
    for t, k, e, together in keys:
        out = []
        for cls in names:
            v = data.get((t, k, e, together, cls))
            if v is None:
                out.append("")
                continue
            w, l2, level, raise_by = v
            verdict = "within" if raise_by == 0 else ("–" if raise_by is None else f"+{raise_by}")
            out.append(f"{fmt(w)}, {fmt(l2)}; {level}; {verdict}")
        raised = "levels " + together[2:].replace("-", ",") if together else "binding"
        print(f"| {t} | {k} | {e} | {raised} | " + " | ".join(out) + " |")


def classes(directories):
    data = {}
    names = []
    for directory in directories:
        d = Path(directory)
        cls = d.name
        names.append(cls)
        for f in sorted(d.glob("classes-*.md")):
            m = re.match(r"classes-(.*)-(\d+)-(plateau|default)-[^-]+\.md$", f.name)
            if not m:
                continue
            tree, kappa, rule = m.group(1), int(m.group(2)), m.group(3)
            rows = run_rows(f)
            if not rows:
                continue
            worst = max(rows, key=lambda r: over(r)[0])
            phi = max(rows, key=lambda r: over(r)[2])
            l2 = max(rows, key=lambda r: over(r)[1])
            phi_l2 = max(phi_over(r) for r in rows)
            data[(tree, kappa, rule, cls)] = (over(worst)[0], worst["eps"], over(phi)[2], phi["eps"],
                                               over(l2)[1], l2["eps"], phi_l2)
    keys = sorted({(t, k, r) for t, k, r, _ in data}, key=lambda x: (x[0], x[2], x[1]))
    print("Per tree, κD and rule, the largest over the six ε: ∇φ's worst box / ε (its ε) and ℓ2 / ε "
          "(its ε); φ's worst box / ε and ℓ2 / ε; one group per class.\n")
    print("| tree | rule | κD | " + " | ".join(names) + " |")
    print("| --- | --- | ---: |" + " --- |" * len(names))
    misses = []
    for t, k, r in keys:
        out = []
        for cls in names:
            v = data.get((t, k, r, cls))
            if v is None:
                out.append("–")
                continue
            w, we, ph, _, l2, le, pl2 = v
            bad = (k <= 500 and w > BOUND) or l2 > 1.0
            if bad:
                misses.append((t, r, k, cls, w, we, l2, le))
            out.append(common.bold(f"{fmt(w)} ({we}), ℓ2 {fmt(l2)} ({le}); φ {fmt(ph)}, ℓ2 {fmt(pl2)}",
                                   bad))
        print(f"| {t} | {r} | {k} | " + " | ".join(out) + " |")
    print("\nPer tree and rule, the largest over κD ≤ 500 (κD = 1000 apart) and the six ε: ∇φ's worst "
          "box / ε, ∇φ's ℓ2 / ε, φ's worst box / ε, φ's ℓ2 / ε.\n")
    print("| tree | rule | κD | " + " | ".join(names) + " |")
    print("| --- | --- | --- |" + " --- |" * len(names))
    trees = sorted({(t, r) for t, _, r in keys}, key=lambda x: (x[1], x[0]))
    for t, r in trees:
        for band, inside in (("≤ 500", lambda k: k <= 500), ("1000", lambda k: k > 500)):
            out = []
            for cls in names:
                vs = [v for (tt, k, rr, cc), v in data.items()
                      if tt == t and rr == r and cc == cls and inside(k)]
                if not vs:
                    out.append("")
                    continue
                out.append(" \\| ".join(fmt(max(v[i] for v in vs)) for i in (0, 4, 2, 6)))
            print(f"| {t} | {r} | {band} | " + " | ".join(out) + " |")
    print("\nAbove ε, or above the bound at κD ≤ 500:")
    for t, r, k, cls, w, we, l2, le in misses:
        print(f"- {t}, {r}, κD = {k}, {cls}: worst {fmt(w)} ε at {we}, ℓ2 {fmt(l2)} ε at {le}")
    if not misses:
        print("- none")


def selftest():
    import tempfile
    text = """| run | p by level | leaves | §9.1 φ, ∇φ | all φ, ∇φ | worst box / ε | worst / ℓ2 | boxes > ε φ, ∇φ | build, evaluate s |
| --- | --- | ---: | --- | --- | --- | --- | --- | --- |
| ε = 1e-8, Rotation, pruning default (4 pruned) | 0×2, 24×5 | 37640 | 1.80e-10, 1.36e-7 | 9.98e-10, 7.28e-7 | 16.67, 7403.23 | 167, 102 | 28, 10323 of 16778 | 0.47, 0.33 |
| level 6 at 42 (0 pruned) | 0×2, 24×4, 42 | 37640 | 3.37e-11, 1.04e-8 | 4.21e-10, 1.36e-7 | 8.73, 2541.20 | 207, 186 | 9, 4419 of 16778 | 0.46, 1.09 |
| level 6 at 25 (+1), the setting's M2L (4 pruned) | 0×2, 24×4, 25 | 37640 | 9.96e-11, 8.25e-8 | 3.2e-10, 9e-9 | 1.66, 50.06 | 187, 114 | 27, 8613 of 16778 | 0.45, 0.36 |
"""
    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp) / "rescan-w1-100000-n16-300-1e-8-neon.md"
        p.write_text(text, encoding="utf-8")
        rows = run_rows(p)
        assert len(rows) == 3, rows
        assert rows[1]["eps"] == "1e-8" and rows[2]["eps"] == "1e-8"
        w, l2, ph = over(rows[0])
        assert (w, ph) == (7403.23, 16.67) and abs(l2 - 72.8) < 1e-9, (w, l2, ph)
        w, l2, _ = over(rows[2])
        assert w == 50.06 and abs(l2 - 0.9) < 1e-9
        study(tmp, "rescan")
    print("selftest passed")


def main(argv):
    if len(argv) < 2:
        print(__doc__)
        return 2
    cmd = argv[1]
    if cmd == "m24":
        m24(argv[2])
    elif cmd == "study":
        study(argv[2], argv[3] if len(argv) > 3 else "rescan")
    elif cmd == "rescans":
        rescans(argv[2:])
    elif cmd == "classes":
        classes(argv[2:])
    elif cmd == "selftest":
        selftest()
    else:
        print(__doc__)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
