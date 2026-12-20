"""Fit forced rows or write A4 with actual machine choices. See helmholtz-ch4-7d.md."""
import math
from pathlib import Path
import runpy
import sys

model = runpy.run_path(str(Path(__file__).resolve().parents[1] / "ch4-3b1-fit.py"))


def require(ok, where):
    if not ok:
        raise ValueError(where)


def trial(root, cores, ranks, eps, kind):
    path = root / f"{cores}-{ranks}-{eps}-{kind}.md"
    text = path.read_text()
    require(text.count("(of 2; first ") == 1 and "Settings named: --settings defaults" in text
            and "Density: random" in text and "release build" in text, path)
    data = model["tables"](path)
    main, = data[""]
    level, = [r for r in data["M2L per level"] if r["level"] == "4"]

    def check_case(row):
        require(row["Workload"] == "W3 (N = 1000000)" and row["kD"] == "500"
                and row["N"] == "1000000" and row["degrees"] == f"ε = {eps}"
                and row["ranks × threads"] == f"{ranks} × {cores // ranks}", path)

    check_case(main)
    check_case(level)
    require(main["P2P"] == {40: "avx512", 72: "neon"}[cores]
            and main["charges"] == "complex" and main["m"] == "1", path)
    require(all(0 < float(main[k]) <= float(eps) for k in ("φ", "∇φ")), path)
    time = float(level["M2L s"])
    require(time > 0 and math.isfinite(time), path)
    p = int(level["p"])
    require(p >= 41 and level["boxes"] == "4096" and level["V pairs"] == "584136", path)
    if kind == "waves":
        require(level["ran"] == "planewave i3" and "/diag" not in main["M2L"], path)
        return p, time
    rule, = [r for r in data["Time rule"] if r["level"] == "4"]
    check_case(rule)
    require(rule["ran"] == level["ran"] and int(rule["p"]) == p, path)
    if kind == "form" or level["ran"].startswith("diagonal "):
        diag, = [r for r in data["Diagonal M2L"] if r["level"] == "4"]
        check_case(diag)
        require(int(diag["p"]) == p and float(diag["M2L s"]) == time, path)
        d, r, n = (int(diag[k]) for k in ("diagonal pairs", "RCR pairs", "classes"))
        require((p, d, r, n) == {"1e-7": (43, 584136, 0, 34),
                                  "1e-8": (45, 562632, 21504, 32)}[eps], path)
        require(level["ran"] == f"diagonal {n}/34" and int(rule["bound classes"]) == n, path)
        if kind == "form":
            require("/diagauto:form" in main["M2L"], path)
            return p, time, d, r, n
    require("/diagauto/" in main["M2L"], path)
    choice = {"planewave": 0, "diagonal": 1, "rotation": 2}[level["ran"].split()[0]]
    wave, form = (float(rule[k]) for k in ("model waves s", "model diagonal s"))
    require(all(math.isfinite(x) and x > 0 for x in (wave, form)), path)
    return p, choice, wave, form


def summary(root, cores, mode):
    rows = []
    for ranks in (1, cores):
        for eps in ("1e-7", "1e-8"):
            case = root, cores, ranks, eps
            pw, wt = trial(*case, "waves")
            p, ft, d, r, n = trial(*case, "form")
            require(pw == p, case)
            rows.append((case, [3, pw, p, 4096, 4096, d, r, n, wt, ft]))
    if mode == ["--replay"]:
        saved = Path(__file__).resolve().parents[3] / "tetraleaf-validate/results/m1/A4"
        header, = [s for s in saved.read_text().splitlines() if s.startswith(f"fit-{cores} ")]
        print(header)
    else:
        # Each layout contributes one observation per degree, weighted by time.
        fit = model["fit"]([(a[1], a[8] * cores * 1e9 / a[4], a[4]) for _, a in rows])
        print(f"fit-{cores}", *(round(x, 6) for x in fit))
    if mode != ["--fit"]:
        for case, a in rows:
            _, _, ranks, eps = case
            p, choice, wave, form = trial(*case, "machine")
            require(p == a[1], case)
            print(f"w3-1000000-500-L4-{eps}-{ranks}x{cores // ranks}", *a, choice, wave, form)


if __name__ == "__main__":
    if len(sys.argv) < 2 or sys.argv[2:] not in ([], ["--fit"], ["--replay"]):
        sys.exit("usage: ch4-7d-fit.py DIR [--fit|--replay]")
    for c in (40, 72):
        summary(Path(sys.argv[1]), c, sys.argv[2:])
