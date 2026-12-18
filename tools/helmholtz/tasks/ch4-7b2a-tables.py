#!/usr/bin/env python3
"""tools/helmholtz/tasks/ch4-7b2a-tables.py: the tables of Helmholtz CH4.7b2a's report, the form choice on the build opt-in
(docs/helmholtz/tasks/CH4.7b2a.md), from tools/helmholtz/ch4-7a-runs.sh's stage `form` (`<case>-rules.md`,
`<case>-build.md`, one launch each):

    python3 tools/helmholtz/tasks/ch4-7b2a-tables.py moves <class>=<dir> …     the levels weighed and moved, per case
    python3 tools/helmholtz/tasks/ch4-7b2a-tables.py errors <class>=<dir> …    the errors (samples) under each setting against ε
    python3 tools/helmholtz/tasks/ch4-7b2a-tables.py selftest

The reading (the plan's): a case whose choice changes holds φ and ∇φ (§9.1's relative ℓ2 at the samples) within ε under
`build`; the times are printed, not read (CH4.7b2b's campaign reads them).
"""

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import common  # noqa: E402


def pairs(directory):
    """{case: {"rules": path, "build": path}}."""
    out = {}
    for path in sorted(Path(directory).glob("*.md")):
        case, _, setting = path.stem.rpartition("-")
        if setting in ("rules", "build"):
            out.setdefault(case, {})[setting] = path
    return out


def form_rows(path):
    t = common.find_table(common.tables(path), heading="Form choice")
    return t.rows if t else []


def run_row(path):
    rows = common.accuracy_rows(path)
    return rows[0] if rows else {}


def build_s(path):
    rows = common.build_rows(path)
    return common.number(rows[0].get("build s", "")) if rows else None


def arguments(args):
    for arg in args:
        cls, where = arg.split("=", 1)
        yield cls, pairs(where)


def cmd_moves(args):
    print("| class | case | level | form | form s | RCR s | runs |")
    print("| --- | --- | ---: | --- | ---: | ---: | --- |")
    for cls, data in arguments(args):
        for case in sorted(data):
            path = data[case].get("build")
            rows = form_rows(path) if path else []
            if not rows:
                print(f"| {cls} | {case} | – | (no level weighed) | | | |")
            for r in rows:
                print(f"| {cls} | {case} | {r['level']} | {r['form']} | {r['form s']} | {r['RCR s']} | {r['runs']} |")


def cmd_errors(args):
    print("| class | case | ε | moved | φ rules | φ build | ∇φ rules | ∇φ build | within ε | build s rules, build | "
          "evaluate s rules, build | checksums |")
    print("| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | --- | --- | --- |")
    for cls, data in arguments(args):
        for case in sorted(data):
            sides = data[case]
            if not {"rules", "build"} <= set(sides):
                continue
            a, b = run_row(sides["rules"]), run_row(sides["build"])
            moved = sum(1 for r in form_rows(sides["build"]) if r["runs"] == "RCR")
            eps = common.number(b.get("ε") or "")
            phi_b, grad_b = common.number(b.get("φ", "")), common.number(b.get("∇φ", ""))
            within = "–" if eps is None or phi_b is None else (
                "yes" if phi_b <= eps and (grad_b is None or grad_b <= eps) else "**no**")
            same = "same" if a.get("checksum") == b.get("checksum") else "differ"
            print(f"| {cls} | {case} | {b.get('ε')} | {moved} | {a.get('φ')} | {b.get('φ')} | {a.get('∇φ')} "
                  f"| {b.get('∇φ')} | {within} | {build_s(sides['rules'])}, {build_s(sides['build'])} "
                  f"| {a.get('evaluate s')}, {b.get('evaluate s')} | {same} |")


def selftest():
    text = """## Form choice

| Workload | N | kD | degrees | M2L | ranks × threads | level | form | form s | RCR s | runs |
| --- | ---: | --- | --- | --- | --- | ---: | --- | ---: | ---: | --- |
| W3 (N = 4032) | 4032 | 10 | ε = 1e-3 | auto | 1 × 4 | 2 | Batched | 0.048621 | 0.004571 | RCR |
"""
    t = common.find_table(common.tables_text(text), heading="Form choice")
    assert t is not None and t.rows[0]["runs"] == "RCR" and t.rows[0]["level"] == "2"
    print("selftest: passed")


def main(argv):
    if len(argv) < 2:
        print(__doc__)
        return 2
    if argv[1] == "selftest":
        selftest()
        return 0
    {"moves": cmd_moves, "errors": cmd_errors}[argv[1]](argv[2:])
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
