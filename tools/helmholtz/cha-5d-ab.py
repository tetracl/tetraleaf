#!/usr/bin/env python3
"""tools/helmholtz/cha-5d-ab.py: Helmholtz CHA.5d's A/B of the harness's settings parser (docs/helmholtz/tasks/CHA.5d.md,
"Tests that prove it"), from the repository root:

    tools/helmholtz/cha-5d-ab.py <old-dir> <new-dir> <out-dir> [<lines-file>]

<old-dir> and <new-dir> hold the release builds of `helmholtz_accuracy`, `helmholtz_boxes` and `helmholtz_fmm3d` (old:
`main` before CHA.5d; new: the branch). Each line of <lines-file> (default tools/helmholtz/cha-5d-lines.txt), `<example>
<ranks> <arguments…>`, runs on both sides, `@DIR@` replaced by <out-dir>/old or <out-dir>/new. Each pair's stdout is
compared with every fixed-point decimal masked (times, rates, ratios; never a figure in scientific notation, a checksum,
a count or a degree) and the line "Rank 0: … MB" dropped; the exit codes are compared; a file `@DIR@/<name>.bin` that a
line writes is compared byte for byte. Writes <out-dir>/summary.md (a row per line) and <out-dir>/<n>.{old,new}.{out,err};
exits 1 if any pair differs. Correctness only: no time is read. One launch at a time; TIMEOUT per launch (default 900 s).
On macOS the launches set HWLOC_COMPONENTS=-darwin and two ranks run under `mpirun` on the loopback interface.
"""

import os
import re
import shlex
import subprocess
import sys

DECIMAL = re.compile(r"(?<![\w.])\d+\.\d+(?![\deE.])")
# The columns whose figures come from a clock or the resident memory (masked whole, integers included).
TIMED = re.compile(r"(\bs\b|thread-s|ns per|GF/s|busy|measured|deviation|\bnet\b|share|÷|Pss|memory|GB)")


def masked(text, directory):
    """The lines of `text` with the side's directory named `@DIR@`, every fixed-point decimal masked, every cell of a
    timed column (by its table header) masked, and the line "Rank 0: … MB" dropped."""
    out = []
    timed = set()
    lines = text.replace(directory, "@DIR@").splitlines()
    for i, line in enumerate(lines):
        if line.startswith("Rank 0: "):
            continue
        cells = line.split("|")
        if line.startswith("|") and i + 1 < len(lines) and lines[i + 1].startswith("| ---"):
            timed = {j for j, c in enumerate(cells) if TIMED.search(c)}
        elif line.startswith("|") and not line.startswith("| ---"):
            cells = ["#" if j in timed else c for j, c in enumerate(cells)]
        elif not line.startswith("|"):
            timed = set()
        out.append(DECIMAL.sub("#", "|".join(cells)))
    return out


def launch(binary, ranks, args):
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", RUST_MIN_STACK="8388608")
    prefix = []
    if sys.platform == "darwin":
        env.setdefault("HWLOC_COMPONENTS", "-darwin")
        if ranks > 1:
            prefix = ["mpirun", "--mca", "btl_tcp_if_include", "lo0", "--mca", "oob_tcp_if_include", "lo0",
                      "--bind-to", "none", "--host", "localhost:6", "--map-by", "slot", "-n", str(ranks)]
    elif ranks > 1:
        prefix = ["mpirun", "-n", str(ranks)]
    timeout = float(os.environ.get("TIMEOUT", "900"))
    try:
        run = subprocess.run(prefix + [binary] + args, env=env, capture_output=True, text=True, timeout=timeout)
        return run.returncode, run.stdout, run.stderr
    except subprocess.TimeoutExpired as e:
        return "timeout", e.stdout or "", e.stderr or ""


def main():
    old, new, out = (os.path.abspath(a) for a in sys.argv[1:4])
    lines_file = sys.argv[4] if len(sys.argv) > 4 else "tools/helmholtz/cha-5d-lines.txt"
    rows = []
    differ = 0
    n = 0
    for raw in open(lines_file, encoding="utf-8"):
        raw = raw.strip()
        if not raw or raw.startswith("#"):
            continue
        n += 1
        words = shlex.split(raw, posix=False)
        example, ranks, args = words[0], int(words[1]), words[2:]
        results = {}
        for side, root in (("old", old), ("new", new)):
            directory = os.path.join(out, side)
            os.makedirs(directory, exist_ok=True)
            side_args = [a.replace("@DIR@", directory) for a in args]
            rc, stdout, stderr = launch(os.path.join(root, example), ranks, side_args)
            for ext, text in (("out", stdout), ("err", stderr)):
                with open(os.path.join(out, f"{n}.{side}.{ext}"), "w", encoding="utf-8") as f:
                    f.write(text)
            results[side] = (rc, masked(stdout, directory), directory)
        (rc_old, out_old, dir_old), (rc_new, out_new, dir_new) = results["old"], results["new"]
        same = rc_old == rc_new and out_old == out_new
        files = ""
        for a in args:
            if a.startswith("@DIR@") and a.endswith(".bin"):
                name = a[len("@DIR@/"):]
                paths = [os.path.join(d, name) for d in (dir_old, dir_new)]
                equal = all(os.path.exists(p) for p in paths) and open(paths[0], "rb").read() == open(paths[1], "rb").read()
                files += f"{name} {'equal' if equal else 'DIFFERS'}; "
                same = same and equal
        if not same:
            differ += 1
            with open(os.path.join(out, f"{n}.diff"), "w", encoding="utf-8") as f:
                for i, (a, b) in enumerate(zip(out_old, out_new)):
                    if a != b:
                        f.write(f"line {i}\n- {a}\n+ {b}\n")
                if len(out_old) != len(out_new):
                    f.write(f"lengths {len(out_old)} {len(out_new)}\n")
        rows.append(f"| {n} | `{example} {' '.join(args)}` | {ranks} | {rc_old} | {rc_new} | {len(out_old)} "
                    f"| {files}{'same' if same else '**differs**'} |")
        print(rows[-1], flush=True)
    with open(os.path.join(out, "summary.md"), "w", encoding="utf-8") as f:
        f.write("| # | line | ranks | exit old | exit new | stdout lines | result |\n")
        f.write("| ---: | --- | ---: | ---: | ---: | ---: | --- |\n")
        f.write("\n".join(rows) + "\n")
        f.write(f"\n{n} lines, {differ} differ.\n")
    print(f"{n} lines, {differ} differ.")
    sys.exit(1 if differ else 0)


if __name__ == "__main__":
    main()
