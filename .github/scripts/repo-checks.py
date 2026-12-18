#!/usr/bin/env python3
"""The repository's own checks, without a build (Helmholtz CHA.10; the job `run-repo-checks`).

Usage: python3 .github/scripts/repo-checks.py   (from the repository root; exits 1 on a failure)

- MPI tests: every test executable that initialises MPI (`<crate>/tests/<name>.rs` or
  `<crate>/tests/<name>/main.rs` naming `mpi::initialize` or `initialize_with_threading`) is in
  `.github/scripts/run-mpi-tests.sh`'s TARGETS or in ONE_RANK below, with its reason
  (review 2026-12-14, T12).
- CubeCL pins: `spikes/Cargo.toml`'s cubecl, cubek-matmul and cubek-std requirements equal the root
  `Cargo.toml`'s, and its cubek-fft is cubek-std's version (review 2026-12-14, U12).
- CLAUDE.md sizes: every crate's CLAUDE.md at most MAX_BYTES and no line over MAX_LINE characters,
  so that the harness loads it whole (review 2026-12-03, K11; review 2026-12-14, K15).
- Tool paths: every `tools/helmholtz/…` and `tools/scaling/…` path a tracked text file names
  exists, so that each record's reproduction line stays valid (review 2026-11-12, K2).

Python 3.9, standard library only.
"""

import re
import subprocess
import sys
from pathlib import Path

MAX_BYTES = 40_000
MAX_LINE = 400

# The MPI test executables CI runs at one rank only or by hand, each with its reason.
ONE_RANK = {
    "tetraleaf-bench/smoke": "the benchmark's smoke run, one rank",
    "tetraleaf-exec/accuracy": "the ignored C3.2 gate, by hand",
    "tetraleaf-exec/adaptive": "the ignored C3.3 gate, by hand",
    "tetraleaf-exec/device_cuda": "ignored, CUDA by hand on locust",
    "tetraleaf-exec/device_fmm": "the ignored C4.8 gate, by hand",
    "tetraleaf-exec/device_metal": "ignored, Metal by hand on the Mac",
    "tetraleaf-exec/device_ranks": "the ignored C5.1 device gate, by hand at 2 and 4 ranks",
    "tetraleaf-exec/device_tune": "the tuner on one rank (the CPU runtime's job)",
    "tetraleaf-exec/dipoles": "ignored, by hand",
    "tetraleaf-exec/multi_rank": "the ignored C5.1 host gate, by hand at 1, 2, 4 and 8 ranks",
    "tetraleaf-node/finalize_guard": "MPI's finalisation in one process, one rank",
    "tetraleaf-octree/mpi_edge_cases": "the one-rank construction regression",
    "tetraleaf-plan/overlap_stress": "ignored, by hand",
    "tetraleaf-validate/device_fmm": "the device harness's one-rank check",
    "tetraleaf-validate/fmm_accuracy": "the harness's one-rank check",
    "tetraleaf-validate/helmholtz_accuracy": "the harness's one-rank check",
    "tetraleaf-validate/helmholtz_leaves": "the harness's one-rank check",
    "tetraleaf-validate/helmholtz_leaves_sweep": "ignored, by hand",
    "tetraleaf-validate/scaling": "the harness's one-rank checks",
}

# Paths a plan named for a tool that was never written, each with its file and reason.
NEVER_WRITTEN = {
    ("docs/helmholtz/tasks/CH4.7b2a.md", "tools/helmholtz/ch4-7b2a-runs.sh"):
        "planned; the runs went into tools/helmholtz/ch4-7a-runs.sh's stage form",
    ("docs/helmholtz/tasks/group-a.md", "tools/helmholtz/group-a-bisect.sh"):
        "a fallback the plan did not need",
    ("docs/phase5n/T2-kathleen-baseline.md", "tools/scaling/slurm.sh"):
        "an alternative the plan named; the sweeps run under Slurm through run.sh",
}

MPI_INIT = re.compile(r"mpi::initialize|initialize_with_threading")
TOOL_PATH = re.compile(r"tools/(?:helmholtz|scaling)/[A-Za-z0-9_.\-/]*[A-Za-z0-9_\-]")


def mpi_tests(root):
    """{"<crate>/<test>": path} of the test executables that initialise MPI."""
    out = {}
    for crate in sorted(root.glob("tetraleaf-*")):
        tests = crate / "tests"
        if not tests.is_dir():
            continue
        for path in sorted(tests.iterdir()):
            main = path if path.suffix == ".rs" else path / "main.rs"
            if main.is_file() and MPI_INIT.search(main.read_text(encoding="utf-8")):
                out[f"{crate.name}/{path.stem if path.suffix else path.name}"] = main
    return out


def check_mpi_tests(root):
    script = (root / ".github/scripts/run-mpi-tests.sh").read_text(encoding="utf-8")
    block = script[script.index('TARGETS="'):].split('"')[1]
    listed = {f"{package}/{target}" for kind, package, target in
              (line.split() for line in block.splitlines()) if kind == "test"}
    found = mpi_tests(root)
    errors = [f"MPI test {name} ({path}) is neither in run-mpi-tests.sh's TARGETS nor in ONE_RANK"
              for name, path in found.items() if name not in listed and name not in ONE_RANK]
    errors += [f"ONE_RANK names {name}, which is no MPI test executable" for name in ONE_RANK
               if name not in found]
    errors += [f"{name} is both listed and in ONE_RANK" for name in ONE_RANK if name in listed]
    return errors


def requirement(manifest, name):
    m = re.search(rf'^{re.escape(name)} = \{{ version = "([^"]+)"', manifest, re.M)
    return m.group(1) if m else None


def check_pins(root):
    ours = (root / "Cargo.toml").read_text(encoding="utf-8")
    spikes = (root / "spikes/Cargo.toml").read_text(encoding="utf-8")
    errors = []
    for name in ("cubecl", "cubek-matmul", "cubek-std"):
        a, b = requirement(ours, name), requirement(spikes, name)
        if a is None or a != b:
            errors.append(f"{name}: the root pins {a}, spikes/Cargo.toml {b}")
    fft, std = requirement(spikes, "cubek-fft"), requirement(spikes, "cubek-std")
    if fft is not None and fft != std:
        errors.append(f"cubek-fft {fft} is not cubek-std's {std} (spikes/Cargo.toml)")
    return errors


def check_claude_md(root):
    errors = []
    for path in sorted(root.glob("tetraleaf-*/CLAUDE.md")):
        data = path.read_bytes()
        if len(data) > MAX_BYTES:
            errors.append(f"{path.relative_to(root)}: {len(data)} bytes, more than {MAX_BYTES}")
        for number, line in enumerate(data.decode("utf-8").splitlines(), 1):
            if len(line) > MAX_LINE:
                errors.append(f"{path.relative_to(root)}:{number}: {len(line)} characters, more than {MAX_LINE}")
    return errors


def tracked_text(root):
    files = subprocess.run(["git", "ls-files", "-z"], cwd=root, check=True, capture_output=True).stdout
    for name in files.decode().split("\0"):
        path = root / name
        if not name or not path.is_file() or path.suffix not in {".md", ".rs", ".py", ".sh", ".toml", ".yml", ".txt", ".sbatch"}:
            continue
        try:
            yield name, path.read_text(encoding="utf-8")
        except UnicodeDecodeError:
            continue


def check_tool_paths(root):
    errors = []
    for name, text in tracked_text(root):
        if name == ".github/scripts/repo-checks.py":
            continue  # NEVER_WRITTEN names the missing paths
        for number, line in enumerate(text.splitlines(), 1):
            for m in TOOL_PATH.finditer(line):
                target = m.group(0)
                if not Path(target).suffix or (name, target) in NEVER_WRITTEN:
                    continue  # a directory (or a pattern's stem), or a tool never written
                if not (root / target).exists():
                    errors.append(f"{name}:{number}: {target} does not exist")
    return errors


def main():
    root = Path(__file__).resolve().parents[2]
    failed = False
    for title, check in (("MPI tests", check_mpi_tests), ("CubeCL pins", check_pins),
                         ("CLAUDE.md sizes", check_claude_md), ("tool paths", check_tool_paths)):
        errors = check(root)
        print(f"{title}: {'ok' if not errors else f'{len(errors)} problem(s)'}")
        for error in errors:
            print(f"  {error}")
        failed |= bool(errors)
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
