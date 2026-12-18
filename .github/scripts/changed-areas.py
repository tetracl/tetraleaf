#!/usr/bin/env python3
"""Which CI areas a pull request's changes can affect (run-tests.yml's `changes` job).

Prints `code=…`, `kernels=…` and `simd=…` (true or false), one per line, and appends them to
$GITHUB_OUTPUT when it is set. The jobs read them:

- code: any file other than documentation. False only when every changed file is under
  `docs/` (but `docs/CONVENTIONS.md`, which tetraleaf-math's `convention_version` test
  reads), under `.claude/`, or a Markdown file (no crate includes one with `include_str!`;
  a crate that starts to, through `#![doc = include_str!(…)]`, must be added to SHARED).
  With code false every job is skipped; a skipped job counts as passed for the required
  check, so the docs-only pull request merges without a build.
- kernels: a file of tetraleaf-kernels or of a workspace crate it depends on (normal, dev or
  build dependencies, read from the manifests), or a shared file. Gates the kernels' host-side
  tests in run-tests-kernels: their result depends on nothing else.
- simd: the same for tetraleaf-simd. Gates run-tests-simd.

Shared files (every area true): the root manifest and lock file, the toolchain pin, cargo's
and the linters' configuration, the licence policy, `.github/` and `docs/CONVENTIONS.md`.

Any event other than a pull request, or any failure to list the changes, gives every area
true: pushes to main and runs by hand check everything.

Usage: changed-areas.py [BASE [HEAD]] (default HEAD^1 and HEAD: on a pull request,
actions/checkout's merge commit, whose first parent is the base branch), or
changed-areas.py --files FILE... to classify a list without git (for testing by hand).
"""

import os
import subprocess
import sys
import tomllib
from pathlib import Path

AREAS = ("code", "kernels", "simd")
SHARED = (
    "Cargo.toml",
    "Cargo.lock",
    "rust-toolchain.toml",
    "deny.toml",
    "clippy.toml",
    ".clippy.toml",
    "rustfmt.toml",
    ".rustfmt.toml",
    "docs/CONVENTIONS.md",
)
SHARED_DIRS = (".cargo/", ".github/")


def workspace_deps(root: Path) -> dict[str, set[str]]:
    """The workspace crates each crate directory depends on (any dependency table)."""
    deps = {}
    for manifest in root.glob("tetraleaf-*/Cargo.toml"):
        data = tomllib.loads(manifest.read_text())
        names = set()
        tables = [data.get(k, {}) for k in ("dependencies", "dev-dependencies", "build-dependencies")]
        for target in data.get("target", {}).values():
            tables += [target.get(k, {}) for k in ("dependencies", "dev-dependencies", "build-dependencies")]
        for table in tables:
            names |= {n for n in table if n.startswith("tetraleaf-")}
        deps[manifest.parent.name] = names
    return deps


def closure(crate: str, deps: dict[str, set[str]]) -> set[str]:
    seen, stack = set(), [crate]
    while stack:
        c = stack.pop()
        if c not in seen:
            seen.add(c)
            stack += deps.get(c, ())
    return seen


def is_docs(path: str) -> bool:
    if path == "docs/CONVENTIONS.md":
        return False
    return path.startswith(("docs/", ".claude/")) or path.endswith(".md")


def is_shared(path: str) -> bool:
    return path in SHARED or path.startswith(SHARED_DIRS)


def classify(files: list[str], root: Path) -> dict[str, bool]:
    deps = workspace_deps(root)
    crates = {"kernels": closure("tetraleaf-kernels", deps), "simd": closure("tetraleaf-simd", deps)}
    areas = dict.fromkeys(AREAS, False)
    for path in files:
        if is_shared(path):
            return dict.fromkeys(AREAS, True)
        if is_docs(path):
            continue
        areas["code"] = True
        top = path.split("/", 1)[0]
        for area, members in crates.items():
            if top in members:
                areas[area] = True
    return areas


def changed_files(base: str, head: str) -> list[str] | None:
    try:
        out = subprocess.run(
            ["git", "diff", "--name-only", base, head], check=True, capture_output=True, text=True
        ).stdout
    except (OSError, subprocess.CalledProcessError) as err:
        print(f"cannot list the changes ({err}); every area", file=sys.stderr)
        return None
    return [line for line in out.splitlines() if line]


def main() -> None:
    root = Path(__file__).resolve().parents[2]
    args = sys.argv[1:]
    if args[:1] == ["--files"]:
        files = args[1:]
    elif os.environ.get("GITHUB_ACTIONS") and os.environ.get("GITHUB_EVENT_NAME") != "pull_request":
        print(f"event {os.environ.get('GITHUB_EVENT_NAME')}: every area", file=sys.stderr)
        files = None
    else:
        files = changed_files(args[0] if args else "HEAD^1", args[1] if len(args) > 1 else "HEAD")
    if files is None:
        areas = dict.fromkeys(AREAS, True)
    else:
        print(f"{len(files)} changed file(s):", *files, sep="\n  ", file=sys.stderr)
        try:
            areas = classify(files, root)
        except Exception as err:  # a broken manifest must not skip a test
            print(f"cannot classify ({err}); every area", file=sys.stderr)
            areas = dict.fromkeys(AREAS, True)
    lines = [f"{k}={'true' if v else 'false'}" for k, v in areas.items()]
    print("\n".join(lines))
    if os.environ.get("GITHUB_OUTPUT"):
        with open(os.environ["GITHUB_OUTPUT"], "a") as out:
            out.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
