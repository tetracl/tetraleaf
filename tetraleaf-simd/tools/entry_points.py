#!/usr/bin/env python3
"""The entry points of tetraleaf-simd's vector ISAs in linked binaries, normalised for comparison
(Helmholtz CHA.12; tetraleaf-simd/CLAUDE.md, "Inlining check" and the codegen-unit note).

    entry_points.py dump <out.txt> <binary>...     every function of tetraleaf_simd::arch::{neon,avx2,avx512}
                                                   in the binaries: its normalised instructions, one block each
    entry_points.py diff <a.txt> <b.txt>           per function: same, differing (with the instruction counts),
                                                   or present on one side only; exit 1 on any difference
    entry_points.py calls <binary>...              every function that calls a `core::core_arch` intrinsic out of
                                                   line and is an entry point or called by one (directly or through
                                                   one function), with its intrinsics and those entry points; exit 1
                                                   if there is any (Helmholtz CH4.9d)

Normalising drops addresses and raw bytes and replaces every hexadecimal address or offset operand and every
`<symbol+offset>` reference with a placeholder, so code placement alone does not show as a difference; the
instructions, registers, immediates and their order do. A function found in several binaries is kept once
(the first; a later copy that differs is reported as a warning). Functions LLVM merged share one symbol.
"""
import re
import subprocess
import sys

FUNC = re.compile(r"^[0-9a-f]+ <(.+)>:$")
WANTED = re.compile(r"^tetraleaf_simd::arch::(neon|avx2|avx512)::")
HEX = re.compile(r"\b0x[0-9a-f]+\b")
LABEL = re.compile(r"<[^>]*>")
ADDR = re.compile(r"^\s*[0-9a-f]+:\s*")
BARE = re.compile(r"\b[0-9a-f]{6,}\b")


def functions(binary):
    out = subprocess.run(["objdump", "-d", "-C", "--no-show-raw-insn", binary],
                         capture_output=True, text=True, check=True).stdout
    name, body = None, []
    for line in out.splitlines():
        m = FUNC.match(line)
        if m:
            if name is not None:
                yield name, body
            name, body = m.group(1), []
            continue
        if name is None or not line.strip() or not ADDR.match(line):
            continue
        insn = ADDR.sub("", line).split(";")[0].split("//")[0].strip()
        insn = LABEL.sub("<L>", HEX.sub("0xN", insn))
        insn = BARE.sub("N", re.sub(r"\s+", " ", insn))
        body.append(insn)
    if name is not None:
        yield name, body


def dump(out, binaries):
    seen = {}
    for binary in binaries:
        for name, body in functions(binary):
            name = re.sub(r" \(\.llvm\.\d+\)$", "", name)
            name = re.sub(r"::h[0-9a-f]{16}$", "", name)
            if not WANTED.match(name):
                continue
            if name in seen:
                if seen[name] != body:
                    print(f"warning: {name} differs between binaries; the first kept", file=sys.stderr)
                continue
            seen[name] = body
    with open(out, "w") as f:
        for name in sorted(seen):
            f.write(f"== {name}\n")
            f.writelines(insn + "\n" for insn in seen[name])
    print(f"{len(seen)} functions written to {out}")


def read(path):
    funcs, name = {}, None
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith("== "):
            name = line[3:]
            funcs[name] = []
        else:
            funcs[name].append(line)
    return funcs


def diff(a_path, b_path):
    a, b = read(a_path), read(b_path)
    same = differ = 0
    for name in sorted(set(a) | set(b)):
        if name not in b:
            print(f"only in A: {name}")
            differ += 1
        elif name not in a:
            print(f"only in B: {name}")
            differ += 1
        elif a[name] == b[name]:
            same += 1
        else:
            print(f"differs: {name} ({len(a[name])} -> {len(b[name])} instructions)")
            differ += 1
    print(f"{same} identical, {differ} differing or one-sided")
    return 1 if differ else 0


CALL = re.compile(r"\t(?:callq?|bl)\s+(?:0x)?[0-9a-f]+ <(.+)>$")


def plain(name):
    name = re.sub(r"\+0x[0-9a-f]+$", "", name)
    name = re.sub(r" \(\.llvm\.\d+\)$", "", name)
    return re.sub(r"::h[0-9a-f]{16}$", "", name)


def call_graph(binaries):
    graph = {}
    for binary in binaries:
        out = subprocess.run(["objdump", "-d", "-C", "--no-show-raw-insn", binary],
                             capture_output=True, text=True, check=True).stdout
        name = None
        for line in out.splitlines():
            m = FUNC.match(line)
            if m:
                name = plain(m.group(1))
                graph.setdefault(name, set())
                continue
            c = CALL.search(line) if name is not None else None
            if c:
                graph[name].add(plain(c.group(1)))
    return graph


def calls(binaries):
    """An intrinsic is `#[target_feature]` and inlines only into a function with the features, so a
    call to one means the code around it was compiled without them (a closure through `core`'s generics)."""
    graph = call_graph(binaries)
    intrinsic = re.compile(r"^core::core_arch::")
    callers = {}
    for name, targets in graph.items():
        for t in targets:
            callers.setdefault(t, set()).add(name)
    found = 0
    for name in sorted(graph):
        if intrinsic.match(name):
            continue
        used = sorted({t.split("::")[-1] for t in graph[name] if intrinsic.match(t)})
        if not used:
            continue
        near = {name} | callers.get(name, set())
        for c in list(near):
            near |= callers.get(c, set())
        entries = sorted(e for e in near if WANTED.match(e))
        if not entries:
            continue
        found += 1
        print(f"{name[:200]}\n    intrinsics: {', '.join(used)}\n    entry points: {', '.join(entries)}")
    print(f"{found} functions call intrinsics out of line")
    return 1 if found else 0


if __name__ == "__main__":
    if len(sys.argv) >= 4 and sys.argv[1] == "dump":
        dump(sys.argv[2], sys.argv[3:])
    elif len(sys.argv) == 4 and sys.argv[1] == "diff":
        sys.exit(diff(sys.argv[2], sys.argv[3]))
    elif len(sys.argv) >= 3 and sys.argv[1] == "calls":
        sys.exit(calls(sys.argv[2:]))
    else:
        sys.exit(__doc__)
