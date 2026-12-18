#!/usr/bin/env python3
"""Helmholtz CHA.8a's checks of the split of tetraleaf-exec/tests/helmholtz_fmm.rs
(docs/helmholtz/tasks/CHA.8a.md). Python 3.9, standard library only; it reads Rust and test logs,
not the harness's rows, so it needs nothing of tools/helmholtz/common.py.

    cha-8a-check.py moves <old helmholtz_fmm.rs, rustfmt-ed> <tetraleaf-exec/tests>
        every top-level item of the old file in exactly one of the seven new files, its text equal but
        for `pub` (whitespace normalised), and the old #[test]'s statements the union of the four new
        #[test]s' (a multiset, the MPI set-up and the closing time line aside);
    cha-8a-check.py output <old executable's log> <new executables' log>
        the lines printed, as multisets, every duration masked and the harness's lines dropped.

The old file: `git show f36be06c:tetraleaf-exec/tests/helmholtz_fmm.rs`, then `rustfmt --edition 2024`.
"""
import collections
import os
import re
import sys

PAT = re.compile(r'^(?:pub(?:\(crate\))? )?(fn|const|struct|enum|type|impl|static|use|mod) ')


def items(text):
    """The top-level items of a Rust file: (kind, name, first line, end line), each with the doc
    comments, attributes and comments right above it, its end found by brackets at depth 0."""
    lines = text.split('\n')
    out = []  # (kind, name, start, end) end exclusive
    i = 0
    n = len(lines)
    while i < n:
        m = PAT.match(lines[i])
        if not m or lines[i].startswith('use ') or lines[i].startswith('mod '):
            i += 1
            continue
        kind = m.group(1)
        rest = lines[i][m.end():]
        if kind == 'impl':
            name = 'impl ' + re.match(r'(?:<[^>]*>\s*)?([A-Za-z_0-9]+)', rest).group(1)
        else:
            name = re.match(r'([A-Za-z_0-9]+)', rest).group(1)
        # leading docs/attrs/comments
        s = i
        while s > 0 and re.match(r'^(///|#\[|//)', lines[s - 1]):
            s -= 1
        # the end: a line closing every bracket and ending in } or ; (strings and chars blanked)
        depth = 0
        j = i
        while True:
            code = re.sub(r'//.*', '', lines[j])
            code = re.sub(r'"(?:\\.|[^"\\])*"', '""', code)
            code = re.sub(r"'(?:\\.|[^'\\])'", "''", code)
            for ch in code:
                if ch in '{([':
                    depth += 1
                elif ch in '})]':
                    depth -= 1
            if depth == 0 and (code.rstrip().endswith('}') or code.rstrip().endswith(';')):
                break
            j += 1
        out.append((kind, name, s, j + 1))
        i = j + 1
    return lines, out


def check_moves(old_path, root):
    NEW = ['helmholtz_common/mod.rs', 'helmholtz_common/checks.rs', 'helmholtz_common/m2l.rs',
           'helmholtz_fmm.rs', 'helmholtz_m2l.rs', 'helmholtz_near.rs', 'helmholtz_yukawa.rs']
    TESTS = {'helmholtz_fmm', 'helmholtz_m2l', 'helmholtz_near', 'helmholtz_yukawa'}

    def norm(t):
        t = re.sub(r'\bpub ', '', t)
        return re.sub(r'\s+', ' ', t).strip()

    _, old_items = items(open(old_path).read())
    old_lines = open(old_path).read().split('\n')
    new = {}
    new_tests = {}
    for f in NEW:
        lines, its = items(open(os.path.join(root, f)).read())
        for k, n, s, e in its:
            txt = '\n'.join(lines[s:e])
            if k == 'mod':
                continue
            if n in TESTS:
                new_tests[n] = txt
                continue
            new.setdefault(n, []).append((f, norm(txt)))
    bad = 0
    for k, n, s, e in old_items:
        if n == 'helmholtz_fmm':
            old_test = '\n'.join(old_lines[s:e])
            continue
        got = new.get(n, [])
        if len(got) != 1:
            print('COUNT', n, [g[0] for g in got]); bad += 1; continue
        if got[0][1] != norm('\n'.join(old_lines[s:e])):
            print('DIFF', n, got[0][0]); bad += 1
    extra = set(new) - {n for _, n, _, _ in old_items}
    if extra:
        print('NEW ITEMS', sorted(extra)); bad += 1
    print(f'items: {len(old_items) - 1} old, {sum(len(v) for v in new.values())} new, {bad} problems')

    def statements(t):
        body = t[t.index('{') + 1:t.rindex('}')]
        body = re.sub(r'//[^\n]*', '', body)
        body = re.sub(r'\s+', ' ', body)
        # split at top-level ';' and at the closing '}' of a top-level block
        out, depth, cur = [], 0, ''
        for ch in body:
            cur += ch
            if ch in '({[':
                depth += 1
            elif ch in ')}]':
                depth -= 1
                if ch == '}' and depth == 0 and not re.match(r'^\s*let ', cur):
                    out.append(cur.strip()); cur = ''
            elif ch == ';' and depth == 0:
                out.append(cur.strip()); cur = ''
        if cur.strip():
            out.append(cur.strip())
        return out

    SETUP = re.compile(r'^(let \(universe, provided\)|assert!\( provided|let comm =|let start ='
                       r'|let debug =|if comm\.rank\(\) == 0 \{ println!\( "helmholtz_\w+ on)')
    old_st = collections.Counter(s for s in statements(old_test) if not SETUP.match(s))
    new_st = collections.Counter()
    for n, t in new_tests.items():
        new_st.update(s for s in statements(t) if not SETUP.match(s))
    print(f'test statements: {sum(old_st.values())} old, {sum(new_st.values())} new')
    for s in (old_st - new_st):
        print('LOST', s[:150]); bad += 1
    for s in (new_st - old_st):
        print('ADDED', s[:150]); bad += 1
    return bad


def check_output(old_log, new_log):
    DROP = re.compile(r'^(running \d+ test|test \w+ \.\.\. ok|test result:|=== |\s*$'
                      r'|\S+ +\S+ +\S+ +[0-9.]+ s$|kind +name|---|\|)')
    TIME = re.compile(r'\d+(\.\d+)?(ns|µs|us|ms|s)\b')
    def lines(path):
        out = collections.Counter()
        for l in open(path, errors='replace'):
            # libtest prints `test <name> ... ` before the test's first line and `ok` after its last
            l = re.sub(r'^test \w+ \.\.\. ', '', l.rstrip('\n'))
            if l == 'ok' or DROP.match(l) or re.match(r'^helmholtz_\w+ on \d+ ranks: ', l):
                continue
            out[TIME.sub('T', l)] += 1
        return out
    old, new = lines(old_log), lines(new_log)
    print(f'old {sum(old.values())} lines, new {sum(new.values())}')
    bad = 0
    for l, n in (old - new).items():
        print('ONLY OLD', n, l[:200]); bad += 1
    for l, n in (new - old).items():
        print('ONLY NEW', n, l[:200]); bad += 1
    return bad


if __name__ == "__main__":
    if len(sys.argv) != 4 or sys.argv[1] not in ("moves", "output"):
        sys.exit(__doc__)
    check = check_moves if sys.argv[1] == "moves" else check_output
    sys.exit(1 if check(sys.argv[2], sys.argv[3]) else 0)
