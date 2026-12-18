#!/usr/bin/env python3
"""Helmholtz group H's check that a file split moved code only (docs/helmholtz/tasks/group-h.md;
CHA.8's splits, generalising tools/helmholtz/tasks/cha-8a-check.py). Python 3.9, standard library only; it
reads Rust, not the harness's rows, so it needs nothing of tools/helmholtz/common.py.

    group-h-check.py moves <old file> <new file>...
        every item of the old file (functions, types, constants, statics, macros, traits; the members
        of `impl` blocks and of inline `mod` blocks one by one, keyed by their block's header) found
        in the new files exactly as often as in the old, its text equal but for visibility
        (`pub`, `pub(crate)`, `pub(super)`, `pub(in …)`) and whitespace. `use` items and `mod x;`
        declarations are skipped (a split rewrites them); an inline `mod tests { … }` that becomes a
        file has its items compared without the block. The plain `//` comment lines and the `//!`
        module docs are compared as multisets and their losses listed apart (a split may turn a
        heading comment into a module's docs). Exit status 1 on any item lost, added, or changed.
    group-h-check.py moves --allow <name>[,<name>...] <old file> <new file>...
        the same, items of those names (a key's last part, e.g. `new`) allowed to differ: a change
        made on purpose and stated in the record (DeviceOperator::new's two phases).

Both sides rustfmt-ed (`rustfmt --edition 2024`, or the old file from `git show <base>:<path>`).
"""
import collections
import re
import sys

START = re.compile(
    r'^(?:pub(?:\([^)]*\))? )?(?:(?:const|async|unsafe|extern "C") )*'
    r'(fn|const|struct|enum|type|impl|static|use|mod|trait|union|macro_rules!)\b')
VIS = re.compile(r'\bpub(?:\((?:crate|super|self|in [^)]*)\))? ')


def code_of(line):
    """A line with comments, strings and character literals blanked, for bracket counting."""
    line = re.sub(r'r#+"[^"]*"#+', '""', line)
    line = re.sub(r'"(?:\\.|[^"\\])*"', '""', line)
    line = re.sub(r"'(?:\\.|[^'\\])'", "''", line)
    return re.sub(r'//.*', '', line)


def parse(lines, lo, hi, indent, prefix, out, comments, docs):
    """Items of lines[lo:hi] at `indent` spaces, appended to out as (key, text)."""
    pad = ' ' * indent
    i = lo
    while i < hi:
        line = lines[i]
        if not line.startswith(pad) or (len(line) > indent and line[indent] == ' '):
            i += 1
            continue
        body = line[indent:]
        if body.startswith('//!'):
            docs[body.strip()] += 1
            i += 1
            continue
        if body.startswith('//') and not body.startswith('///'):
            comments[body.strip()] += 1
            i += 1
            continue
        m = START.match(body)
        if not m:
            i += 1
            continue
        kind = m.group(1)
        # leading docs and attributes (plain comments counted apart above)
        s = i
        while s > lo and re.match(r'^\s*(///|#\[|#!\[)', lines[s - 1]):
            s -= 1
        depth = 0
        j = i
        while True:
            c = code_of(lines[j])
            for ch in c:
                if ch in '{([':
                    depth += 1
                elif ch in '})]':
                    depth -= 1
            r = c.rstrip()
            if depth == 0 and (r.endswith('}') or r.endswith(';')):
                break
            j += 1
        rest = body[m.end():].strip()
        attrs = [l.strip() for l in lines[s:i] if not l.strip().startswith('///')]
        if kind == 'use' or (kind == 'mod' and body.rstrip().endswith(';')):
            i = j + 1
            continue
        if kind in ('impl', 'mod') and j > i:
            header = VIS.sub('', body[:body.index('{')] if '{' in body else body).strip()
            header = re.sub(r'\s+', ' ', header)
            key = (prefix + header + ' :: ') if kind == 'impl' else prefix
            # the block's own docs and attributes count as an item of the block
            if kind == 'impl':
                out.append((key + '<header>', norm('\n'.join(lines[s:i + 1]))))
            elif attrs:
                out.append((prefix + 'attrs of ' + header, ' '.join(sorted(attrs))))
            parse(lines, i + 1, j, indent + 4, key, out, comments, docs)
            i = j + 1
            continue
        name = re.match(r'(?:<[^>]*>\s*)?([A-Za-z_0-9]+)', rest)
        name = name.group(1) if name else rest[:30]
        out.append((prefix + kind + ' ' + name, norm('\n'.join(
            l for l in lines[s:j + 1] if not re.match(r'^\s*//(?!/)', l)))))
        i = j + 1


def norm(text):
    return re.sub(r'\s+', ' ', VIS.sub('', text)).strip()


def items(path):
    lines = open(path).read().split('\n')
    out, comments, docs = [], collections.Counter(), collections.Counter()
    parse(lines, 0, len(lines), 0, '', out, comments, docs)
    return out, comments, docs


def check_moves(old, new, allow):
    o_items, o_com, o_docs = items(old)
    n_items, n_com, n_docs = collections.Counter(), collections.Counter(), collections.Counter()
    n_list = []
    for f in new:
        its, com, docs = items(f)
        n_list += [(k, t, f) for k, t in its]
        n_com.update(com)
        n_docs.update(docs)

    def last(k):
        return k.split(' ')[-1]

    # Inline modules that became files lose their key's `mod`-less prefix; compare on the key's
    # tail after the last impl header, so `tests` items match wherever they now live.
    def tail(k):
        return k
    o = collections.Counter((tail(k), t) for k, t in o_items)
    n = collections.Counter((tail(k), t) for k, t, _ in n_list)
    bad = 0
    lost, added = o - n, n - o
    lost_keys = collections.Counter(k for k, _ in lost.elements())
    added_keys = collections.Counter(k for k, _ in added.elements())
    for k in sorted(set(lost_keys) | set(added_keys)):
        a, b = lost_keys[k], added_keys[k]
        if last(k) in allow:
            print(f'ALLOWED {k}: {a} old text(s) not found, {b} new')
            continue
        if a and b:
            print(f'CHANGED {k}')
        elif a:
            print(f'LOST {k} ({a})')
        else:
            where = sorted({f for kk, _, f in n_list if kk == k})
            print(f'ADDED {k} ({b}) in {where}')
        bad += 1
    print(f'items: {len(o_items)} old, {len(n_list)} new, {bad} problems')
    for label, a, b in (('comment', o_com, n_com), ('module doc', o_docs, n_docs)):
        gone = a - b
        if gone:
            print(f'{sum(gone.values())} {label} line(s) of the old file not in the new (listed, not failing):')
            for l, c in sorted(gone.items()):
                print(f'  {c} × {l[:150]}')
    return bad


if __name__ == '__main__':
    args = sys.argv[1:]
    if not args or args[0] != 'moves':
        sys.exit(__doc__)
    args = args[1:]
    allow = set()
    if args and args[0] == '--allow':
        allow = set(args[1].split(','))
        args = args[2:]
    if len(args) < 2:
        sys.exit(__doc__)
    sys.exit(1 if check_moves(args[0], args[1:], allow) else 0)
