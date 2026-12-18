#!/usr/bin/env python3
"""Helmholtz CHA.7a1's check of the moves out of tetraleaf-exec/src/helmholtz/fmm.rs
(docs/helmholtz/tasks/CHA.7a1.md). Python 3.9, standard library only; it reads Rust, not the
harness's rows, so it needs nothing of tools/helmholtz/common.py.

    cha-7a1-check.py <old fmm.rs> <new fmm.rs> <costs.rs> <near.rs>

The old file: `git show a158ea44:tetraleaf-exec/src/helmholtz/fmm.rs`. It checks that

- the old file is the new one plus the moved lines: every line the new file drops is a moved line
  (or an import of only the moved items), and the new file adds only whole `use` statements: one
  `pub use super::costs::{…}` naming exactly costs.rs's public items, and `use super::near::…`;
- the moved lines, as a multiset of items (an item: a blank line, then a line at column 0; the
  move reorders three of them), are exactly the bodies of costs.rs and near.rs after their module
  docs and imports, but for `pub(super) ` before a private item, its fields and `fn of`, and the
  reference-style link definitions (a `///` line, then `/// [`X`]: super::X` lines) that let a
  link resolve from the new module;
- every link definition names the same item as the link it serves (`super::X` for `[`X`]`).

Exit status 0 and "ok" when every check holds. Not covered (the compiler covers them): the
module docs and imports of costs.rs and near.rs, and the old file's import lines it drops.
"""
import difflib
import re
import sys

DEF = re.compile(r'^\s*/// \[`([A-Za-z_:]+)`\]: super::([A-Za-z_:]+)$')
VIS = re.compile(r'^(\s*)pub\(super\) ')


def body(path):
    """The lines after the module docs and the `use` block, normalised: `pub(super) ` dropped and
    the link definitions (with the empty `///` line before them) removed."""
    lines = open(path).read().split('\n')
    i = 0
    while lines[i].startswith('//!') or lines[i] == '':
        i += 1
    # The `use` groups (rustfmt may wrap one over several lines), blank lines between them.
    while (lines[i].startswith('use ') or lines[i].startswith('    ') or lines[i] == '};'
           or lines[i] == ''):
        i += 1
    out = []
    errors = []
    for line in lines[i:]:
        m = DEF.match(line)
        if m:
            if m.group(1) != m.group(2):
                errors.append(f'{path}: link {m.group(1)} defined as super::{m.group(2)}')
            if out and out[-1].strip() == '///':
                out.pop()
            continue
        out.append(VIS.sub(r'\1', line))
    return out, errors


def main(old, new, costs, near):
    old_lines = open(old).read().split('\n')
    new_lines = open(new).read().split('\n')
    errors = []
    removed, added = [], []
    for tag, i1, i2, j1, j2 in difflib.SequenceMatcher(None, old_lines, new_lines,
                                                         autojunk=False).get_opcodes():
        if tag in ('delete', 'replace'):
            removed.append(old_lines[i1:i2])
        if tag in ('insert', 'replace'):
            added += new_lines[j1:j2]
    # The added lines are whole `use` statements and blank lines only: each statement starts at
    # column 0 with `use ` or `pub use ` and ends at the first line ending in `;`.
    statements = []
    current = None
    for line in added:
        if current is None:
            if line == '':
                continue
            if not re.match(r'^(pub )?use ', line):
                errors.append(f'new fmm.rs adds a line outside a use statement: {line!r}')
                continue
            current = line
        else:
            current += '\n' + line
        if current.endswith(';'):
            statements.append(current)
            current = None
    if current is not None:
        errors.append(f'new fmm.rs adds an unfinished use statement: {current!r}')
    # The one `pub use` re-exports exactly the public items of costs.rs, and every other
    # added `use` is private and of super::near.
    public = set(re.findall(r'^pub (?:struct|enum|const|fn|static|type) ([A-Za-z_0-9]+)',
                            open(costs).read(), re.M))
    reexports = [st for st in statements if st.startswith('pub use ')]
    if len(reexports) != 1 or not reexports[0].startswith('pub use super::costs::{'):
        errors.append(f'expected one `pub use super::costs::{{…}}`, found {reexports!r}')
    else:
        names = set(re.findall(r'[A-Za-z_0-9]+', reexports[0][len('pub use super::costs::{'):]))
        if names != public:
            errors.append(f're-exports {sorted(names ^ public)} differ from costs.rs\'s public items')
    # Any other added `use` is an old import with names dropped (those of the moved items).
    removed_uses = [l for run in removed for l in run if l.startswith('use ')]
    def split_use(st):
        m = re.match(r'^use ([A-Za-z_0-9:]+)::\{([^}]*)\};$', st.replace('\n', ' '))
        return (m.group(1), set(re.findall(r'[A-Za-z_0-9]+', m.group(2)))) if m else (st, set())
    for st in statements:
        if not st.startswith('use ') or st.startswith('use super::near::'):
            continue
        path, names = split_use(st)
        if not any(split_use(old)[0] == path and names < split_use(old)[1]
                   for old in removed_uses):
            errors.append(f'new fmm.rs adds an unexpected use: {st!r}')
    # The moved runs, less the old use lines the new file trimmed (HashMap, MortonKey).
    moved = []
    for run in removed:
        if all(l.startswith('use ') for l in run):
            continue
        moved += run
    # The blank line between two moved runs and around them is not part of either body.
    while moved and moved[0] == '':
        moved.pop(0)
    while moved and moved[-1] == '':
        moved.pop()
    c, ec = body(costs)
    n, en = body(near)
    errors += ec + en
    # The two bodies hold the old runs as whole items (a blank line, then a line at column 0,
    # starts one): compare the items as a multiset, each item's text whole.
    def items(lines):
        text = '\n'.join(lines).strip('\n')
        return re.split(r'\n\n(?=\S)', text)
    old_items = items(moved)
    new_items = items(c) + items(n)
    norm = lambda s: s.strip('\n')
    old_set = sorted(norm(x) for x in old_items)
    new_set = sorted(norm(x) for x in new_items)
    if old_set != new_set:
        for line in difflib.unified_diff('\n'.join(old_set).split('\n'),
                                         '\n'.join(new_set).split('\n'), 'moved', 'new', n=1):
            errors.append(line)
    print(f'{len(moved)} lines moved, {len(c)} + {len(n)} in costs.rs and near.rs '
          f'(normalised), {len(added)} lines added to fmm.rs')
    if errors:
        print('\n'.join(errors[:80]))
        return 1
    print('ok')
    return 0


if __name__ == '__main__':
    sys.exit(main(*sys.argv[1:]))
