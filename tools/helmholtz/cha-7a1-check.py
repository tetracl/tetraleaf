#!/usr/bin/env python3
"""Helmholtz CHA.7a1's check of the moves out of tetraleaf-exec/src/helmholtz/fmm.rs
(docs/helmholtz/tasks/CHA.7a1.md). Python 3.9, standard library only; it reads Rust, not the
harness's rows, so it needs nothing of tools/helmholtz/common.py.

    cha-7a1-check.py <old fmm.rs> <new fmm.rs> <costs.rs> <near.rs>

The old file: `git show a158ea44:tetraleaf-exec/src/helmholtz/fmm.rs`. It checks that

- the old file is the new one plus the moved lines: every line the new file drops is a moved line,
  and the new file adds only `use` lines (the re-exports and imports of the moved items);
- the moved lines, in order, are exactly the bodies of costs.rs and near.rs after their module
  docs and imports, but for `pub(super) ` before a private item, its fields and `fn of`, and the
  reference-style link definitions (a `///` line, then `/// [`X`]: super::X` lines) that let a
  link resolve from the new module;
- every link definition names the same item as the link it serves (`super::X` for `[`X`]`).

Exit status 0 and "ok" when every check holds.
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
    for line in added:
        if line and not re.match(r'^(pub )?use |^    [A-Za-z_0-9, ]+,?$|^\};$|^    [A-Z_a-z0-9]', line):
            errors.append(f'new fmm.rs adds a line that is not part of a use: {line!r}')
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
