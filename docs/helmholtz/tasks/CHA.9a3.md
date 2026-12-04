# CHA.9a3 tetraleaf-tables' CLAUDE.md cut to its rules

Started 2026-12-04 on `tbetcke/h-cha-9a3`. Roadmap: "CHA.9a3 tetraleaf-tables' CLAUDE.md. *Done when:*
the same for `tetraleaf-tables/CLAUDE.md` (522 lines). *Needs:* CHA.9a1." Proposal: none (section HA:
the roadmap's *Done when* with constraint 1 of §2). Review 2026-12-03, K11.

## Goal
Cut `tetraleaf-tables/CLAUDE.md` from 522 lines (about 45 KB, most of it one "Rules" bullet per
Helmholtz task) to its rules and checks, in CHA.9a1's and CHA.9a2's form, and lose no rule.

## Acceptance (roadmap *Done when*, verbatim from CHA.9a)
"each crate CLAUDE.md holds its rules and checks (about 150–250 lines), with one line per feature naming
its module docs and task record, the history in the task records and `progress.md`; … no rule lost (each
removed paragraph's rule kept or named in the PR); documents only, one crate per PR."

## Read first
- The file at c5331c30: 522 lines. A 36-line purpose paragraph listing every task that added a module;
  "Rules" of 464 lines, of which the four "exceptions" (`plane_wave`, `helmholtz`, `helmholtz::diagonal`,
  `helmholtz::leaf`) take 370, each a run of "Since Helmholtz CHx.y" paragraphs with the tests' names,
  measured errors and run times; then the general rules (layout, determinism and parts, generic, order
  restated, error measures, test time, before finishing), "Allowed dependencies", "Test oracle".
- The form: `tetraleaf-exec/CLAUDE.md` and `tetraleaf-validate/CLAUDE.md` on `main`, their records
  (`CHA.9a1.md`, `CHA.9a2.md`) and PRs #298 and #299 (the trace tables).
- The module docs the new file points to: `lib.rs` ("Rules for every table", "Error measures",
  "Contents"), `plane_wave`, `helmholtz` ("Levels and units", "The stored form", "Yukawa"),
  `helmholtz::{store, range, dense, batched, classes, leaf}`, `helmholtz::diagonal::{mod, level,
  transfer, symmetry}`, `helmholtz::plane_wave::{quadrature, pair, merge}`, `parts`, `cache`.

## Changes
`tetraleaf-tables/CLAUDE.md` only, rewritten; no code, test, manifest or other crate.
- Purpose and where things are (module docs, task records, the full old text by `git show`).
- A map of the modules (Laplace families, the plane-wave M2L, the Helmholtz family).
- Rules: tables from the oracle in f64 and the four exceptions, each stated once as a rule (what it
  restates and keeps in step with, its trusted path and bound, its order-of-operations rule: `mul_add`
  where a SIMD kernel restates the chain, none elsewhere); keys of exact integers, never floats; the
  `TableStore`'s keys hold every input; builds deterministic, parts on a caller's map bit for bit; layout
  and accumulation; generic, no allocation in applications; order restated from §3.12; the f64 range.
- One line per feature: module docs, task record, tests (and the ignored studies with their times).
- Tests (error measures, debug run under a minute, ignored large-p, the hash checks at a change),
  before finishing, allowed dependencies (rlst's line corrected: C6.2 was dropped at Phase 6 T1), oracle.
- Cut: the per-task test lists, measured errors and run times (in the module docs, the tests' docs and
  the task records); the purpose paragraph's task list.

## Tests that prove it
Documents only. Textual checks: the size; a trace table (each old paragraph to where its rule went:
kept, module docs, record, or dropped as obsolete, named); every path and item the new file names exists
(script).

## Checks
`/verify` (documents only: `cargo fmt --all -- --check`; nothing else due). The path check.

## Machine runs
None.

## Constraints and risks
- Constraint 1: no code; Laplace untouched.
- Risk: a rule lost. Mitigation: the trace table and a self-review subagent given the old file at
  c5331c30, the new one, the module docs and the code.
- Not in scope: rustdoc (CHA.9; `lib.rs`'s "Serial and deterministic" predates `parts`, noted for it).

## Pending runs
None.

## Results
- `tetraleaf-tables/CLAUDE.md`: 223 lines, 17,793 bytes (from 522 lines, about 45 KB).
- `/verify`: `cargo fmt --all -- --check` passed; nothing else due (no Rust, manifest or rustdoc change).
- The path check: every item, test, file and script the file names exists (by script and by the
  self-review).
- The self-review (a subagent, the old file at c5331c30 against the new one, the module docs and the
  code): no rule lost; ten findings, nine applied in the file (the progress entry lists them), the tenth
  (`lib.rs`'s rustdoc) added to CHA.9's line. Its trace table is the PR's.

## Open questions
None.
