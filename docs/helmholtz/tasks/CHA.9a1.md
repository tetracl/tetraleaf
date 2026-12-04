# CHA.9a1 tetraleaf-exec's CLAUDE.md

Started 2026-12-04 on `tbetcke/h-cha-9a1`. Roadmap: "CHA.9a1 tetraleaf-exec's CLAUDE.md. *Done when:*
CHA.9a's *Done when* for `tetraleaf-exec/CLAUDE.md` (1,915 lines): its rules and checks, one line per
feature, the whole file inside what the harness loads; each removed paragraph's rule kept or named in the
PR." CHA.9a: "each crate CLAUDE.md holds its rules and checks (about 150–250 lines), with one line per
feature naming its module docs and task record, the history in the task records and `progress.md`;
tetraleaf-exec's first, then -validate's and -tables'; no rule lost (each removed paragraph's rule kept or
named in the PR); documents only, one crate per PR." Proposal: none (section HA: the roadmap's *Done
when* with constraint 1 of §2). Review 2026-12-03, K11.

CHA.9a split on 2026-12-04 into CHA.9a1 (exec), CHA.9a2 (validate), CHA.9a3 (tables): its own *Done
when* says one crate per PR.

## Goal
Cut `tetraleaf-exec/CLAUDE.md` from a change log of 1,915 lines (167 KB) to its rules and checks, so
that the harness loads the whole file, and lose no rule.

## Acceptance (roadmap *Done when*, verbatim)
CHA.9a's *Done when* for `tetraleaf-exec/CLAUDE.md` (1,915 lines): its rules and checks, one line per
feature, the whole file inside what the harness loads; each removed paragraph's rule kept or named in the
PR. With constraint 1 (the HA preamble): no behaviour or default changes; documents only.

## Read first
- `docs/reviews/2026-12-03-H2.md` §2.6, K11, checked against the tree on 2026-12-04 at 31163a28: the
  file is 1,915 lines, 167,471 bytes; one `## Rules` section of lines 52–1,819 (about 45 "feature"
  paragraphs, most of them "Since Helmholtz CHx …" chains restating a task record, with test lists and
  debug costs), then "CUDA (Phase 4S)" (1,821), "Allowed dependencies" (1,895), "Test oracle" (1,906).
  The harness showed the file to line 1,703, inside the device path's rules.
- The module docs the new file points to (all present on `main`): `operator` (Data, Several charge
  vectors, Dipoles, Batched execution and order, The shared drivers, The batched M2L, The plane-wave
  M2L, P2P kernel, Threads, Scratch), `fmm` (Build, Evaluation, The output pass, Several ranks, Overlap,
  The near rule, …), `device` (Residency, Host fallback, the kinds by task, Transfer accounting, The
  device FMM, Autotune, Determinism, Errors, Threads, Several ranks), `tune`, `cost`,
  `helmholtz::operator` (Levels and units, Operators, P2P kernel, Leaf kernels, M2L, The tables' build,
  The table store, Execution, Yukawa, Pruning), `helmholtz::fmm` (Build, Evaluation, Determinism),
  `helmholtz::densities`; the private `driver.rs` and `pipeline.rs`.
- Every task record and report the old file cites exists (checked by script).
- `docs/design/device-path.md` §18 (the CUDA measurements of Phase 4S).

## Changes
`tetraleaf-exec/CLAUDE.md` only, rewritten; no code, test, manifest or other crate.
- Purpose naming both families; a short module map.
- Rules, kept: conventions and geometry, accumulation and scales, genericity and allocation, `unsafe`,
  the host drivers and pipeline as Laplace's paths (constraint 1), each bit identity and determinism
  guarantee the old paragraphs state ("keep it so"), the Helmholtz rules that are not obvious from the
  code (the readers of RCR's M2L tables behind the M2L dispatch; the kind read per level call; measurement
  settings never rules; a changed constant of the degree rule is a recalibration; the defaults that tests
  pin through `default_builder`), threading and BLAS, MPI and the test executables, the device path's
  rules, timing rules, the checks before finishing, the dependencies, the test oracle.
- One line per feature: the feature, its module docs, its task record(s) and its main check(s).
- Cut: the history ("since CHx", "until CHy"), the tests' detailed contents (in the task records and
  the tests), the debug costs per task (in the task records and progress entries), the measured numbers
  of "CUDA (Phase 4S)" (in `docs/design/device-path.md` §18 and the Phase 4S reports).
- A pointer to the full text before the cut: `git show 31163a28:tetraleaf-exec/CLAUDE.md`, as the
  roadmap points to its own history.
- The PR lists each removed paragraph with where its rule went (kept, the module docs, a task record).

## Tests that prove it
Documents only; no test changes. The checks are textual:
- the new file within the CHA.9a size (about 150–250 lines; the harness's limit is the hard bound);
- every "keep it so", "never", "must", "only" and "bit for bit" statement of the old file traced to the
  new file, a module doc or a record (a table in the PR); a script lists the old file's sentences with
  those words to drive the trace;
- every path, item and section the new file names exists (a script over its backticked paths and module
  doc headings).

## Checks
`/verify` (it should find a documents-only diff: no cargo check is due; it says so). The path check above.

## Machine runs
None.

## Constraints and risks
- Constraint 1: no code moves; Laplace untouched.
- Risk: a rule lost in the cut. Mitigation: the trace table, and a self-review subagent given the old
  file at 31163a28 and the new one, asked to find a rule present in the old and absent from both the
  new file and the module docs.
- Not in scope: CHA.9's rustdoc work, the other crate files (CHA.9a2, a3), the root CLAUDE.md.

## Pending runs
None.

## Results
- `tetraleaf-exec/CLAUDE.md`: 356 lines, 28,548 bytes (from 1,915 and 167,471). Above CHA.9a's "about
  150–250" by the feature list (about 45 lines) and the device path's checks, kept whole.
- `/verify`: `cargo fmt --all -- --check` passed; nothing else due (no Rust, manifest or rustdoc change).
- The path check: every path the file names exists (four templates or globs, each resolving).
- The self-review (a subagent, the old file at 31163a28 against the new one and the module docs): no
  technical rule lost; nine findings, all fixed or named in the PR (the progress entry lists them).

## Open questions
None.
