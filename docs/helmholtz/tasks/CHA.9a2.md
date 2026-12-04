# CHA.9a2 tetraleaf-validate's CLAUDE.md

Started 2026-12-04 on `tbetcke/h-cha-9a2`. Roadmap: "CHA.9a2 tetraleaf-validate's CLAUDE.md. *Done
when:* the same for `tetraleaf-validate/CLAUDE.md` (1,027 lines). *Needs:* CHA.9a1 (its form)." CHA.9a:
"each crate CLAUDE.md holds its rules and checks (about 150–250 lines), with one line per feature naming
its module docs and task record, the history in the task records and `progress.md`; … no rule lost (each
removed paragraph's rule kept or named in the PR); documents only, one crate per PR." Proposal: none
(section HA: the roadmap's *Done when* with constraint 1 of §2). Review 2026-12-03, K11.

## Goal
Cut `tetraleaf-validate/CLAUDE.md` from a change log of 1,027 lines (about 80 KB) to its rules and
checks, in CHA.9a1's form, and lose no rule.

## Acceptance (roadmap *Done when*, verbatim)
"the same for `tetraleaf-validate/CLAUDE.md` (1,027 lines)": its rules and checks (about 150–250 lines),
one line per feature naming its module docs and task record, the history in the task records and
`progress.md`; no rule lost (each removed paragraph's rule kept or named in the PR); documents only.

## Read first
- The file at 340c8665: 1,027 lines. Its rules are 15 lines ("Rules"), "Allowed dependencies" (a
  per-phase list of what each task added), and a closing paragraph on MPI and results; between them
  about 60 paragraphs, one per task from Phase 5 T6 to Helmholtz CH2.5, each listing the harness's new
  fields, options, scripts and its report. Rules hide inside them (the `Case::new` settings named so that
  earlier reports' runs repeat; `Case::defaults` the library's defaults bit for bit; refusals before MPI
  starts; `point:` lines readable old and new; `Row::memory` a lower bound; the workloads ported from
  the census spike; `HarnessError` on every rank before any collective).
- CHA.9a1's form: `tetraleaf-exec/CLAUDE.md` on `main`, its record `docs/helmholtz/tasks/CHA.9a1.md`
  and PR #298 (the trace table).
- The module docs the new file points to: `lib.rs` ("Contents"), `scaling`, `helmholtz_accuracy`,
  `helmholtz_boxes`, `helmholtz_calibration`, `helmholtz_fmm3d`, `helmholtz_workloads`,
  `helmholtz_yukawa_pairs`, `fmm_accuracy`, `calibration`, `accuracy`, `metrics`, `p2p_kernels`,
  `peaks`, `device_fmm`, `p2p_device`; the examples' own docs; `Cargo.toml`'s example comments.

## Changes
`tetraleaf-validate/CLAUDE.md` only, rewritten; no code, test, manifest or other crate.
- Purpose; a map of the modules and examples (which run on ranks, which are MPI-free, which need `gpu`,
  which are registered).
- Rules: the crate's place in the graph; measurement, never assertion of timings; seeded and
  deterministic; MPI (any rank count, shares, sharded oracle, rank 0 prints, refusals on every rank
  before any collective); the Helmholtz harness (`Case::new` against `Case::defaults`, new settings and
  columns, the refusals before MPI starts, `point:` lines, the memory column); reports and scripts
  (`results/`, `tools/helmholtz/`, `tools/scaling/run.sh`); the spikes that depend on it.
- One line per feature: the feature, its module docs or example, its task record or report, its check.
- The checks before finishing, the dependencies (as they are, not by phase), the test oracle.
- A pointer to the full text: `git show 340c8665:tetraleaf-validate/CLAUDE.md`.
- Cut: the per-task lists of fields, options and summary keys (in the module and example docs, the task
  records and the reports), the test-time records per task (in the task records).

## Tests that prove it
Documents only. Textual checks: the size; a trace table (each old paragraph → where its rule went: kept,
module docs, record, or dropped as obsolete, named); every path and item the new file names exists
(script).

## Checks
`/verify` (documents only: `cargo fmt --all -- --check`; nothing else due). The path check.

## Machine runs
None.

## Constraints and risks
- Constraint 1: no code; Laplace untouched.
- Risk: a rule lost. Mitigation: the trace table and a self-review subagent given the old file at
  340c8665, the new one and the module docs.
- Not in scope: rustdoc (CHA.9), tetraleaf-tables' file (CHA.9a3).

## Pending runs
None.

## Results
- `tetraleaf-validate/CLAUDE.md`: 194 lines, 14966 bytes (from 1,027 lines, 81347 bytes).
- `/verify`: `cargo fmt --all -- --check` passed; nothing else due (no Rust, manifest or rustdoc change).
- The path check: every path and item the file names exists (by script).
- The self-review (a subagent, the old file at 340c8665 against the new one, the module docs and the
  code): no claim false after its fixes; thirteen findings, all applied (the progress entry lists them).
  Its trace table is the PR's.

## Open questions
None.
