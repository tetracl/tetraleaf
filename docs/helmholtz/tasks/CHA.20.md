# CHA.20 Kathleen's strict check at opt-level 1

Started 2026-12-15 on `tbetcke/h-cha-20`. Roadmap: "CHA.20 Kathleen's strict check at opt-level 1" (added at the HR, H0
and H8 gate, review 2026-12-14, G5; the user, 2026-12-14: "Accept all (Recommended)"). Proposal: none (a task of
"Architecture and cleanup (HA)": its acceptance is the roadmap's *Done when* with constraint 1; no issue, no `Part of`).

## Goal
`check.sbatch`'s test steps build at CI's opt-level 1 by default, so that `check.sbatch root strict` completes within its
four hours instead of running out inside `cargo test --workspace`.

## Acceptance (the roadmap's *Done when*, verbatim)
"`check.sbatch`'s test steps build at CI's opt-level 1 in `target/opt1` by default (as `mpi.sbatch` since CHA.18), its log
naming the profile, `tools/kathleen/README.md` and the root `CLAUDE.md` updated; one `check.sbatch root strict` completing
within its limit."

## Read first
- `docs/reviews/2026-12-14-H8.md`, G5 (checked against the tree: `check.sbatch` sets no profile; `mpi.sbatch` exports
  `CARGO_PROFILE_DEV_OPT_LEVEL=1`, `CARGO_PROFILE_DEV_DEBUG=line-tables-only`, `CARGO_TARGET_DIR=target/opt1` unless the
  submission exports others, and prints them in a `=== dev profile` line).
- `tools/kathleen/jobs/check.sbatch`, `mpi.sbatch`, `lib.sh` (`step` runs a one-string command through `bash -c`, so an
  environment prefix applies to that step alone).
- CI (`.github/workflows/run-tests.yml`): `run-tests`' test and doc-test steps at opt-level 1 with line tables only;
  Clippy and `cargo doc` without (no codegen of the tests); `run-tests-simd` at the default opt-level 0.
- `/verify` (`.claude/skills/verify/SKILL.md`, "Always"): Clippy and the docs at opt-level 0 in `target/`, the tests at
  opt-level 1 in `target/opt1`.
- `tetraleaf-validate/results/helmholtz-ch8-1d.md`: job 691283, `root strict` at opt-level 1 set by hand, 36 minutes.

## Changes
- `tools/kathleen/jobs/check.sbatch`: the two test steps of `root` and `strict` (`cargo test`, `cargo test --workspace
  --no-fail-fast`), the steps that build the tests in the dev profile as CI's `run-tests` does, run with
  `CARGO_PROFILE_DEV_OPT_LEVEL` (1), `CARGO_PROFILE_DEV_DEBUG` (`line-tables-only`) and `CARGO_TARGET_DIR`
  (`target/opt1`), each the submission's where it exports one (`TEST_TARGET_DIR` for the directory, since an exported
  `CARGO_TARGET_DIR` would move every step). The other steps keep `target/` at opt-level 0: Clippy and `cargo doc` as in CI
  and `/verify`, `simd-test` as CI's `run-tests-simd`, the release steps (the dev profile's variables do not reach them).
  The job prints a `=== test steps' dev profile` line at its start, and each test step's command line names the
  variables. The header says so.
- `tools/kathleen/jobs/mpi.sbatch`'s header and README's "Timeouts": `target/opt1` is now shared with `check.sbatch`'s
  tests at the same profile (what the run below finds about re-linking decides the wording).
- `tools/kathleen/README.md`: the jobs table's `check.sbatch` row, "Timeouts", the cleanup paragraph if needed.
- Root `CLAUDE.md`, "Checks", the Kathleen block: `check.sbatch`'s tests at CI's opt-level 1 in `target/opt1`.
- Code, public API, conventions, dependencies, `tetraleaf-plan`: none.

## Tests that prove it
A tools change: no Rust test. The jobs are its test.
- `bash -n tools/kathleen/jobs/check.sbatch` on the M6.

## Checks
`/verify` for a change of `tools/` and documentation only: `bash -n` of the job scripts; no cargo check is needed on the
M6 (no Rust file changes); the Kathleen jobs below are the checks of the scripts.

## Machine runs
Kathleen, correctness only, no time decides anything but the job's limit:
1. `check.sbatch root strict` (`singlenode`, its four hours) on the branch's tree, nothing exported: every step passes, the
   log names opt-level 1 and `target/opt1` for the two test steps, and the job ends within its limit. Its steps' times go
   in the record.
2. After it, in the same tree, `mpi.sbatch 1 2` (`singlenode`): its build into the shared `target/opt1`, read for
   `Compiling` lines (a re-link of the octree examples or the tests `check.sbatch` built means the two jobs must not run
   at once in one tree; none means they share the build). Every launch passes.

**The reading, set before the runs:** acceptance needs run 1's every step passed and its end within 04:00:00. The
`--time` stays 04:00:00 unless run 1's `root strict` takes above two thirds of it (160 min), when the default groups'
limit is raised (the project's margin for limits).

## Constraints and risks
- Constraint 1: no file of Laplace's paths; the job builds the same tests at CI's profile, which keeps debug assertions
  and overflow checks on and changes no float result (root `CLAUDE.md`, "Checks"). No Laplace output can change.
- Quota: `target/opt1` already exists in trees that ran `mpi.sbatch`; a tree's `target/debug` from `check.sbatch` shrinks
  to Clippy's and the docs' metadata. README's cleanup paragraph already names `target/opt1`.

## Pending runs

## Open questions
