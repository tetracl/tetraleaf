# CHA.8a `tests/helmholtz_fmm.rs` split

Started 2026-12-04 on `tbetcke/h-cha-8a`. Roadmap: "CHA.8a `tests/helmholtz_fmm.rs` split. Review
2026-12-03, T2 (CHA.8's first file, split off). 6,979 lines behind one `#[test]` calling 49 checks, 130 s
at one rank at opt-level 1 on the M6; a failure hides the rest, and H5 adds checks. *Done when:* three or
four MPI-owning executables (the core, the M2L families, the near rules, Yukawa) over a shared
`tests/helmholtz_common/`, each in `run-mpi-tests.sh`'s list, CI's MPI jobs and `run-tests-rustfft` where
it runs `helmholtz_fmm`, and the root and crate CLAUDE.md files; every check kept, moves only; the jobs'
times against their limits." Proposal: none (section HA: the roadmap's *Done when* with constraint 1 of
§2). Review 2026-12-03, T2 (checked against the tree: 6,979 lines, one `#[test]`, unchanged since).

## Goal
Split tetraleaf-exec's `tests/helmholtz_fmm.rs` into four MPI-owning test executables over a shared
module, moving code only, so that a failure in one family no longer hides the others' checks.

## Acceptance (roadmap *Done when*, verbatim)
"three or four MPI-owning executables (the core, the M2L families, the near rules, Yukawa) over a shared
`tests/helmholtz_common/`, each in `run-mpi-tests.sh`'s list, CI's MPI jobs and `run-tests-rustfft` where
it runs `helmholtz_fmm`, and the root and crate CLAUDE.md files; every check kept, moves only; the jobs'
times against their limits."

## Read first
- `tetraleaf-exec/tests/helmholtz_fmm.rs`: module docs (lines 1–148), helpers (150–760), 49 `check_*`
  functions and 11 scenario lists, the one `#[test]` (6,708–6,979).
- `.github/scripts/run-mpi-tests.sh` (`TARGETS`), `.github/workflows/run-tests.yml` (`run-tests-mpi`,
  `run-tests-rustfft`'s `MPI_TESTS_ONLY`), root `CLAUDE.md` ("Checks"), `tetraleaf-exec/CLAUDE.md`
  ("Helmholtz's paths", "Features", "Tests and MPI", "Before finishing"), `.claude/skills/verify`.
- Precedent for shared test modules: `tests/output_common/mod.rs` (item `allow(dead_code)` with reason).

## Changes
tetraleaf-exec's tests, CI wiring and documents only; no library code, no manifest.

Executables (each one `#[test]` initialising MPI at `Threading::Funneled`, its checks in the old order):
- `tests/helmholtz_fmm.rs`, **the core** (the name kept, so the records' commands still run): `check` on
  every scenario, the P2P kernels, the batched P2M and L2P, the empty-box rule (with `check` on the
  sphere), the leaf size, the defaults (with the build timings), two vectors, real charges, the errors.
- `tests/helmholtz_m2l.rs`, **the M2L families**: Dense, Classes, Batched, Auto and its term, the
  exponential M2L (Auto's waves, the buffer, the split), the resolving degree and raised levels, RCR by
  pairs, the diagonal form (store, tables, φ step, time rule, interpolated build, timings), the time
  rule's raised levels, the M2L overrides, leaves on the form's levels, the table store and the M2L
  families in a store.
- `tests/helmholtz_near.rs`, **the near rules**: V pairs as near pairs, W and X pairs, the V rule after the
  plan, the V rule's price on raised levels.
- `tests/helmholtz_yukawa.rs`, **Yukawa**: its scenarios' `check`, vectors, `check_yukawa`, leaf kernels;
  Auto's Batched rule and term, P2P kernels, Dense, Classes, Batched, RCR by pairs; its waves (by the
  term, by the cost model), its near-rule constants and V price (with real and complex k ignoring them),
  pruning (and none on real and complex k).

Shared `tests/helmholtz_common/`:
- `mod.rs`: the constants, `Rng`, `Layout`, points, values, sharing and agreement helpers, `bits`,
  `assert_same`, `Scenario`, `Inputs`, the builders, `run`, `errors`, `check_one_rank`, `difference`,
  the cost constants two executables use (`FREE_DIAGONAL`, `FREE_RCR`), and the scenario lists more than
  one executable reads (`scenarios`, `sphere_scenario`, `yukawa_scenarios` and its derived lists).
- `checks.rs`: the checks the core and Yukawa share (`check`, `check_kernels`, `check_leaf_kernel`,
  `check_vectors`).
- `m2l.rs`: the checks the M2L families and Yukawa share (`check_tables`, `check_auto`,
  `check_batched_term`, `check_plane_wave` with its helpers, `check_m2l_raise`, `check_rcr_split`, the
  M2L and wave timings' checks).
- Each executable declares `mod helmholtz_common;` with `#[allow(dead_code, reason = "…")]` on the
  declaration: each uses a part of the shared module (the attribute is scoped to the shared module, the
  executables' own code stays fully linted; precedent `output_common`'s item allow).
- Items move with their text unchanged but for `pub` (and `pub(crate)` fields) where shared; the module
  docs split by executable, each paragraph with its checks; cross-check assertions (`by_term`, `chunked`,
  the empty boxes' counts, the V and W/X counts, the diagonal's mixed level, the form's leaves, Yukawa's)
  with their checks.

CI and documents:
- `run-mpi-tests.sh`: `TARGETS` gains `helmholtz_m2l`, `helmholtz_near`, `helmholtz_yukawa` after
  `helmholtz_fmm`; the comment names them.
- `run-tests.yml`'s `run-tests-rustfft`: `MPI_TESTS_ONLY` names the four (the same coverage under the
  feature as before; question 1 offers narrowing to `helmholtz_m2l`, the one with `check_phi_step`).
- Root `CLAUDE.md` ("Checks": `run-tests-mpi`'s list, `run-tests-rustfft`), `tetraleaf-exec/CLAUDE.md`
  (the executables, which file holds which check, the time rule's record), `.claude/skills/verify` where
  it names the executable's time.

## Tests that prove it
Moves only; the proof is that nothing changed:
- **Every item moved unchanged**: a script compares each top-level item of the old file (at `main`) with
  its one copy in the new files, text equal but for `pub`; every item found exactly once (no copy left
  behind, none dropped).
- **Every check kept**: the call list of the old `#[test]` (each `check_*` call with its arguments and
  each assertion) against the union of the four new `#[test]`s, a multiset equal by script.
- **Same results**: the four executables' stdout at 1 rank (opt-level 1) against the old executable's
  on `main`: every printed line (errors, choices, counts) the same, timings excepted; and at 2 and 4
  ranks by `run-mpi-tests.sh` (all pass).
- Rank-0-empty, bit-for-bit and one-rank checks inside the checks are unchanged code.

## Checks
`/verify` for a tests-and-CI change of tetraleaf-exec: fmt, Clippy (workspace, all targets, and
`--features rustfft` for tetraleaf-exec), the tests at opt-level 1, the docs, `run-mpi-tests.sh` at 2 and
4 ranks for the MPI list, the rustfft build of the four at 1 and 2 ranks. The jobs' times from the PR's
CI run against `timeout-minutes` (run-tests-mpi's build 20 min and run 25 min, a launch 900 s;
run-tests-rustfft's build 20 and run 25; run-tests 45).

## Machine runs
None (moves only; CI's runners give the jobs' times).

## Constraints and risks
- Constraint 1: no library code; Laplace's tests and paths untouched.
- Risk: a check silently dropped or changed in the move. Mitigation: the item and call-list scripts
  above, and the output comparison.
- Risk: dead-code warnings from the shared module. Handled by the scoped `allow` above, stated in the PR.
- Build time: three more test executables compile the shared module (about 2,400 lines); measured in CI.

## Results
- Split (moves only): the core `helmholtz_fmm.rs` 648 lines, `helmholtz_m2l.rs` 1,994,
  `helmholtz_near.rs` 857, `helmholtz_yukawa.rs` 1,490, over `helmholtz_common/mod.rs` 684, `checks.rs`
  287 and `m2l.rs` 1,214.
- `tools/helmholtz/tasks/cha-8a-check.py moves` against `git show f36be06c:tetraleaf-exec/tests/helmholtz_fmm.rs`:
  101 items each way, each once and equal but for `pub`, 0 problems; 75 test statements each way, none
  lost or added. The self-review checked further by hand: every item byte-identical but for a leading
  `pub`; each new test's statements in the old order; every cross-check assertion with its checks.
- Output: the old executable (opt-level 1, one rank, the M6) and the four new ones print the same 282
  lines (`cha-8a-check.py output`, durations masked).
- Runs (`run-mpi-tests.sh`, opt-level 1, the M6, `HWLOC_COMPONENTS=-darwin`), all passed; seconds per
  launch (the one-rank run beside Clippy builds, so loaded; the old file took 122 s quiet there):

  | executable | 1 rank | 2 ranks | 4 ranks |
  |---|---|---|---|
  | `helmholtz_fmm` (core) | 9.3 | 7.8 | 8.2 |
  | `helmholtz_m2l` | 65.6 | 50.6 | 48.9 |
  | `helmholtz_near` | 12.6 | 6.2 | 5.9 |
  | `helmholtz_yukawa` | 64.3 | 50.9 | 44.8 |

- The jobs' times against their limits, from the PR's CI run 47385338735 (all passed). Seconds per launch,
  against 900 s a launch:

  | executable | run-tests-mpi 2 ranks | 4 ranks | run-tests-rustfft 1 rank | 2 ranks | run-tests (1 rank) |
  |---|---|---|---|---|---|
  | `helmholtz_fmm` | 13.9 | 31.6 | 16.5 | 19.4 | 12.2 |
  | `helmholtz_m2l` | 78.4 | 174.8 | 110.6 | 115.5 | 80.4 |
  | `helmholtz_near` | 15.6 | 32.8 | 18.6 | 20.5 | 15.3 |
  | `helmholtz_yukawa` | 83.9 | 153.7 | 138.3 | 116.7 | 109.9 |
  | sum | 192 | 393 | 284 | 272 | 218 |
  | the old `helmholtz_fmm` on `main` (run 47324121517) | 199 | 461 | 366 | 348 | |

  Steps against their limits: run-tests-mpi's build 1.5 and 1.8 min (limit 20), its run 3.7 min at 2 ranks
  and 7.5 at 4 (25); run-tests-rustfft's build 1.6 min (20), its run 9.3 (25); run-tests' test step 12.0
  min, the job 13.2 (45); run-tests-mpi's jobs 5.8 and 9.8 min (60), run-tests-rustfft 12.1 (45). The
  longest launch is now 175 s against 461 s before; every time is below a third of its limit.
- After question 1's sign-off, `run-tests-rustfft` builds and runs `helmholtz_m2l` alone (111 and 116 s
  at 1 and 2 ranks above, against the four's 284 and 272 s).

## Pending runs
None.

## Open questions
1. `run-tests-rustfft` runs all four executables under the feature (the same coverage as before). Only
   `helmholtz_m2l` holds the φ step's rustfft check (`check_phi_step`); narrowing to it would cut the job's
   run by about two thirds. Recommended: narrow, in this PR after sign-off, or leave as is.
   **Signed off 2026-12-04, the user: "Q1 as recommended".** `run-tests-rustfft`'s `MPI_TESTS_ONLY` is
   `helmholtz_m2l` alone (its step "Build the Helmholtz M2L tests with the feature"); root and exec
   `CLAUDE.md` say so. The other three executables hold no code under the feature, so no check leaves
   the job: they still run without it in run-tests-mpi and run-tests.
