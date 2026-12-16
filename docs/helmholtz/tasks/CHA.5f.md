# CHA.5f `Plan`'s near-rule forms folded

Started 2026-12-16 on `tbetcke/h-cha-5f`. Roadmap: "CHA.5f `Plan`'s near-rule forms folded. Split from CHA.5 on
2026-12-15 (review 2026-11-19, P6). *Done when:* `Plan`'s `with_near_rule` and `from_key_types_with_near_rule` folded
into the `with_rules` forms (`tetraleaf-plan`'s interface; constraint 1: Laplace's outputs bit for bit, D9 on locust and
Kathleen). *Needs:* CHA.5e. *Machines:* locust, Kathleen. *Sign-off:* the user, 2026-12-15: "Include, last, with D9
(Recommended)"." Proposal: none (HA); §2 constraint 1.

## Goal
`Plan` keeps five constructors, not seven: the two near-rule forms go, and their callers pass the rule in `PlanRules`.

## Acceptance (the roadmap's *Done when*, with constraint 1)
- `Plan::with_near_rule` and `Plan::from_key_types_with_near_rule` removed; every caller uses `Plan::with_rules` or
  `Plan::from_key_types_with_rules` with `PlanRules { near: Some(&rule), ..PlanRules::default() }`.
- Laplace's outputs bit for bit.
- Laplace within D9 on locust and Kathleen.

## Read first
- Review 2026-11-19, P6 (`docs/reviews/2026-11-19-H1.md`): "`Plan` has seven constructors. `with_near_rule` and
  `from_key_types_with_near_rule` have one use each in `src`, and the `with_rules` forms subsume them." Checked against
  the tree on 2026-12-16: still true. `src` has one caller of each (`tetraleaf-exec/src/fmm.rs`' `near_plan`, Laplace's
  near rule; `tetraleaf-plan/src/near_tests.rs`' `plan_with`), and `tests/mpi_regressions.rs` six of `with_near_rule`.
- `tetraleaf-plan/src/plan.rs` (`PlanRules`, the seven constructors): each removed form is a one-line call of its
  `with_rules` form with `PlanRules { near: Some(rule), ..PlanRules::default() }`.

## Changes
- `tetraleaf-plan`:
  - `src/plan.rs`: the two forms and their docs removed; the module docs' and `with_rules`' links name `with_rules`.
  - `src/lib.rs`, `src/near.rs`: doc links to `Plan::with_rules`.
  - `src/near_tests.rs`' `plan_with`, `tests/mpi_regressions.rs`' six calls: the `with_rules` forms.
  - `CLAUDE.md`: the near rule's row and `mpi_regressions`' row name the `with_rules` forms.
- `tetraleaf-exec/src/fmm.rs`: `near_plan` calls `Plan::with_rules(octree, &PlanRules { near: Some(&rule), ..default })`,
  the exact body of the removed form; the module docs' and `near_plan`'s docs name it.
- Docs: `docs/design/optimisation.md` (§8a's line) names the `with_rules` forms, with the old names until CHA.5f; the
  records keep the old names, `docs/design/workspace-structure.md`'s Phase 6 T12 lines among them (what was built).
- No new public item (no `PlanRules` shorthand), no convention, no dependency.

## Tests that prove it
- The near rule's tests, unchanged in what they check, now through the `with_rules` forms: `near_tests.rs`' 7 tests,
  `empty_tests.rs`, and `mpi_regressions`' `check_near_rule` and `check_near_v_rule` at 1, 2 and 4 ranks (the plans of
  the rule against the brute-force oracle, the one-rank plan bit for bit).
- Laplace's bits: the removed form was the call now written at its caller, so the plan and every output are the same
  by construction; the existing bit-identity tests cover it (`mpi_exec`, `mpi_threading`, `invariance` at 2 and 4
  ranks, `tests/operator`, the Laplace fixtures), and D9's ten runs report the errors equal on every row.

## Checks
`/verify` on the M6 (the Mac lane): fmt, Clippy (default, examples, workspace all targets), docs with `-D warnings`,
`cargo test` and `cargo test --workspace` at opt-level 1, the doc tests, the MPI list at 2 and 4 ranks
(`run-mpi-tests.sh`, `mpi_regressions`, `mpi_exec`, `mpi_threading`, `invariance` among them). No kernels, SIMD or
device change.

## Machine runs
D9 (constraint 1.4), as at CHA.7c, CH8.1d and CH8.6a: `tools/helmholtz/cha-7c-d9.sh` unchanged, five runs per side,
A B B A A B B A A B, A `main` (a detached checkout at the branch's base with its own target directory), B the branch;
tetraleaf-bench at N = 10⁶ on the cube, 10 timed evaluations after 2 warm-ups, host only, every core, its 13 rows (Auto
f32/f64 p = 3, 6, 8; Dense, Classes, Rotation f32/f64 p = 6; Auto f64 p = 6 untimed). The bench's Laplace FMM takes
the near rule by default (`NearRuleChoice::Auto`), so every row runs the changed call.
- locust: `tools/gh200/remote.sh`, `GATE=1` (the other lanes' runs), idle checked first.
- Kathleen: one `singlenode` job.
- Not on the M6 (no timed run there).
- Not re-measured: the C3S.4 P2P gate (tetraleaf-simd unchanged), the device benchmarks, the cost constants.

The reading, stated before the runs: per row the spread is max − min of `main`'s five run medians; the branch fails a
row if its median of medians is slower than `main`'s by more than the spread (a failing row may be repeated once, both
reported); faster passes with the errors equal in all ten runs. A row beyond the spread that a repeat confirms is
reported with the loops aligned (`-align-loops=64` on both sides, CH8.1d), and asked about as code placement only if
it falls within noise there.

## Constraints and risks
- Constraint 1 binds: `tetraleaf-plan` and Laplace's `Fmm` (`fmm.rs`' `near_plan`) are Laplace's paths. 1.1: no
  dispatch added; the call is the removed form's body. 1.2: no layout. 1.3: bits by construction and the tests above.
  1.4: D9 on locust and Kathleen.
- Risk: code placement. Moving the call into the generic `near_plan` (monomorphised in exec either way) may move
  host times by a few percent (CHA.7c, CH8.1d); the aligned repeat separates it.
- Risk: other callers outside the root workspace. `spikes/` checked by grep: none.

## Pending runs
(filled in step 6)

## Open questions
1. The shape, asked with the plan: remove both forms and write the `PlanRules` literal at each caller (no new item), or
   add a `PlanRules::near(rule)` shorthand. Signed off 2026-12-16: "PlanRules literal (Recommended)".
