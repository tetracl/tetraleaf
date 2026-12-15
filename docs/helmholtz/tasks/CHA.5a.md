# CHA.5a The default degree rule in literals; the superseded items kept and marked

Started 2026-12-15 on `tbetcke/h-cha-5a` (the Mac lane, off the priority list; the user named it, "/next-task
CHA.5a"). Split from CHA.5 on this branch (the size rule): CHA.5a takes the H5 gate's second run's P18 and P19 parts
(review 2026-12-08), the rest of CHA.5 stays on its line. Proposal: none (section HA: the *Done when* with
constraint 1).

## Goal
`DegreeRule::CALIBRATED` and `CH5_4B_COMPLEX` written with literal fields and the historical rules derived from them,
the superseded items kept and marked, `DiagonalTolerance`'s `#[default]` the builder's, every output bit for bit.

## Acceptance (the roadmap's CHA.5a, written at the split)
`DegreeRule::CALIBRATED` (and `CH5_4B_COMPLEX`) with literal fields, the historical rules derived from it in exec;
`DiagonalTolerance::Fmm`, `DegreeRule::CH5_1B`, `CH5_1B_COMPLEX`, `--diagonal fmm` and `--rule ch5-1b` kept,
documented as superseded; `HelmholtzOperator`'s own defaults kept and documented, `DiagonalTolerance`'s `#[default]`
moved to `Level`. Every output bit for bit; Laplace untouched.

## Sign-offs (the user, 2026-12-15, given in this session, before the plan)
- "Keep, marked (Recommended)": the five superseded items stay as named measurement settings, documented as
  superseded with the task that replaced them.
- "Keep, fix #[default] (Recommended)": the operator keeps its own defaults (Rotation, the form `Off`,
  `DiagonalTolerance::Fmm`), documented as differing from the builder's on purpose; `DiagonalTolerance`'s `#[default]`
  becomes `Level`.
- "Stay in exec, derived (Recommended)": the historical rules stay in exec, each written as `CALIBRATED` with the fields
  that differed. This departs from the H4 gate's second run's P12 ("moved to `tetraleaf_validate::helmholtz_calibration`"):
  exec's own tests need them, and exec cannot depend on validate.

## Read first
- Review 2026-12-08, P18 and P19 (checked on 2026-12-15).
- `helmholtz/degree.rs`: `CALIBRATED` = `CH2_3D2` + the complex term; `CH2_3D2` = `CH4_8B` + Yukawa's term; `CH4_8B` =
  `CH4_3C3` + margin 1; `CH5_4B_COMPLEX` = `CH5_1B_COMPLEX` + the field norm. So the default is read through three
  superseded rules and one superseded term.
- `helmholtz/operator_diagonal.rs`: `DiagonalTolerance`'s `#[default]` is `Fmm`. `DiagonalSettings`' default names
  `Fmm` explicitly, and nothing calls `DiagonalTolerance::default()` (grep, 2026-12-15).

## Changes
`tetraleaf-exec` only (`helmholtz/degree.rs`, `helmholtz/operator_diagonal.rs`, `helmholtz/operator.rs`' docs), its
tests, `tetraleaf-exec/CLAUDE.md` (the operator's defaults), and the help text of `tetraleaf-validate`'s
`helmholtz_accuracy` and `helmholtz_boxes` for the two flags.
- `CALIBRATED`: every field a literal (γ 0.30, α 0.25, β 2.60, C 2.00, a −0.55, b −4.66, d 2, cap 0.82, margin 1, Yukawa
  term `CH2_3D2_YUKAWA`, `Scaled(CH5_4B_COMPLEX)`). Its docs give the fields' sources (CH3.3 plateau, CH4.3c3 branch,
  CH4.8b margin, CH2.3d2 term, CH5.4b2 term).
- Each historical rule is `CALIBRATED` with what differed: `CH5_1B` (the CH5.1b term), `CH2_3D2` (`RealPart`), `CH4_8B`
  (no terms), `CH2_3D1` (CH2.3d1's Yukawa term, `RealPart`), `CH4_3C3` (margin 0, no terms) and `CH4_3C2` (its branch).
  `CH3_3` stays `gd(…)`. Each doc says which default superseded it.
- `CH5_4B_COMPLEX` with literal fields. `CH5_1B_COMPLEX` = it without the field norm, documented as superseded.
- `DiagonalTolerance`: `#[default]` on `Level`; `Fmm` documented as superseded (the operator's explicit default and the
  tests' comparison). The operator's defaults documented beside the builder's.
- The harness help of `--diagonal fmm` and `--rule ch5-1b` names them superseded, kept for the earlier reports.
- Conventions: none. Public API: unchanged but for the value of `DiagonalTolerance::default()`, which nothing calls.

## Tests that prove it
- **The rules pinned** (new, `tests/helmholtz/degree.rs`, written first and passing on `main`): every named
  `DegreeRule` (`CH3_3`, `CH4_3C2`, `CH4_3C3`, `CH4_8B`, `CH2_3D1`, `CH2_3D2`, `CH5_1B`, `CALIBRATED`), `CH5_4B_COMPLEX`
  and `CH5_1B_COMPLEX` equal to a literal struct of `main`'s values (`==`, the f64 fields bit for bit).
- `DiagonalTolerance::default() == DiagonalTolerance::Level`, and an operator built with no tolerance setter still
  reads `Fmm` (`diagonal_tolerance()`).
- **Every output bit for bit:** by construction (the same values). Checked by the pinning test, `cargo test -p
  tetraleaf-exec` (the MEASURED tables, the degree tests), the Helmholtz MPI list at 2 and 4 ranks, and CI. No
  checksum run: no value can change if the pinning test passes, and no code path reads anything else.

## Checks
`/verify` on the M6: fmt; Clippy (default, examples, workspace all targets); docs `-D warnings`; `cargo test` and
`--workspace` at opt-level 1; the MPI list at 2 and 4 ranks; Clippy of `tetraleaf-validate`.

## Machine runs
None.

## Constraints and risks
Constraint 1: no Laplace path. Risk: a literal transcribed wrong; the pinning test, written against `main` first,
guards it.

## Results (2026-12-15)
- `CALIBRATED` and `CH5_4B_COMPLEX` are written in literals, and the historical rules are `CALIBRATED` with the fields
  that differed. `the_named_rules_keep_their_fields` was written first and passed on `main`'s definitions; it passes
  on the branch's, so every value is bit for bit by construction.
- `DiagonalTolerance`'s `#[default]` is `Level` (`the_tolerance_default_is_the_builders` failed first, then passed);
  the operator before a setter still reads `Fmm`. The self-review found no caller of `DiagonalTolerance::default()`
  but the new test.
- Documented: the five superseded items (rustdoc and the harness help), and the operator's own defaults (a new "Own
  defaults" section in `helmholtz::operator`'s module docs, and the crate `CLAUDE.md`). CHA.5's P12 clause is marked
  superseded by sign-off 3.

## Deviations
- Sign-off 3 departs from the H4 gate's P12, as recorded above and on CHA.5's line.
- No checksum run, as planned: the pinning test fixes every value the rules hold.

## Pending runs
None.

## Open questions
None (the three above signed off).
