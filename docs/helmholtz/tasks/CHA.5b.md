# CHA.5b The measurement settings decided

Started 2026-12-15 on `tbetcke/h-cha-5b` (the Mac lane, off the priority list; the user named it, "/next-task CHA.5").
Split from CHA.5 on this branch (the size rule; the user, 2026-12-15: "Split b–f, b first (Recommended)"): CHA.5b takes
the decision per measurement setting (review 2026-11-12, P2; 2026-11-24, P9, P10; 2026-12-03, P9; 2026-12-06, P16),
CHA.5c–f the rest. Proposal: none (section HA: the *Done when* with constraint 1).

## Goal
Each measurement setting CHA.5 names either removed (its guard test keeps its checks without it) or kept and documented
as the measurement, oracle or test setting it is, every remaining output bit for bit.

## Acceptance (the roadmap's CHA.5b, written at the split)
The plane-wave reach removed from exec and the harness (CH6.2g's guard keeps its checks on `tetraleaf-tables`'
`Quadrature::with_reach`); `VAfterPlan::{TakenLevels, AllLevels}` and `VLevelM2l` (its `Form` and `Rcr`) removed (`RaisedLevels`
and `VRaisedPrice::PerPair` kept: CH4.3b2d's trusted measure of `PerBox`); `PlaneWaveRaise::Level` kept as CH6.1h's
oracle, `DampingFactor::RADII` as `check_diagonal_range`'s setting, `ComplexDegrees::{Larger, Tightened}` and
`YukawaVPrice::Chosen` (until CH2.1d3c3) as measurement settings, each documented so; `TransferBuild::Direct` documented
as the interpolated build's oracle; `VNear`'s and `WxNear`'s `#[default]` `CostModel`, the builder's; every remaining
output bit for bit.

## Sign-offs (the user, 2026-12-15, given in this session, before the plan)
- "Remove (Recommended)": the plane-wave reach goes from the builder, the operator and the harness.
- "Remove the two (Recommended)": `VAfterPlan::TakenLevels` and `AllLevels` go, with `VLevelM2l`'s `Form` and `Rcr`.
- "Keep, marked (Recommended)": `ComplexDegrees::{Larger, Tightened}` stay, documented as CH5.1b's unadopted
  alternatives.

## Read first
- The guards, checked on 2026-12-15:
  - CH6.2g, `tests/helmholtz/plane_wave_reach.rs`: tests reach 4.5 on `Quadrature::with_reach` (tetraleaf-tables)
    directly, never through the operator or the builder. It stays as it is.
  - CH6.1h, `tests/helmholtz/plane_wave.rs` (`the_raised_levels_translations_keep_the_degrees_given`,
    `the_raised_levels_leaf_operators_by_the_form`) and `helmholtz_common/m2l.rs`' `check_m2l_raise`: `Leaves` and `M2l`
    are compared with `Level` bit for bit. `Level` is their oracle: kept.
  - CH4.3b2d, `helmholtz_near.rs`' `check_v_raised`: `VAfterPlan::RaisedLevels` under `VRaisedPrice::PerPair` is the
    trusted measure of `PerBox`. Both kept.
- What uses `TakenLevels` and `AllLevels` (the measurements of CH4.3b2b, not adopted): `replan_after`'s level choice
  (`fmm/build.rs`), `v_after_plan_crossover`'s `Form` and `Rcr` arms (`cost/helmholtz.rs`); the checks
  `check_v_after_plan` (four of its seven cases), `helmholtz_near`'s CH8.6b search for a second plan (the assigned
  `Global` locals on `replan_after`'s plan), `check_yukawa_v_chosen`'s "VAfterPlan on top", `tests/helmholtz/v_crossover.rs`,
  `tetraleaf-validate/tests/helmholtz_accuracy.rs`' V-rule-after-the-plan case; the harness's `--v-after-plan`; the
  scripts `ch4-3b2b-runs.sh` and `cha-7a2-runs.sh` (stage `after`).
- The reach: `HelmholtzFmmBuilder::plane_wave_reach`, `HelmholtzOperator::{with_plane_wave_reach, plane_wave_reach}`,
  the kernel's field read by the waves' tables (`PlaneWaveM2l::build_with_reach_{on,in}`), the wave counts
  (`wave_counts`, `level_wave_count`, `Levels::wave_counts`); `check_plane_wave`'s reach block
  (`helmholtz_common/m2l.rs`), `tests/helmholtz/plane_wave.rs`' one use; validate's `Case::plane_wave_reach`,
  `Row::plane_wave_reach`, `--reach`, and its test; the script `ch6-2e-runs.sh`.

## Changes
`tetraleaf-exec` (`helmholtz/fmm.rs`, `fmm/build.rs`, `helmholtz/operator.rs`, `cost/helmholtz.rs`, `helmholtz/mod.rs`'
re-exports, `helmholtz/degree.rs` and `operator_diagonal.rs` docs) and its tests; `tetraleaf-validate`
(`src/helmholtz_accuracy.rs`, `examples/helmholtz_accuracy.rs`, `tests/helmholtz_accuracy.rs`); one doc line in
`tetraleaf-tables`' `TransferBuild`; the crate `CLAUDE.md` files; `tools/helmholtz/tasks/ch6-2e-runs.sh`,
`ch4-3b2b-runs.sh`, `cha-7a2-runs.sh` (a header naming the last commit that runs them, `6e0b1144`).
- **The reach removed.** The builder's setter and field, the operator's setter, getter and kernel field; the waves'
  tables and counts read `RHO_MAX` (tables' `build_with_reach_{on,in}(…, RHO_MAX)` and `Quadrature::with_reach(…,
  RHO_MAX)` are the reach-free builds bit for bit, as their docs state; the calls keep their form, so no bit can move).
  The wave-count cache key keeps its shape. Harness: `Case::plane_wave_reach`, `--reach` go; `Row::plane_wave_reach`
  stays as a column (always `RHO_MAX`) so that earlier reports' scripts read old and new outputs alike (the crate's rule
  for `Row` fields), documented so.
- **`VAfterPlan`** keeps `Off` and `RaisedLevels`; `replan_after` names only the raised levels with waves (the branch
  `RaisedLevels` took). `VLevelM2l` with one variant left is removed whole, and `v_after_plan_crossover` loses its `m2l`
  argument (the waves' price alone). `--v-after-plan off|raised`; `Row`'s label `/vafterraised` kept.
- **Kept and documented** (rustdoc of each, and exec's `CLAUDE.md` list of measurement and test settings):
  `PlaneWaveRaise::Level` (CH6.1h's oracle of `Leaves` and `M2l`), `VAfterPlan::RaisedLevels` and
  `VRaisedPrice::PerPair` (CH4.3b2d's trusted measure), `DampingFactor::RADII` (`check_diagonal_range`'s setting,
  refuted as a default at CH5.1c2), `ComplexDegrees::{Larger, Tightened}` (CH5.1b's unadopted alternatives),
  `YukawaVPrice::Chosen` (until CH2.1d3c3), `TransferBuild::Direct` (the interpolated build's oracle; the operator's
  own default, the builder's `Interpolated`).
- **`#[default]`**: `VNear` and `WxNear` on `CostModel`, the builder's (as CHA.5a did for `DiagonalTolerance`). No
  caller of `VNear::default()` or `WxNear::default()` (grep, 2026-12-15); the builder names `CostModel` explicitly.
- Conventions: none. Public API: the items above removed; `v_after_plan_crossover`'s signature; two `Default` values
  that nothing reads.

## Tests that prove it
- **Bit for bit by construction**: every removed path was opt-in; the remaining settings' code is the same calls with
  the same arguments (the reach a constant equal to the field's only remaining value). Checked by the existing checks
  that compare with fixed references and across settings: the four Helmholtz FMM executables and `helmholtz_node` at 2
  and 4 ranks, `cargo test -p tetraleaf-exec` (the operator tests, `MEASURED` tables), validate's `check_defaults`
  (the defaults bit for bit against `HelmholtzFmmBuilder::new`).
- **The defaults' enums**: `VNear::default() == VNear::CostModel`, `WxNear::default() == WxNear::CostModel` (new, in
  `tests/helmholtz/v_crossover.rs`; fails first on `main`'s `Off`).
- **The second plan stays covered** (the path `replan_after` keeps):
  - `check_v_after_plan`: the cases `RaisedLevels` and Rotation keep their assertions (nothing rises at ε ≥ 10⁻⁶, the
    setting off's output bit for bit); the `TakenLevels` and `AllLevels` cases and the `raised_any` assertion go;
    `check_v_raised` keeps the replanned `RaisedLevels` case (a second plan, 2 threads and the one-rank FMM bit for
    bit) unchanged.
  - `helmholtz_near`'s CH8.6b search (the assigned `Global` locals on the second plan): `RaisedLevels` under `PerPair`
    on `raised_v_scenario` (and its variants at 8 points per leaf) in place of `AllLevels`, still asserting a build
    that plans twice and, from 4 ranks, leaves a box to another rank. If no such case is found the check fails (no
    weakening); the case found is named in the record.
  - `check_yukawa_v_chosen`'s on-top check: `RaisedLevels` in place of `AllLevels`, the same assertions (the bound, the
    one-rank FMM).
  - validate's case: `RaisedLevels` at the defaults at 10⁻⁷ under `PerPair` (raised levels with waves), the same
    assertions (a second plan, crossovers none lower, conversions at least, errors within 1.1×).
- **The reach**: `check_plane_wave`'s reach block goes (the setting does not exist); `assert_eq!(op.plane_wave_reach(),
  RHO_MAX)` goes; CH6.2g's guard runs unchanged. Validate's reach test keeps `row.plane_wave_reach == RHO_MAX`.
- **CH6.1h's guards** run unchanged (`Level` kept).

## Checks
`/verify` on the M6 (correctness only, no timing): `cargo fmt --all`; Clippy (default, workspace, all targets; and
`-p tetraleaf-validate --features rustfft`, `--features cpu` for exec and validate since the device path reads the
operator); `cargo doc` with `-D warnings`; `cargo test` and `--workspace` at opt-level 1
(`CARGO_PROFILE_DEV_OPT_LEVEL=1`, own target dir); the MPI list at 2 and 4 ranks; `cargo deny` not needed (no manifest
change).

## Machine runs
None. No output of a remaining setting can change (above), and nothing is timed.

## Constraints and risks
Constraint 1: no Laplace path is touched (`cost/helmholtz.rs` is Helmholtz's; `tetraleaf-tables` gets a doc line in
Helmholtz's `TransferBuild`). Risk: the CH8.6b search finds no `RaisedLevels` case that leaves a box at 4 ranks; then
the plan's fallback is a scenario at ε = 10⁻⁷ with smaller leaves, and if none does, the question goes to the user
before the check changes.

## Results (2026-12-15)
- **Removed:** the plane-wave reach (the builder's `plane_wave_reach`, the operator's `with_plane_wave_reach`, its getter
  and kernel field; the harness's `--reach` and `Case::plane_wave_reach`; `Row::plane_wave_reach` kept as a column, always
  `RHO_MAX`); `VAfterPlan::{TakenLevels, AllLevels}`, `VLevelM2l` (and `v_after_plan_crossover`'s `m2l` argument, the
  waves' price alone); `--v-after-plan taken|all`. The waves' tables are built with `RHO_MAX`, the quadratures by
  `Quadrature::new` (`with_reach(…, RHO_MAX)` by its definition): the same calls with the removed field's one value.
- **Kept, documented:** `PlaneWaveRaise::Level`, `VRaisedPrice::PerPair`, `VAfterPlan::RaisedLevels`,
  `DampingFactor::RADII` (on the builder's `diagonal_damping`), `ComplexDegrees::{Larger, Tightened}`,
  `YukawaVPrice::Chosen`, `TransferBuild::Direct` (on the builder's `diagonal_build` and in tetraleaf-tables' enum); exec's
  `CLAUDE.md` lists them with their roles and its oracle list adds `Level` and `RaisedLevels` under `PerPair`.
- **Defaults:** `VNear` and `WxNear` derive `Default` as `CostModel`; `the_near_rules_default_to_the_builders` failed
  first on `main`'s `Off`, then passed.
- **The second plan stays covered:** the CH8.6b search finds its case first: the sphere at kD = 30, ε = 10⁻⁷, 8 points
  per leaf, under `RaisedLevels` and `PerPair`, plans twice at 1, 2 and 4 ranks and at 4 ranks leaves 2 boxes to another
  rank (2 locals copied). `check_v_raised`'s trusted run now also asserts, against `PerPair`'s plan, what
  `check_v_after_plan`'s removed cases asserted on their second plans: the crossovers before the plan and the M2L per
  level unchanged, none fallen, V pairs per level at most, conversions and near interactions at least, errors within
  `NEAR_ERROR_BOUND` (the self-review's finding). `check_yukawa_v_chosen`'s "VAfterPlan on top" runs `RaisedLevels` and
  asserts a second plan on some scenario (Yukawa's levels are raised at ε = 10⁻⁶, its ε_l being tighter) and `Chosen`'s
  output bit for bit where it plans once (the self-review's finding). Validate's V-rule-after-the-plan case runs
  `RaisedLevels` at the defaults at 10⁻⁷ under `PerPair` with its assertions unchanged.
- **Scripts:** `ch6-2e-runs.sh`, `ch4-3b2b-runs.sh` and `cha-7a2-runs.sh`'s stage `after` are records, their headers
  naming commit `6e0b1144` as the last that runs them.

## Checks run (the M6, on `faeb3c73`)
All passed: fmt; Clippy (default, examples, workspace all targets, exec and validate `--features cpu`, validate
`--features rustfft`); `cargo doc --no-deps` with `-D warnings`; at opt-level 1 (`target/opt1`) CI's `cargo test`, the doc
tests and `cargo test --workspace`; the MPI list at 2 and 4 ranks (36 launches passed; `helmholtz_near` 11.1 and 10.6 s,
`helmholtz_yukawa` 51.9 and 46.3 s). One rank at opt-level 1: `helmholtz_near` 10.6 s, `helmholtz_yukawa` 59.8 s (CHA.8a:
13 s, 64 s). One rank at opt-level 0, load 2.5–4.5: 173 s and 970 s (above the crate's minute, as these executables were
before; `main` not timed at opt-level 0). Not run: machine runs (none planned), Metal and CUDA (no device code changed).

## Deviations
- The plan named the docs of `operator_diagonal.rs`; `DampingFactor::RADII` is documented on the builder's
  `diagonal_damping` instead (its type is tetraleaf-ref's, whose doc already calls it an option for studies).
- `VLevelM2l` with one variant left was removed whole (the roadmap's line says so since the plan's commit).

## Pending runs
None planned.

## Open questions
None (the three above signed off).
