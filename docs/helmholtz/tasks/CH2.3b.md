# CH2.3b The f64 range of RCR's translations refused

Started 2026-11-29 on `tbetcke/h-ch2-3b`. Roadmap: "CH2.3b The f64 range of RCR's translations
refused" (CH2.3 split into CH2.3a–d on 2026-11-29; review 2026-11-19, M13). Proposal: §10 CH2.3
(the split's range item; the §10 row names no range); §2 constraints 1, 2 and 9; CONVENTIONS §3.15
"Precision and range" and "Coaxial translations".

## Goal

The Helmholtz FMM's builder refuses, before any table is built, a tree whose RCR tables would leave
f64's range at either of the two limits review M13 names, instead of building NaN tables or
panicking inside a table build; and the statement of both limits for §3.15 goes to the user as a
CONVENTIONS proposal.

## Acceptance (roadmap *Done when*; CH2.3b has no §10 row of its own)

The builder refuses each limit before any table is built, with a test at the limit and below it;
every case of CH2.1b's matrix still builds. The statement for §3.15's "Precision and range" is put
to the user as a CONVENTIONS proposal.

## Read first

- `docs/reviews/2026-11-19-H1.md` M13 (checked against the tree on 2026-11-29: both limits stand,
  documented in `tetraleaf_math::coaxial` and `tetraleaf_ref::helmholtz::rcr`, refused nowhere).
- `tetraleaf-math/src/coaxial/{mod.rs, recursion.rs}`: the (S|R) start column ŝₗ = e^{Im z} hₗ(z) sˡ,
  l ≤ p_src + p_tgt, z = k t, from `radial::hankel_h`; `recursion::build` panics where it is not
  finite. Only the recursion has it (Re(k) a ≤ 40; Yukawa always); the projection does not.
- `tetraleaf-tables/src/helmholtz.rs`, `HelmholtzTables::build_by`'s parts: M2M's and L2L's factor
  `power_ratio(s_c, n, s_P, n′)` = (s_c/s_P)ⁿ s_P^{n−n′}, formed in f64 per entry, overflows first at
  the entry (n = 0, n′ = q_l), where it is s_P^{−q_l}, s_P = min(|k̂_l| √3, 1) the parent level's
  scale and q_l the parent's M2L degree. Inf times an underflowed Ê is NaN.
- `tetraleaf-exec/src/helmholtz/operator.rs`, `select_tables`: the degrees as run (`degrees`, the
  raised p_w on levels with waves; `translation`), the levels with waves, the pruned levels; then the
  builds. `fmm.rs`: the builder's operator, `build_tables`.

## The two limits, in numbers

- The factor: q_l log₁₀(1/s_l) ≲ 308 on the parent level l. At the octree's deepest level 16 and
  κD = 10⁻², s = 1.3·10⁻⁷, so q_l ≤ 44. (M13's "level 20 at p = 32" is past `DEEPEST_LEVEL` = 16.)
- The start column: sˡ hₗ(k t) ≈ (a/t)ˡ (2l − 1)!!/(|k| t) at s < 1, and (2l − 1)!!/(|k| t)^{l+1} at
  s = 1; both leave f64 near l = 2 q_l ≈ 175, nearly independent of k, so q_l ≲ 87 on recursion
  levels.
- CH2.1b's matrix: Yukawa, κD 10⁻²–10³, the plateau's degrees 7, 15, 24 on every level from 2, trees
  of depth at most 16: at most 24 × 6.88 = 165 for the factor and 2 × 24 = 48 for the start column.

## Changes

- `tetraleaf-math` (`coaxial`): `m2l_in_range(k, t, a, s, p_src, p_tgt) -> bool`, true exactly where
  `CoaxialTable::m2l` builds without the start column's panic (the projection: true; the recursion:
  the start column finite, by the call `recursion::build` makes, into a buffer of the same length).
  `recursion::build`'s assert shares the helper. No value changes.
- `tetraleaf-tables` (`helmholtz::range`, new): `translations_in_range(k̂_l, q_l)` (the factor's
  worst entry, formed as the build forms it), `m2l_in_range(k̂_l, q_l)` (the 15 distances of a level),
  `translation_limit` and `m2l_limit` (the largest degree in range, by search; `None` without a
  limit), `RangeLimit`, `RangeError { level, limit, degree, max_degree }` and
  `check(k_root, m2l_degrees, m2l_levels)`: every level pair's translations and every named level's
  M2L.
- `tetraleaf-exec`: the degrees as run factored out of `select_tables` into a private
  `run_degrees` (the same values; `select_tables` calls it); `HelmholtzOperator::check_range`
  (the translations of every level pair and the M2L of every level from 2 that is not pruned and
  has no waves: a superset of the levels whose M2L tables come from the coaxial tables, since the
  diagonal form's whole levels are left in; no case of the rule reaches the limit there);
  `OperatorError::Range(RangeError)`; `with_block_budget` returns it before `select_tables`;
  `select_tables` asserts it (the setters' rebuilds); `HelmholtzFmmBuilder::build` calls
  `check_range` before `build_tables` (`HelmholtzFmmError::Operator`). Every input is agreed over
  the ranks, so every rank refuses or none (no collective added).
- Docs: the three crates' module docs, `CLAUDE.md` paragraphs.
- Conventions: none changed. The statement for §3.15's "Precision and range" is question 1 of the
  PR.

## Tests that prove it

- `tetraleaf-math` `tests/coaxial/`: `m2l_in_range` against the build: at the limit's degree (found
  by `tetraleaf-tables`' search's own rule: the largest q with the start column finite) the table
  builds, one above it the builder panics (`should_panic` or `catch_unwind`), Yukawa and real k at
  s < 1 and s = 1; the projection always in range.
- `tetraleaf-tables` `tests/helmholtz/range.rs`:
  - the translation limit at s_P = 10⁻⁶ and 10⁻¹² (Yukawa, real and complex k): at q* the M2M and
    L2L tables build and apply finite, at q* + 1 the predicate refuses and the build panics
    (`Shift::new`'s finiteness assert); no limit at s_P = 1;
  - the M2L limit: at q* the level's 15 tables build, at q* + 1 the predicate refuses and the build
    panics;
  - `check`: each limit's first failing level named, the level masks respected, a whole octree's
    degrees in range.
  - CH2.1b's matrix: κ̂₀ = κD/2 for κD ∈ {10⁻², …, 10³}, degrees 7, 15, 24 on every level from 2,
    17 levels: `check` passes.
- `tetraleaf-exec` `tests/helmholtz/range.rs` (operator, no MPI): `with_block_budget` refuses each
  limit with `OperatorError::Range` naming the level, and accepts the degree below; levels with
  waves and pruned levels left out of the M2L check.
- `tests/helmholtz_fmm.rs` `check_errors`: the builder refuses each limit on every rank
  (`HelmholtzFmmError::Operator(OperatorError::Range)`), with named degrees on a small tree (the
  start column: q = q* + 1 on level 2; the factor: Yukawa at κD = 10⁻⁸ with `max_level` deep enough,
  or degrees named high on a coarse level), and builds at the degree below. One and several ranks.

## Checks

`/verify`: fmt, Clippy (default, workspace, examples; `cargo +stable clippy`), docs, `cargo test` and
`--workspace` at opt-level 1, the MPI list at 2 and 4 ranks (`helmholtz_fmm` changes), the debug time
of the changed test executables. No manifest change, so no `cargo deny`.

## Machine runs

None: the refusal is a function of k, the degrees and the levels; CH2.1b's matrix is checked by its
inputs (above), not rerun.

## Constraints and risks

- Constraint 1: no Laplace path (`coaxial`, the Helmholtz tables and operator only). Laplace's
  outputs unchanged by construction; no benchmark needed.
- Constraints 2 and 9: the check reads k, the agreed degrees and levels only.
- Risk: the `run_degrees` refactor must keep `select_tables`' degrees exactly; every existing
  operator and FMM test covers it.
- Risk: the start-column predicate must call `hankel_h` with the build's length (its values do not
  depend on the length, `recursion.rs`).

## Results (found while implementing)

- **The start column is not the only M2L limit.** At the farthest V offset (t = 2√27) the start
  column stays finite to p_src + p_tgt = 213, but the recursion's entries overflow first (entry
  (0, 107, 106) = −∞ at κ̂ = 10⁻⁶), and `recursion::build` checked only the start column. So
  `coaxial::m2l_in_range` runs the build's own recursion (`recursion::try_build`, which `build` now
  wraps, also panicking on a non-finite (S|R) entry). Limits (`tests/coaxial/range.rs`, debug, the
  M6): at t = 4 with s < 1, 173–175; at t = 2√27, 212–216; at s = 1 and under damping further
  (κ̂ = 1: 196/244; κ̂ = 10: 356/490; k̂ = 10: 369/531; k̂ = 5 + i: 297/404). On a level the nearest
  offset binds: q* = 87 at k̂₂ = 0.01i and 0.3, 128 at 3 + 0.5i (`tests/helmholtz/range.rs`).
- **The translations already panicked.** `Shift::new` asserts every coefficient finite (since
  CH3.1a), so past either limit a build panicked partway through rather than keeping NaN; CH2.3b moves
  the refusal before the build, as an error. Limits: q* = 51, 25, 51, 34 at s_P = 10⁻⁶ (Yukawa, real),
  10⁻¹², 10⁻⁹ (complex), each within 1.5 of 308.25/log₁₀(1/s_P).
- **f32.** f32 tables are the f64 tables rounded, unchecked: their M2L coefficients overflow f32
  from q = 18 on level 2 (a probe in release at k̂₂ = 10⁻⁶i, 0.01i, 0.3: the first q with a
  non-finite M2L output, all 316 offsets). An assert after the rounding failed
  `plane_wave::auto_waves_by_the_machine_class_and_the_damping` (an f32 operator at degree 22, built to
  check that f32 takes no waves, never applied), so it was withdrawn: f32 is reserved (D3), and the
  finding is an Also on CH7.1.
- **CH2.1b's matrix**: `check` passes for κD 10⁻²–10³, degrees 7, 15, 24 on levels 2–16.

## Pending runs

None.

## Open questions

1. (The PR's question 1) The statement of both limits for CONVENTIONS §3.15 "Precision and range"
   (its wording in the PR). Recommended: it enters §3.15 with CH7.1's version bump, which states
   f32's ranges there anyway (an Also on CH7.1); alternatives: now with a bump to version 5 (the
   fixtures' headers regenerated), or now without a bump (as CH1.2c's generator text, which review
   M14 flagged). Signed off 2026-11-29 on #284: "Q1 as recommended".
