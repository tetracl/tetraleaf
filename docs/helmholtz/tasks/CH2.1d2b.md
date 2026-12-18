# CH2.1d2b Yukawa's precision by the term's tolerance

Started 2026-12-02 on `tbetcke/h-ch2-1d2b`. Roadmap: CH2.1d2b, added at CH2.1d2 (its question 2,
signed off 2026-12-02: "Q1-4 as recommended"), item 15 of the priority list, before CH2.1d3.
Proposal: §10 CH2.1 (the parent of CH2.1d); §2 (constraints 1, 2, 9); §3.5 and §5.5 (Yukawa's degree
term, amended at CH2.3d1 and CH2.3d2); §5.3 ("Exponential (plane-wave) M2L"). CONVENTIONS §3.15
("Exponential M2L", "Yukawa's real form"): read, not changed.

## Goal
On Yukawa, choose each level's quadrature precision and resolving degree from the Yukawa term's
tolerance ε_l, which the level's degree already meets, in place of the FMM's ε, so that PlaneWave
errs within `PLANE_WAVE_RATIO` of Rotation on CH2.1d2's cases.

## Acceptance (the roadmap's *Done when*; proposal §10 CH2.1 is the parent)
"on Yukawa each level with waves takes its precision and resolving degree from the Yukawa term's ε_l
(`YukawaTerm::tolerance`, kept at 10⁻⁸ or above) in place of ε, the same in the builder's and the
operator's `wave_levels` (constraint 9); the pair evidence at the new degrees; the FMM under
`PlaneWave` within `PLANE_WAVE_RATIO` of Rotation's errors on CH2.1d2's cases (the 114 and the
constant density's worst cases), or each case above it named with its cause." Also: "the
near-Laplace 1.107–1.156 at 10⁻⁶, the real path's too (question 4)": the real path's ratio on the
same trees in the runs.

## Read first
- `tetraleaf-validate/results/helmholtz-ch2-1d2.md` §3.2, §3.3 (iprec 3 named at the same degrees mends
  6 of 7 on the M6; W4's clusters at κD = 1000 the exception, ∇φ 1.54 → 1.88), §4.
- `tetraleaf-exec/src/helmholtz/degree.rs` (`YukawaTerm::tolerance`, `DegreeRule::degree_for`,
  `Degrees::resolve_with`: κ a = Im k √3 r_l, κ a₀ = Im k √3 r_0 in the domain's units).
- `tetraleaf-exec/src/helmholtz/operator.rs`: `WaveSettings`, `wave_levels`, `Kernel::level_degrees`,
  `Kernel::leaf_degree`, `PlaneWaveRaise::resolved`, `with_plane_wave_tolerance`;
  `fmm.rs` (the builder's `wave_levels` call, `wave_degree`, `raised_waves`, the operator's setters).
- `tetraleaf_tables::helmholtz::plane_wave::merge::{select, precision_for_tolerance,
  plane_wave_degree, RESOLVING_MIN_TOLERANCE}`.
- `tetraleaf-exec/tests/helmholtz/plane_wave.rs` (`yukawas_levels_with_waves`,
  `wave_levels_are_the_operators`), `tests/helmholtz/plane_wave_reach.rs` (a pair measure against
  RCR in this crate's tests), `tests/helmholtz_fmm.rs` (`yukawa_plane_wave_scenarios`,
  `default_builder` naming `CH4_8B`), `tetraleaf-validate/tests/helmholtz_accuracy.rs`
  (`check_yukawa_plane_wave`).

## The rule (no convention change)
The FMM's degrees on Yukawa are the plateau at ε_l = ε min(1, e^{c₂ κ a_l} / max(1, c κ a₀))
(CH2.3d1, CH2.3d2). The waves' tolerance of level l on Yukawa, with a tolerance and the rule's term,
is

```text
ε_l^w = max(ε_l, min(ε, 10⁻⁸)),
```

ε_l at the level's κ a_l = √3 Im k̂_l and the domain's κ a₀ = √3 Im k̂_0 (the operator's units, the
same values as `resolve_with`'s), so ε_l^w ≤ ε, and at least 10⁻⁸ where ε is (the quadratures' and the
resolving degree's range; `precision_for_tolerance` gives none below). Everything the waves read from
ε reads ε_l^w on that level: the precision (`precision_for_tolerance`), the resolving degree
(`plane_wave_degree`) and the raise form (`PlaneWaveRaise::resolved`: `M2l` for 10⁻⁷ ≤ ε_l^w < 10⁻⁶,
`Leaves` below; the translations and the leaf operators per level). Real and complex k, named
degrees, named precisions and a rule without a term (`CH4_8B`, `CH2_3D1`'s term included only where
named) keep ε: their tables and outputs unchanged bit for bit. Under the default rule (the term) a
level with c κ a₀ ≤ 1, or whose damping has won (e^{c₂ κ a_l} ≥ c κ a₀), has ε_l = ε and is unchanged;
the second never happens on a level with waves (Im κ_l ≤ 12π: at level 2, κ_l = 37.7, e^{c₂ κ a} = 26
against c κ a₀ = 65), so the operator test's unchanged case is near Laplace (found by the self-review).

## Changes
`tetraleaf-exec` only (its Helmholtz modules), and `tetraleaf-validate`'s tests and `tools/helmholtz/`.

- `operator.rs`: `WaveSettings::yukawa` (the rule's term, `Option<YukawaTerm>`) and
  `WaveSettings::level_tolerance(k_root, l)` (ε_l^w on Yukawa with a tolerance and a term, else ε);
  `wave_levels` gives each level the precision of its tolerance; `level_degrees` raises each level by
  `plane_wave_degree(p_l, ε_l^w)` and takes the translation degree by the level's raise form;
  `leaf_degree` by the level's form. `HelmholtzOperator::with_plane_wave_term(Option<YukawaTerm>)`
  (rebuilds the tables as `with_plane_wave_tolerance` does) and `plane_wave_tolerance(level)` (the
  tolerance a level's waves were chosen for; a report).
- `fmm.rs`: the builder passes `degree_rule.yukawa` to `wave_levels` and to the operator; its
  `wave_degree` (the V rule's p_w) reads the level's tolerance. `HelmholtzFmm::plane_wave_tolerances`
  (per level, for the harness).
- `tetraleaf-validate`: `Row::plane_wave_tolerances` (per level, as built) and the `--levels` table's
  column; `check_yukawa_plane_wave` asserts the rule's precisions per level (its assertion of iprec 2
  on every level at 10⁻⁶ was the old rule's) and a constant-density case where the old rule erred
  above 1.1× (if one is found at a test's size; else the report's runs carry it).
- Module docs ("M2L", "Yukawa"), `tetraleaf-exec/CLAUDE.md`, `tetraleaf-validate/CLAUDE.md`.
- No convention, no dependency, no `tetraleaf-plan` change, no Laplace path, no default for real or
  complex k changed. On Yukawa the change is to `PlaneWave` alone (Auto on Yukawa is Rotation until
  CH2.1d3), which is opt-in.

## Tests that prove it
Unit and operator (`tetraleaf-exec`):
- `the_waves_tolerance_on_yukawa` (operator unit test): ε_l^w by hand from `YukawaTerm::tolerance` on
  each level of a few trees (κ̂₀ 0.01, 15, 150; ε 10⁻³, 10⁻⁶, 10⁻⁸, 10⁻⁹), its clamp at 10⁻⁸, ε itself
  for real and complex k, for no term and without a tolerance.
- `tests/helmholtz/plane_wave.rs`: `yukawas_levels_by_the_terms_tolerance`: precisions, degrees and
  translation degrees per level against the rule by hand (a level moved from iprec 2 to 3 and raised
  at ε = 10⁻⁶, an unchanged level where the damping has won, the clamp at ε = 10⁻⁸); no term and named
  degrees bit for bit as before (the pair bodies and the degrees); `wave_levels_are_the_operators`
  extended to Yukawa with the term (builder's settings = operator's).
FMM (`tetraleaf-exec/tests/helmholtz_fmm.rs`, 1, 2 and 4 ranks):
- `check_yukawa_term_waves`: one or two Yukawa scenarios under the default rule (the term) and
  PlaneWave against the direct sum, within `PLANE_WAVE_RATIO` of Rotation's errors under the same
  rule, the builder's and the operator's levels, precisions and degrees the same on every rank, 2
  threads and the one-rank FMM bit for bit; real k under the default rule PlaneWave's output bit for
  bit before and after (the checksum of `main`, recorded in the test as the CH4_8B run's bits).
- The existing `check_plane_wave` on Yukawa (`default_builder` names `CH4_8B`, no term): unchanged.
Harness (`tetraleaf-validate/tests/helmholtz_accuracy.rs`): `check_yukawa_plane_wave` with the
precisions per level from the term, within 1.1× Rotation's and ε; the constant density at a test's
size if a case of CH2.1d2's kind (> 1.1× before) is found there.

Pair evidence at the new degrees (ignored, release, in `tetraleaf-exec/tests/helmholtz/`, beside
`plane_wave_reach.rs`, which holds a pair measure against RCR here): `yukawa_pairs_at_the_fmms_degrees`
over the (κ_l, p_w, precision) that the default rule gives Yukawa's levels with waves on CH2.1b's and
CH2.1d2's trees' domains (κD 10⁻²–10³, D1's six ε, levels 2 to the leaf levels' depth), each V offset
class's largest offsets along every direction: the waves and RCR at p_w against the direct sum in
CH2.1d2's measure (Σ|q| = 1, 27 target points, box widths); asserted within max(3 × the stated error,
RCR's own error at p_w + the stated error), the ratio waves/RCR printed per point (the pair analogue of
the FMM's ratio). The trusted path is the direct sum (`tetraleaf_ref`'s Yukawa P2M, L2P and kernel).

## Checks
`/verify` (fmt, Clippy default, examples and workspace, also `+stable`; tests at opt-level 1, the MPI
list at 2 and 4 ranks; docs); `print_the_hashes` in `tetraleaf-tables` (release; unchanged: no table
code changes); `cargo test -p tetraleaf-exec --release --test helmholtz -- --ignored yukawa_pairs`.

## Machine runs
Kathleen, accuracy only (one `singlenode` job per stage, 1 × 40), `tools/helmholtz/tasks/ch2-1d2-runs.sh`
(CH2.1d2's stages on the branch, plus `real`):
- `accuracy`: CH2.1b's 114 cases, Rotation and PlaneWave (as CH2.1d2's), each case's ratio;
- `worst`: the constant density on W1@16 and W2 (cap 10× and 100×), κD 3–1000, at D1's six ε (CH2.1d2
  ran 10⁻⁶ and 10⁻⁸; the new tolerance per level moves levels at every ε, so the wider set: the plan's
  "wider scope" rule), the errors and §9.1's box measure (bound 100 ε), PlaneWave against the defaults
  (Rotation);
- `real`: the near-Laplace ratio's trees (W1 at 10⁵ and W4's clusters at 10⁵) at real kD = 0.01, 0.1,
  1 at 10⁻⁶, Rotation and PlaneWave: the real path's ratio beside Yukawa's (the roadmap's Also).
The decision: the rule as built (the ratio met, or each miss named with its cause), for the PR's
sign-off. Times are not taken (CH2.1d3 weighs the raised degrees' cost).

## Constraints and risks
- Constraint 1: no Laplace path (the Helmholtz modules of `tetraleaf-exec` only). Real and complex k
  bit for bit (tests; their `WaveSettings` read ε as before).
- Constraint 9: ε_l^w a function of k, the widths, the degrees' rule and ε; the builder and the operator
  from one function.
- Risk: the raised degrees (28, 32) on damped levels at ε ≥ 10⁻⁶ grow the expansions and the RCR
  translations there; the f64 range check (`check_range`) reads the raised degrees as before. Cost is
  CH2.1d3's.
- Risk: W4's clusters at κD = 1000 (§3.3's exception, ∇φ 1.88 under iprec 3 at the same degrees): with
  the raised degree it may hold or stay above; named with its cause if so.
- Risk: the near-Laplace 1.107–1.156 is not this cause (ε_l = ε there): it stays, named as the rule's
  own, with the real path's ratio beside it.

## As built
- As planned, but:
  - `HelmholtzFmm::plane_wave_tolerances` was not added: the harness reads
    `fmm.operator().plane_wave_tolerance(l)` (`HelmholtzOperator` is public through `operator()`).
  - The pair sweep lives in `tetraleaf-tables`' `tests/helmholtz/plane_wave_yukawa.rs`
    (`yukawa_pairs_at_the_fmms_degrees`), beside CH2.1d2's Yukawa pair measure, with the default
    rule's term and plateau restated (as CH4.3a restates the calibrated degree), not in tetraleaf-exec.
    Its assertion: the waves within RCR's own error from the direct sum at the same degree plus 3× the
    stated error (the quadrature adds at most that to the truncation both chains share).
  - The FMM test of real k's bits under the term: the operator test (`yukawas_levels_by_the_terms_tolerance`:
    real and complex k with and without the term the same levels, degrees and bytes) and
    `wave_levels_are_the_operators` (the term on real k) stand for it; the term never reaches a real or
    complex k's level (`wave_tolerance` returns ε there).
  - The FMM check (`check_yukawa_term_waves`) runs the cube at κD = 1 (ε_l = ε), the clusters at κD = 30
    and a sphere of 2,000 points at κD = 30, 10⁻⁶; at those sizes ε's precision (named, CH2.1d2's rule)
    stays within 1.1× (0.67–0.96×), so the case that fails for the right reason is the harness's constant
    density on W1@16 at 3,000 points, κD = 3: ε's precision 16.8× Rotation's φ error, the term's 0.55×
    (printed, not asserted: a regression guard on removed behaviour would pin NEON's leaves).
  - After the self-review: the report's named causes of the worst cases at 10⁻³–10⁻⁵ derived per case
    from its printed degrees (§4's table; the plateau at ε_l reproduces every degree); the diagonal
    branch's p_w by the level's tolerance (unreachable on Yukawa, the same values elsewhere);
    `check_yukawa_term_waves` also builds under the V rule's per-box price (the builder's raised levels,
    its `wave_degree`, against the operator's); doc caveats where ε became the level's tolerance.
  - No CH2.1d2b runs script: CH2.1d2's `ch2-1d2-runs.sh` with the stage `real` added (`accuracy`, and
    `worst` at `WORST_EPS=1e-3,1e-4,1e-5,1e-6,1e-7,1e-8`), and `ch2-1d2-tables.py compare` added.

## Results
Report `tetraleaf-validate/results/helmholtz-ch2-1d2b.md`. Kathleen jobs 686999 (`accuracy`), 687000
(`worst`), 687001 (`real`), node-c11a-125 (686999, 687001), 1 × 40, at a36a4856. The 114 cases: within ε;
above 1.1× Rotation's on 9 of 102 (CH2.1d2: 15), largest 2.16× (16.1×), each named (six near Laplace,
the real path's too; two at 10⁻³ where ε_l ≥ 10⁻⁶ keeps iprec 2; the 10⁻⁸ clamp). The constant density at
D1's six ε: within ε and the box bound (10.2 ε), at 10⁻⁶ all at or below 0.495× the defaults' (CH2.1d2: up
to 461×), 12 of 90 above 1.1 (ten at 10⁻³–10⁻⁵ where iprec 2 holds, two at the clamp). Pairs: 462 levels,
the waves within RCR's own error + 0.03× the stated error.

## Pending runs
None.

## Open questions
The PR's questions 1–3 (the report's §5): adopt; the remaining misses accepted as named; CH6.1i (the
near-Laplace ratio on both paths) off the priority list. Signed off 2026-12-02: "Q1-3 as recommended".
