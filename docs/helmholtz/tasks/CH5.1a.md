# CH5.1a The pruning and the regimes for Im k > 0

Started 2026-12-04 on `tbetcke/h-ch5-1a` (#303). Roadmap: "CH5.1a The pruning and the regimes for Im k > 0"
(CH5.1 split into a–c on 2026-12-04). Proposal: §10 CH5.1; §3.6 ("Complex k", "Regimes"), §5.5
("Pruning"), §5.6, §9.1, §2.

## Goal
Complex k prunes its coarse levels by §5.5's test with κ = Im k, by default, the diagonal form takes no
pruned level, the FMM reports each level's regime (D, L, H), and the grid of (Re kD, Im kD) on W1 shows
the errors within target or names the misses for CH5.1b.

## Acceptance (proposal §10, verbatim)
CH5.1: "regimes as Section 3.6, with S6's damped results; error within target over a grid of
(Re k D, Im k D) on W1". CH5.1a takes the regimes and pruning and the first grid; S6's damped results
enter through the bound as built (its factor e^{Im(k)(|t| + 2a)}), whose refit is CH5.1c's; the degrees
under damping are CH5.1b's. Error within target (§9.1): relative ℓ2 of φ and ∇φ ≤ ε at the samples,
the worst box ≤ 100 ε within D1 (kD ≤ 500).

## Read first
- `tetraleaf-exec/src/helmholtz/pruning.rs` (the rule, Yukawa only; its docs name CH5.1).
- `tetraleaf-exec/src/helmholtz/fmm.rs` (`pruning`, the build's step that counts the occupied leaf
  level and prunes); `operator.rs` ("Pruning", `with_pruned_levels`, `select_tables`: the RCR levels the
  diagonal form chooses from do not exclude pruned levels, since only Yukawa pruned and it never takes
  the form).
- `tetraleaf-exec/tests/helmholtz_yukawa.rs`' `check_pruning`; `tests/helmholtz/pruning.rs`;
  `tests/helmholtz_common/mod.rs`' `default_builder` (names `Pruning::Off`).
- `tetraleaf-ref/src/helmholtz/diagonal/bound.rs` (the damped bound as built).
- `tetraleaf-validate/examples/helmholtz_boxes.rs` (`--kim`, `--pruning`, `--density`, `--m2l defaults`),
  `tools/helmholtz/tasks/ch2-3f1-runs.sh` (the runs script's form), `tools/helmholtz/common.py`.
- Records: CH2.3a, CH2.3c (θ_D on Yukawa, the constant density binding at κ w_leaf ≈ 1–2), CH4.3a
  report §2, §3, §5 (the damped FMM cases 500 + 50i and 100 + 100i, no pruning).

## Changes
- tetraleaf-exec `helmholtz::pruning`: `pruned_levels` for every k with Im k > 0 (Yukawa and complex),
  κ = Im k; real k prunes nothing. Docs: the rule on complex k (§5.6), the default.
- tetraleaf-exec `helmholtz::operator`: the diagonal form chooses only unpruned levels (no transfer
  functions, signatures or buffer for a pruned level); a public `Regime` (`Decaying`, `Low`, `High`) and
  `HelmholtzOperator::regimes()`: `Decaying` on a pruned level, `High` where the diagonal form takes a
  class, `Low` elsewhere (levels 0 and 1 included); `HelmholtzFmm::regimes()`.
- tetraleaf-exec `helmholtz::fmm`: the builder's `pruning` docs (complex k pruned by default with a
  tolerance). No new setting: `Pruning::Off` gives the FMM before CH5.1a.
- tetraleaf-exec tests: `check_pruning` moved to `tests/helmholtz_common/checks.rs` (Yukawa's call
  unchanged) and run on a complex-k scenario too; a new check of the default on complex k (pruned levels,
  no diagonal level among them, the regimes); `tests/helmholtz/pruning.rs` cases for complex k.
- tetraleaf-validate: the regimes in `helmholtz_accuracy::Row` (a new field after the others) and a
  line per run in `helmholtz_boxes`; `Case::defaults` unchanged in form (it takes the library's
  pruning), `Case::new` names `Pruning::Off` as now.
- `tools/helmholtz/tasks/ch5-1a-runs.sh` (stages `smoke`, `grid`, `w2`) and `ch5-1a-tables.py` on `common.py`.
- Report `tetraleaf-validate/results/helmholtz-ch5-1a.md`.
- Conventions: none. Dependencies: none. tetraleaf-plan: untouched.

## Tests that prove it
As built (the plan's first draft differed; see "Deviations"):
- `tests/helmholtz/pruning.rs` (no MPI): `every_decaying_k_prunes_by_its_imaginary_part` (complex k's
  levels Yukawa's at κ = Im k for every Re k, 0 for real k); `the_diagonal_form_and_the_regimes_on_pruned_levels`
  (kD = 200 + 20i under `HelmholtzDiagonal::Tolerance(1e-3)`: the form takes levels 3 and 4 unpruned and
  only level 4 with levels 0–3 pruned; regimes D, L, H; Yukawa D and L only). It fails with the fix
  reverted ("level 3: the form on a pruned level").
- `check_pruning`, moved to `tests/helmholtz_common/checks.rs`, on the cube at kD = 30 + 300i, 10⁻⁶,
  complex charges, gradients, in the core `helmholtz_fmm.rs` (Yukawa's call in `helmholtz_yukawa.rs`
  unchanged): the rule's levels at θ_D = 1 the same on every rank, more than levels 0 and 1, zero
  expansions and no call on them, within the bound of the direct sum, 2 threads, the pair calls and the
  one-rank FMM bit for bit, `Pruning::Off` and a θ_D that prunes nothing the unpruned output bit for bit,
  the regimes D exactly on the pruned levels.
- `check_complex_pruning_default` (`helmholtz_fmm.rs`): `HelmholtzFmmBuilder::new` with 32 points per leaf
  named on the same cube: pruning `Pruning::default()`, the rule's levels at θ_D = 0.01 (levels 0–2), the
  regimes consistent (D, H where the form takes a class and never on a pruned level, L) and the same on
  every rank, within the bound and within 1.1× of pruning off's errors, the one-rank FMM bit for bit. At
  Re kD = 30 no level is H, so its "no H on a pruned level" term is the operator test's to show.
- `check_no_pruning` (`helmholtz_yukawa.rs`) on real k only now (complex k prunes).
- `check_defaults` (core) names `Pruning::default()` in its named builder; `default_builder` names
  `Pruning::Off`, so every other check keeps its reference.
- tetraleaf-validate `check_pruning`: kD = 30 + 300i through the harness (W3 at 3,000 points, real
  charges, 8-point leaves): levels 0–2 pruned, the regimes D there, errors within 10 ε.

## Checks
`/verify` (fmt, Clippy default and workspace all targets, also `cargo +stable clippy`; docs with
`-D warnings`; `cargo test` and `--workspace` at opt-level 1; the four Helmholtz MPI executables at 2 and
4 ranks; the rustfft Clippy). Laplace protection: no Laplace path touched (tetraleaf-exec's `helmholtz`
module, its tests, tetraleaf-validate's Helmholtz harness).

## Machine runs
Kathleen, AVX-512 (singlenode, 1 × 40, one rank with every core; accuracy only, launches may share),
`tools/helmholtz/tasks/ch5-1a-runs.sh` under the defaults (`--m2l defaults`), each launch `--pruning
default,off`, D1's six ε, the box measure (`helmholtz_boxes`):
- `grid`: W1 (§9.1's N from Re kD) at Re kD ∈ {10, 30, 100, 300, 500} × Im kD ∈ {1, 10, 30, 100, 300},
  random charges and the constant density (CH2.3c's binding density for pruning, CH4.3c3's worst for
  the degrees). Decides the acceptance: within ε and the worst box ≤ 100 ε, pruning on against off (the
  pruned levels' cost in error), and the misses with pruning off, which are the degrees' (CH5.1b).
- `w2`: W2 (cap 10×) with the constant density at Re kD = 100 and Im kD ∈ {10, 30, 60, 100, 300}
  (pruning's transition, where the rule's one-source estimate is least conservative): the record's
  worst tree for the error bound, so that pruning's bound is not stated on W1 alone.
- The pruned levels and the regimes per case in the report. AVX2 and NEON: the pruning rule reads no
  machine class (constraint 9: k, the domain, ε, θ_D, the coarsest occupied leaf); the defaults' other
  choices do, and the grid on the three classes is CH5.1b's acceptance, so here AVX-512 alone, named.

## Constraints and risks
- Constraint 9: the pruned levels depend on k, the domain, ε, θ_D and the agreed coarsest occupied leaf
  level; the regimes on the pruning and the diagonal form's choice, both already rank-independent.
- Constraint 2: pruning keeps the plan and the exchanges (zeros moved); the one-rank check runs.
- Wider scope (pruning from Yukawa to complex k): CH2.3c calibrated θ_D on Yukawa alone (1,128 cases);
  the complex grid and W2's constant density are its complex cases. CH2.3c's binding case (the constant
  density at κ w_leaf ≈ 1–2) is in both stages.
- A default that changes (complex k now pruned): the calibrations measured on complex k without
  pruning are CH4.3a's damped FMM cases (500 + 50i, 100 + 100i; the bound's margin s) and D8's 5π limit
  on the waves (Im κ_l). Pruning removes coarse levels only; the report says whether either touched a
  level that is now pruned. The degree rule for complex k was never calibrated on damping (Re(k) a,
  provisional; CH5.1b).
- Risk: the oscillating kernel's constant density at θ_D = 0.01 may sit closer to the bound than
  Yukawa's; the `w2` stage looks at it, and θ_D for complex k would be a question for sign-off.
- Laplace: not touched.

## Pending runs

None. Done on 2026-12-04 and 05 (Kathleen, AVX-512, one rank × 40 threads, `singlenode`, slow nodes
c11b-004 and c11b-013 excluded; accuracy only): build job; 687934 (node-c11b-005, 6:13: `smoke`, `grid` at
Re kD 10, 30, 100, `w2`), 687935 (node-c11b-005, 14:49: Re kD 300), 687933 (node-c11b-002, 20:48: Re kD
500, random), 687936 (node-c11a-143, 20:30: Re kD 500, constant). All 56 launches exit 0; outputs
`~/projects/fmm-archive/kathleen/runs/ch5-1a/avx512/`.

## Results

- Pruning: 330 runs, every printed error the same with pruning on and off (69 with a level holding V
  pairs pruned); the regimes D exactly on the pruned levels.
- The grid: the random charges within ε (0.31 ε) and the box (12.0 ε) everywhere; the constant density
  misses in 49 runs (47 W1, 2 W2), all ∇φ, at Re kD ≥ 100 and Im kD ≥ 10, up to 25.1 ε and 2,880 ε, the
  same with pruning off: the degrees, routed to CH5.1b (its Also in the roadmap).
- Report `tetraleaf-validate/results/helmholtz-ch5-1a.md`.

## Checks run

See the progress entry of 2026-12-05 (CH5.1a).

## Deviations from the plan

- `check_complex_pruning_default` runs in the core executable (defaults), not `helmholtz_m2l.rs`, on the
  cube at 30 + 300i, not a case whose coarse level the form takes: such a case (Re kD ≈ 200) is too large
  for the debug test budget, and the operator test covers the exclusion. Real k's bit-for-bit part is
  `check_no_pruning`'s.
- The validate check runs on the existing pruning case (W3, real charges), not W1 with complex charges.
- The grid's misses (constant density) are not pruning's; routed to CH5.1b as its *Done when* allows.

## Open questions

None for sign-off (report §6).
