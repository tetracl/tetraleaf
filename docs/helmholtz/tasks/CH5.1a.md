# CH5.1a The pruning and the regimes for Im k > 0

Started 2026-12-04 on `tbetcke/h-ch5-1a`. Roadmap: "CH5.1a The pruning and the regimes for Im k > 0"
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
  `tools/helmholtz/ch2-3f1-runs.sh` (the runs script's form), `tools/helmholtz/common.py`.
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
- `tools/helmholtz/ch5-1a-runs.sh` (stages `smoke`, `grid`, `w2`) and `ch5-1a-tables.py` on `common.py`.
- Report `tetraleaf-validate/results/helmholtz-ch5-1a.md`.
- Conventions: none. Dependencies: none. tetraleaf-plan: untouched.

## Tests that prove it
- `tests/helmholtz/pruning.rs` (no MPI): `pruned_levels` on complex k equals Yukawa's at the same Im k
  (the rule reads κ = Im k alone), 0 for real k, monotone in Im k.
- `check_pruning` (moved to `helmholtz_common/checks.rs`) on a complex-k scenario (W1-like sphere, Re kD
  30, Im kD 100, random charges, ε = 10⁻⁶) in `helmholtz_fmm.rs`: the rule's levels, the same on every
  rank, more than levels 0 and 1; zero expansions and no level call on pruned levels; within the
  scenario's bound of the direct sum (f64 `direct_sum`); 2 threads and the pair calls bit for bit; on P
  ranks the one-rank FMM bit for bit; `Pruning::Off` and a θ_D that prunes nothing the unpruned output
  bit for bit. Yukawa's call in `helmholtz_yukawa.rs` unchanged.
- `check_complex_pruning_default` (`helmholtz_m2l.rs`, beside the diagonal checks): under the defaults
  (`HelmholtzFmmBuilder::new` with a tolerance) on a complex k whose coarse level the diagonal form
  takes with pruning off (under `HelmholtzDiagonal::Rule`), the pruned levels are the rule's at θ_D =
  0.01, no pruned level has a diagonal level or diagonal tables, the regimes are D on the pruned levels,
  H where `diagonal_level` is some, L elsewhere; within the bound of the direct sum and within 1.1× of
  pruning off's error; real k unchanged (no level pruned; output bit for bit `Pruning::Off`'s).
- `check_defaults` keeps holding the defaults; `default_builder` already names `Pruning::Off`, so every
  other check keeps its reference.
- tetraleaf-validate `check_defaults` (bit for bit `HelmholtzFmmBuilder::new`), and a small check of the
  regimes' field (W1 at about 3,000 points, complex k).

## Checks
`/verify` (fmt, Clippy default and workspace all targets, also `cargo +stable clippy`; docs with
`-D warnings`; `cargo test` and `--workspace` at opt-level 1; the four Helmholtz MPI executables at 2 and
4 ranks; the rustfft Clippy). Laplace protection: no Laplace path touched (tetraleaf-exec's `helmholtz`
module, its tests, tetraleaf-validate's Helmholtz harness).

## Machine runs
Kathleen, AVX-512 (singlenode, 1 × 40, one rank with every core; accuracy only, launches may share),
`tools/helmholtz/ch5-1a-runs.sh` under the defaults (`--m2l defaults`), each launch `--pruning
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
(filled in step 6)

## Open questions
(none yet)
