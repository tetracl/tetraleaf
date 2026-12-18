# CH5.1c2 The damping factor in the FMM, and the sign-off

Started 2026-12-05 on `tbetcke/h-ch5-1c2`. Roadmap: "CH5.1c2 The damping factor in the FMM, and the
sign-off", the second of CH5.1c's two parts (split on 2026-12-05). Proposal: §10 CH5.1; §3.6 ("The bound",
"Complex k", amended at CH5.1c1), §5.6, §3.5 (complex k's degrees, `CH5_1B_COMPLEX`), §2.

## Goal
Make CH5.1c1's damping factor e^{Im(k) 2a} an option of the diagonal form's rule in f64, confirm it in the
FMM on damped W1, W1@16 and W2 on AVX-512, AVX2 and NEON against the form off and S6's factor, and ask for
its sign-off as the default.

## Acceptance
Proposal §10 CH5.1, verbatim: "regimes as Section 3.6, with S6's damped results; error within target over
a grid of (Re k D, Im k D) on W1". The roadmap's CH5.1c2, verbatim: "CH5.1c1's factor e^{Im(k) 2a} (signed
off 2026-12-05 for confirmation, #305's question 2; the pair reading within 2 c E_d, c = 1.25, its question
1) an option of the diagonal rule (f64; f32 keeps S6's factor), confirmed in the FMM on damped W1, W1@16 and
W2 (both densities, D1's six ε): the errors within the 1.1 ratio of RCR's (the form off), within ε and the
100 ε box, on AVX-512, AVX2 (Kathleen) and NEON (locust), whose time rule reads it; the classes and times it
gains; for sign-off as the default. Also CH5.1c's second Also (where every level's degree at ε/1000 does
worse than at ε/100, W1 500 + 10i at 10⁻⁶: the error source that binds at the finest tolerances). Also
(CH5.1c1's report §3 and §7; #305's question 4, C_T and C₀ kept): the real-k cases beside the damped ones,
for the farthest corners' undamped excess (C_T about 1.17× and C₀ about 1.5× S6's per pair) in the FMM's
measure."

Read as: "within ε" is the target of every earlier H5 task (§9.1's sampled ℓ2 of φ and ∇φ within ε, the
worst box within 100 ε, `helmholtz_boxes`); the 1.1 ratio is the FMM's ℓ2 under the factor over the same
FMM with the form off (`DIAGONAL_RATIO`), per (case, ε, class), read strictly, as CH4.3b2c read it
("within 1.1× everywhere", its §3: no exemption where both errors lie far below ε). Correction made
before the runs (2026-12-05): the first draft of this plan said CH4.3b2c exempted errors below ε/10; it
did not. NEON's smoke run (W1@16 at 100 + 10i, 10⁻⁶) gave ∇φ 1.58× the form off under the factor of the
radii (3.11·10⁻⁹ against 1.97·10⁻⁹, 320× inside ε), S6's 1.00×: so the report gives each run's ratio and
also the form's added error over ε, (e_form − e_off)/ε, and the runs carry an intermediate factor
e^{Im(k)(0.5|t| + 2a)} (`--diagonal 0.5:1`) beside S6's and the radii's, so that the sign-off has the
classes and ratios of a factor in between.

## Read first
- `tetraleaf-validate/results/helmholtz-ch5-1c1.md` (§0, §5, §7, §8), `docs/helmholtz/tasks/CH5.1c1.md`.
- `tetraleaf-validate/results/helmholtz-ch5-1b.md` §5 (the factor stage, f = 1000 against 100), §9.
- `tetraleaf-ref/src/helmholtz/diagonal/bound.rs`; `tetraleaf-tables/src/helmholtz/diagonal/transfer.rs`
  (`class_bounds`); `tetraleaf-exec/src/helmholtz/operator_diagonal.rs` (`diagonal_rule_classes`, `select`,
  `DiagonalSettings`), `operator.rs` (the waves' choice, `with_diagonal_build`), `fmm.rs` (`diagonal_build`).
- `tetraleaf-validate/src/helmholtz_accuracy.rs` (`Case`), `src/helmholtz_boxes.rs` (`class_ratios`),
  `examples/helmholtz_boxes.rs`; `tools/helmholtz/tasks/ch5-1b-runs.sh`, `common.py`.

## Changes
- tetraleaf-ref (`helmholtz::diagonal::bound`): `DampingFactor { distance, radii }`, the exponents of
  e^{Im(k)(β_t |t| + β_a 2a)}, with `S6` (1, 1) and `RADII` (0, 1); `bound_damped(k, |t|, a, p, constants,
  factor)`; `bound` stays, S6's factor (`bound_damped` at `S6`, the same bits).
- tetraleaf-tables (`helmholtz::diagonal`): `class_bounds_damped(p, k̂, constants, factor)`; `class_bounds`
  stays (S6's).
- tetraleaf-exec (`helmholtz`): `diagonal_rule_classes` gains the factor (f32 reads S6's whatever is named,
  D3); `DiagonalSettings::damping`, `HelmholtzOperator::with_diagonal_damping` and `diagonal_damping`;
  `HelmholtzFmmBuilder::diagonal_damping` (default `DampingFactor::S6`: no default changes in this PR before
  the sign-off), agreed by construction (a constant, no collective); the time rule's two readers of the
  classes (`select`, the waves' level choice) read it. Re-exported from `helmholtz`.
- tetraleaf-validate: `Case::diagonal_damping` (`Case::new` names `S6`, `Case::defaults` `None`, the
  library's); `helmholtz_boxes` `--diagonal off|default|s6|radii|<β_t>:<β_a>,…` (a list, each ε and M2L run
  under each in turn, as `--pruning`; `off` the form off, the others the form's default rule with that
  factor; the column "run" ends `, form <name>`), and a line per run below the table, `- classes, <run>:
  c₀ c₁ …` (each level's classes on the form, `Row::diagonal_classes`); `class_ratios` with the factor.
- `tools/helmholtz/common.py`: `boxes_classes` (with a selftest case). `tools/helmholtz/tasks/ch5-1c2-runs.sh`
  and `ch5-1c2-tables.py`.
- Report `tetraleaf-validate/results/helmholtz-ch5-1c2.md`. Conventions: none. No dependency, no
  `tetraleaf-plan` interface, no Laplace path (the Helmholtz modules of ref, tables and exec only).

## Tests that prove it
- tetraleaf-ref (unit tests in `bound.rs`): `bound_damped` at `S6` is `bound` bit for bit; at `RADII` it is
  E′'s term times e^{Im(k) 2a} plus C₀u (to rounding, by a direct formula); for real k every factor gives
  the same bits.
- tetraleaf-tables (`tests/helmholtz/diagonal_transfer.rs`): `class_bounds_damped` at `S6` equals
  `class_bounds`; at `RADII` each class's bound is at most S6's and equal for real k.
- tetraleaf-exec (`tests/helmholtz/diagonal.rs`, no MPI): `diagonal_rule_classes` at `RADII` on a damped
  level takes exactly the classes with `class_bounds_damped` ≤ θ ε, a superset of S6's, more on a level
  where the two differ; in f32 the same classes under either factor; the operator under
  `with_diagonal_damping(RADII)` reports those classes (`diagonal_classes`).
- tetraleaf-exec, the FMM (`helmholtz_m2l`, MPI, a small damped W1 case with levels where the factors
  differ): under `RADII` the levels take more classes than under `S6`; the error within `DIAGONAL_RATIO` of
  the form off against the direct sum; 2 threads bit for bit; on P ranks the one-rank FMM bit for bit
  (`check_one_rank`). `check_defaults` unchanged (the default stays S6 until the sign-off).
- tetraleaf-validate (`tests/helmholtz_accuracy.rs`): `Case::defaults` with `diagonal_damping: None` is
  still the builder's default bit for bit (`check_defaults`); a small damped case under `RADII` reports the
  classes of `diagonal_rule_classes` at `RADII`.
- `common.py selftest` with `boxes_classes`.

## Checks
`/verify` (fmt; Clippy default, workspace all targets, `--examples`, also `cargo +stable`; exec and validate
with `--features rustfft`; docs `-D warnings`; tests at opt-level 1, `cargo test` and `--workspace`; the four
Helmholtz MPI executables at 2 and 4 ranks; `cargo deny` not needed, no manifest change).

## Machine runs
All `helmholtz_boxes` on one rank with every core, complex charges, `--m2l defaults` (every setting the
library's: `CH5_1B_COMPLEX`, pruning on, Auto with the waves and the time rule), `--diagonal
off,s6,0.5:1,radii` (the intermediate factor added after the smoke run, above),
D1's six ε, references cached per case. Accuracy and classes share launches (allowed: nothing in them is a
time a decision rests on). Script `tools/helmholtz/tasks/ch5-1c2-runs.sh <out> <stage…>`:
- `smoke`: W1@16 at 100 + 10i, 10⁻⁶, the three settings (a check of the script).
- `w1`: CH5.1a's W1 grid, Re kD ∈ {10, 30, 100, 300, 500} × Im kD ∈ {1, 3, 10, 30, 100, 300}, random and
  constant densities (60 launches).
- `grid`: W1@16 and W2 (10⁵ points, cap 10×) at Re kD ∈ {30, 100, 300, 500} × Im kD ∈ {1, 10, 30, 100, 300},
  both densities (80 launches). W2x100 left out (the roadmap names W2; CH5.1b ran it, under S6's factor).
- `real`: the real-k cases, W1 at kD ∈ {10, 30, 100, 300, 500}, W1@16 and W2 at {30, 100, 300, 500}, both
  densities, `--diagonal off,default` (every factor is 1 for real k) (26 launches).
- `also`: CH5.1c's second Also, W1 500 + 10i at 10⁻⁶ (constant density), every level at ε/f for f = 100 and
  1000 (CH5.1b's factor stage: `--complex tightened --yukawa c,0`), under the three settings, then at f =
  1000 `--study levels,m2l` and the form off: which level and which M2L (the form, the waves, RCR) binds.
- `times`: one setting per launch (S6, radii, radii, S6; the defaults otherwise), the cases where the
  classes differ most by the `w1` stage (chosen after it; at most four cases at 10⁻⁶ and 10⁻⁸), build and
  evaluation as the harness prints them: the times the factor gains. Kathleen AVX-512 and locust NEON.
- Machines: Kathleen `singlenode` (1 × 40, AVX-512; then the same stages with `--p2p avx2`, AVX2's class),
  locust (1 × 72, NEON). It decides: within ε, the 100 ε box and the 1.1 ratio under the factor on every class
  (the default's question), the classes and times gained.

The plan's rules (next-task §3):
- **A wider scope widens the verification set.** The factor takes more classes on damped levels (CH5.1c1:
  15,734 against 11,291). The cases left out under S6's factor: S6's factor took few or none at Im kD ≥ 30 at
  10⁻⁶ and 10⁻⁸, so the FMM never ran the form there; the grid runs exactly those. CH5.1a's and CH5.1b's runs
  stopped at Im kD 300; so does the factor's fit, which the grid repeats. The time rule's floor k a ≥ 2.8 is
  unchanged.
- **Pair evidence and FMM evidence, both.** CH5.1c1 is the pair evidence (worst per pair input-relative over
  S6's damped units and the W1 levels); this task is the FMM's.
- **A bound is checked on the worst case the record names.** The constant density (CH5.1a, CH5.1b: every miss
  there), W1@16 (CH5.1b's worst tree) and W2; both densities everywhere.
- **A default that changes re-opens the calibrations made under it.** If signed off, the default's bound
  changes. Calibrations measured under S6's factor: CH5.1b's complex-k degree term (its runs took the form's
  classes by S6's factor; the levels the factor gains might bind it: the grid runs the default degrees, so a
  miss there is the answer); the time rule's costs (CH4.3b1, per class and pair, independent of which classes
  pass: not re-opened); CH4.3a's FMM margin of 16 (real k, unchanged). The report says whether each still binds.
- **A rule that reads the machine class runs its worst cases on every class.** The time rule reads `Isa`:
  every stage but `times` on AVX-512, AVX2 and NEON.

## Constraints and risks
- Constraint 1: Laplace not touched (the Helmholtz modules of tetraleaf-ref, -tables and -exec, the validate
  harness, scripts, documents).
- Constraint 2: the factor is a constant of the build, the same on every rank; the classes a function of k,
  the level, p, ε and the class (constraint 9).
- Risks: a class taken under the factor whose FMM error exceeds the 1.1 ratio or ε (the input-relative pair
  measure is not the FMM's output-relative one, CH4.3a §5); CH5.1b's degree term was fitted with S6's
  classes; the second Also may point at the waves rather than the form (then a follow-up on the waves' line).

## Pending runs
None. Done (every launch exited 0; outputs archived at `~/projects/fmm-archive/kathleen/runs/ch5-1c2/` and
`~/projects/fmm-archive/locust/runs/ch5-1c2/`):
- Kathleen 688137 (build, smoke), 688138 (AVX-512: w1, also), 688139 (AVX2: w1, also), 688140 (AVX-512: grid,
  real), 688141 (AVX2: grid, real), 688173 (AVX-512: times); node-c11a-090 and node-c11b-041.
- locust: `w1 grid real also` from 2026-12-05 14:24 to 16:51; `times` at 18:27.
- Departures from the plan: (1) the times stage's cases. The plan named 10⁻⁶ and 10⁻⁸; a first stage there
  (W1 500 + 300i, 500 + 100i at 10⁻⁶, 300 + 300i at 10⁻⁸, W1@16 500 + 300i at 10⁻⁶; locust only) took the same
  classes under both factors or none, 2–8 s a launch, and was discarded (`neon/first-times/`). The cases run are
  the four with the most classes gained at one ε: W1 500 + 100i at 10⁻⁵ and 10⁻⁷, W1 300 + 30i at 10⁻⁷, W2 500 +
  100i at 10⁻⁵. (2) Two M2L studies added on locust (`--study m2l`, form off and S6's factor: W2 500 + 100i at
  10⁻⁸, W1 500 + 3i at 10⁻⁵, the constant density; `neon/diag/`), for the sources of S6's ratio misses.

## Results
Report `tetraleaf-validate/results/helmholtz-ch5-1c2.md`. Neither the radii's factor nor the intermediate one
is within target: W1 500 + 10i at 10⁻⁵ (constant) ∇φ 1.58–1.60 ε on every class (two more classes on level 5),
and W1@16 500 + 300i at 10⁻⁸ a 317 ε box on AVX-512 and AVX2 under the radii's. S6's factor is within ε and
the box everywhere, but misses the strict 1.1 ratio against the form off in 187 of 2,520 runs (up to 6.32×,
added ≤ 0.088 ε): partly the reference (the form off runs D8's waves where Auto with the form on puts RCR),
partly S6's own classes where RCR's error is far below ε. The radii's factor would take 1.37–1.52× S6's
classes and 0.63–0.99× the time on the cases that differ most. Real k: within target, the form 0.94–1.31× the
form off. CH5.1c's second Also: the waves' precision under the factor stage's tightened degrees, not the
degree.

## Open questions
Signed off 2026-12-05 by the user, "Q1-4 as recommended" (all four as the report's §10 recommends;
proposal §3.6 and §9.1 amended, Appendix A). The questions were the report's §10: (1) S6's factor stays the default, the factor an f64 option, proposal §3.6
amended; (2) the 1.1 ratio for complex k (against RCR on the form's levels, read with the added error);
(3) C_T and C₀ kept; (4) the second Also closed without a follow-up. Question 2 covers real k too (the
self-review): the real-k default exceeds the strict ratio in 9 runs (up to 1.31×, φ at 0.02 ε) on W1@16, W2 and
the constant density, which CH4.3b2c's strict reading (21 cases on W1 and W3) did not run.

## Self-review
A subagent (plan, proposal §10 and §2, the branch). Blocking, fixed: question 2 and the report's §0, §4 and §7
said the strict ratio was new for complex k, but the real-k runs miss it too; the docs of
`DEFAULT_DIAGONAL_DAMPING` and `DampingFactor::RADII` still said CH5.1c2 confirms the radii's factor.
Non-blocking, fixed in the report: a doubled phrase, the times' class range (0–54 against 58–96), the W1 500 + 3i
attribution measured on NEON only, the studies' output files named, the locust times ungated. Recorded, not
changed: validate's `check_diagonal_damping` asserts a superset with more classes on level 2, not the exact
classes of `diagonal_rule_classes` at `RADII` as the plan said (the exec test checks the exact classes); its
cost was not timed separately; `helmholtz_boxes --diagonal s6|radii` under `--m2l rotation` runs the form off
under the factor's label; the builder's factor is not agreed over the ranks (a constant of the caller's, like
the other settings, not a measured cost).

