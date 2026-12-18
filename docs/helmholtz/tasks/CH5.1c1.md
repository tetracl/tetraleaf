# CH5.1c1 The damping factor's fit per pair in the input-relative measure

Started 2026-12-05 on `tbetcke/h-ch5-1c1`. Roadmap: "CH5.1c The bound's damping factor in the
input-relative measure", split on 2026-12-05 into CH5.1c1 (this: the pair fit) and CH5.1c2 (the factor
as an option, the FMM's confirmation on three classes, the sign-off). Proposal: §10 CH5.1; §3.6 ("The
bound", "Complex k"), §5.6, §3.5 (complex k's degrees), §2.

## Goal
Fit the damping factor of the diagonal form's bound per pair, so that the measured input-relative
rounding stays within 2E over S6's damped units and over the FMM's levels on damped W1 under CH5.1b's
degrees, and recommend one factor, with the classes it takes, for CH5.1c2 to confirm in the FMM.

## Acceptance
Proposal §10 CH5.1, verbatim: "regimes as Section 3.6, with S6's damped results; error within target over
a grid of (Re k D, Im k D) on W1". CH5.1c's *Done when* (roadmap), whose first half this task delivers: "a
factor e^{β Im(k)(|t| + 2a)} (or a form in between CH4.3a's E and E′) fitted per pair over S6's damped
units so that the input-relative rounding stays within 2E, with the classes it takes"; the second half,
"confirmed in the FMM on damped W1 (the errors within the 1.1 ratio of RCR's, within ε and the bound) on
each machine class whose time rule reads it; for sign-off as the default", is CH5.1c2's. CH5.1c's Also,
"under CH5.1b's complex-k degrees (`CH5_1B_COMPLEX`)": the FMM's levels here take those degrees. Its
second Also (where every level's degree at ε/1000 does worse than at ε/100) is an FMM question and goes to
CH5.1c2.

A pair study recommends; the FMM confirms before a PR asks to adopt a rule (the H6 gate's rule, gates/H6.md
§7). So this task asks for no default: its questions are the factor to confirm and CH5.1c2's runs.

## The measure and the form
- **Per pair, input-relative** (CH1.3c's input-side weighting, CH4.3a §5): the diagonal form's local
  against RCR's local of the same multipole, both evaluated at the target box's points by ref's L2P, the
  difference's ℓ2 norm over the ℓ2 norm of the same charges' field with k replaced by Re k (the undamped
  direct sum at the targets), the larger of φ̃ and ∇φ̃. Where that difference lies near E's floor
  (2 C₀u < measured < 10³ C₀u) it is read against ref's chain in double-double (`ExtendedM2l`, CH4.3c1)
  instead, so that RCR's own rounding is not taken for the diagonal form's.
- **The form.** E_d = C_T u |k||t| max_j (2j + 1)|h_j(k|t|)| e^{Im(k)(β_t |t| + β_a 2a)} + C₀ u: β_t = β_a = 1
  is S6's factor (the default), β_t = β_a = 0 is CH4.3a's E′, β_t = β_a = β the roadmap's e^{β Im(k)(|t| + 2a)},
  and β_t = 0 the factor of the radii alone, the "form in between" a model suggests (the signatures of
  complex k grow by e^{Im(k) a} on each side, the input-relative measure divides the pair's own decay out).
  Every form is E′ times a factor computed from k, the level, p and the class (constraint 9).
- **The fit.** Each measured point (unit, class, placement, build) asks for the least β_a, at a given β_t,
  with measured ≤ 2E_d; the fit is the largest over the points at each β_t on a grid (0, 0.1, …, 1), and
  the recommendation the (β_t, β_a) that takes the most classes on the FMM's levels, rounded up to the grid
  (a margin in the exponent). Also reported: the per-pair relative error within 2E under S6's factor (the
  check that the harness reproduces CH4.3a), and the classes each form takes against the classes whose
  input-relative error is within ε (CH4.3a §5's columns).
- **As run (after the results; the report §3, §4, questions 1 and 2).** Two departures from the above. (1) The
  `Far` placement shows rounding no damping factor answers for: where S6's factor is near 1 it measures up to
  2.33 E′ (C_T about 1.17×) and 605 u at E's floor (C₀ about 1.5×), real k as much as damped; at c = 1 one floor row
  at x_a = 0.43 asks β_a = 2.24. The fit therefore allows measured ≤ 2 c E_d with c = 1.25 (the near-real excess
  rounded up to 0.25), for sign-off as the reading of "within 2E" (question 1). (2) The candidates are rounded up
  to 0.05, not 0.1, and the report recommends the model's (0, 1) over the candidate that takes the most classes
  ((0, 0.90), 0.8 % more) for its margin (question 2).

## The units
- **S6's damped units** (`spikes/diagonal/SPIKE_REPORT.md` §1.4): η = Im k / Re k = 0.1 and 1, k a = 2^{j/2}
  (2.83 …), the degrees of the default rule at x = Re(k) a and ε/f for D1's six ε and f = 1, 10, 100 (the
  tolerances CH5.1b's term asks: ε_l ≥ ε/100), kept where the level is not pruned at ε by the default
  pruning (θ_D = 0.01) with its leaves one level below (the least pruning any tree gives it), up to
  k a = 128 (j = 14; the FMM's levels in D1 reach k a = 108, kD = 500's level 2). S6 swept 2.83–400 with
  three degree rules; the range above 128 is outside D1 and left out (stated in the report).
- **The FMM's levels on damped W1** (CH5.1a's grid, the domain the unit cube, a₀ = √3/2): Re kD ∈ {10, 30,
  100, 300, 500} × Im kD ∈ {1, 3, 10, 30, 100, 300}, levels l ≥ 2 with k a_l = Re kD √3 / 2^{l+1} ≥ 1.35 (the
  bound's rule reaches below S6's 2.8, the time rule does not; CH4.3a's lower end), kept where not pruned as
  above, D1's six ε, the degrees `DegreeRule::CALIBRATED.degree_for` (CH5.1b's term). Units are (k a, η, p);
  a unit both sets reach is measured once.
- Both builds of the transfer functions (`Direct`, C_T = 0.15; `Interpolated`, 0.23, the default).
- Two placements of 48 complex charges and 32 targets: `Uniform` (uniform in the box and its eight corners,
  CH4.3a's) and `Far` (a cluster at the source box's corner farthest from the target box and one at the target
  box's corner farthest from the source, within 5 % of the width: the largest source–target distances, S6's
  W1 patches whose points sat up to 2a beyond |t|).

## Read first
- `tetraleaf-validate/results/helmholtz-ch4-3a.md` §4–§6 (question 2), `docs/helmholtz/tasks/CH4.3a.md`.
- `spikes/diagonal/SPIKE_REPORT.md` §1.2–§1.5, §3 (the damping factor), §9 question 7.
- `tetraleaf-tables/tests/helmholtz/diagonal_transfer.rs`: `study_row`, `the_bound_on_the_fmms_levels`,
  `against_extended` (the pair chain to port).
- `tetraleaf-ref/src/helmholtz/diagonal/bound.rs` (`bound`, `BoundConstants`, `THETA`).
- `tetraleaf-exec/src/helmholtz/degree.rs` (`degree_for`, `CH5_1B_COMPLEX`), `pruning.rs` (`pruned_levels`).
- `tetraleaf-validate/src/helmholtz_yukawa_pairs.rs` (the pattern of a pair module and its example).

## Changes
- tetraleaf-validate: a module `helmholtz_diagonal_pairs` (the units, the placements, one unit's
  measurement on the 34 classes, the factor's arithmetic E′ → E_d and the least β_a per point) and an
  MPI-free example `helmholtz_diagonal_pairs` (the sets `s6`, `w1` or both, the builds, threads; one row per
  (unit, build, placement, class), and the origins of each unit). No library crate changes; no Laplace path.
- `tools/helmholtz/tasks/ch5-1c1-runs.sh` (stages `smoke`, `pairs`) and `ch5-1c1-tables.py` (`check`, `fit`,
  `classes`, `worst`) on `common.py`.
- Report `tetraleaf-validate/results/helmholtz-ch5-1c1.md`. Conventions: none. Public API: the module's.

## Tests that prove it
- `tests/helmholtz_diagonal_pairs.rs` (no MPI; a few seconds at opt-level 0):
  - the factor's arithmetic: E_d at (1, 1) is ref's `bound` (to rounding), at (0, 0) CH4.3a's E′ formula, and
    real k makes every factor 1; the least β_a reproduces measured = 2E_d where it binds;
  - the harness against CH4.3a's study at one unit: real k (k a = 8, p = 16) every class within 2E per pair
    against RCR, and the input-relative error at real k equal to the per-pair one's order (the undamped field
    is the field); damped (k a = 8, η = 0.1) every class within 2E per pair under S6's factor (CH4.3a §4), both
    placements;
  - the units: the sets are deterministic, each unit's degree is `degree_for`'s, no pruned level is in;
  - the placements: `Far`'s points lie in their boxes and at their corners.
- The study itself is the measurement, not a test (examples measure, `tetraleaf-validate/CLAUDE.md`).

## Checks
`/verify` (format, Clippy default and workspace all targets, also `cargo +stable`; tests at opt-level 1;
docs; validate's own checks). No MPI executable changes (the module and example need no MPI).

## Machine runs
- Kathleen, one `singlenode` job (1 × 40 threads, accuracy only, nothing timed): `ch5-1c1-runs.sh <out> smoke
  pairs`, release `helmholtz_diagonal_pairs`. The arithmetic is f64 with libm, so the machine class does not
  enter the rule's input; the FMM's three classes are CH5.1c2's. It decides the fit.

## Constraints and risks
- Constraint 1: Laplace not touched (a validate module, its example and test, scripts, documents).
- Constraint 9: every form is a function of k, the level, p and the class.
- Risks: the input-relative measure is per pair, not the FMM's output-relative one (CH4.3a §5); a factor fitted
  here may take classes whose FMM error exceeds the 1.1 ratio, which CH5.1c2 checks. Transfer functions that
  leave f64's range (η = 1 at k a 108, CH4.3a) are kept out by the pruning cut; any non-finite result is a
  finding the fit must not cover. The double-double re-read near E's floor is slow at large p.

## Pending runs
None. Kathleen job 688123 (node-c11a-019, 2026-12-05 10:04–10:07, 173 s, 40 threads; `2bcbe48d`): `smoke` and
`pairs`, 896 units, 121,856 rows, none non-finite. Raw output in `~/projects/fmm-archive/kathleen/runs/ch5-1c1/`.

## Open questions
The report's §8, for sign-off: (1) the reading of "within 2E" as within 2 c E_d, c = 1.25; (2) the factor CH5.1c2
confirms (recommended the model's e^{Im(k) 2a}); (3) amending proposal §3.6's "covers at every placement"; (4) the
farthest corners' undamped excess (no change recommended, CH5.1c2's real-k cases).

Signed off 2026-12-05 on #305, the user: "Q1-4 as rexommended". Applied: proposal §3.6 "Complex k" amended
and its Appendix A line (question 3); CH5.1c2's roadmap line names the factor e^{Im(k) 2a} (question 2), the
reading within 2 c E_d, c = 1.25 (question 1) and the real-k cases with C_T and C₀ unchanged (question 4).

## Self-review
A subagent (plan, proposal §2 and §10, the branch): one blocking finding, applied (the allowance c and the
model-over-fit choice recorded here and made question 1 and 2's text); its notes applied: the report's degree
ranges, E′'s worst under-prediction (2.5·10¹⁴), the 62 `Uniform` rows (11 read in double-double, all within 2E
input-relative), the binding rows' order and the floor-level binding row, the floor row's exponent (1.33), C₀'s 1.5×
apart from C_T's 1.17×, the margin's wording, "origins" for levels, the `Far` rows the rule would take (4,487 at
E ≤ θ·10⁻³); the module's comment on `Far`'s zero components and `term`'s docs; the test's E′ against a direct
maximum by `hankel_h` and real k's forms; the example's Cargo.toml comment; `tetraleaf-validate/CLAUDE.md`'s Map,
example list, Features and Tests lines.
