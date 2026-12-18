# CH5.4b1 The diagonal form's classes at the level's tolerance, and the term's constants again

Started 2026-12-07 on `tbetcke/h-ch5-4b1`. Roadmap: "CH5.4b1 The diagonal form at the level's tolerance, and the
term's constants again" (CH5.4b split into CH5.4b1 and CH5.4b2 on 2026-12-07, the user: "Split: b1 form, b2 verify
(Recommended)"). Proposal: §10 CH5.1 (the acceptance complex k's degrees serve); §3.5 ("Complex k"), §3.6 (the
diagonal form's bound and rule), §5.6, §9.1, §2. Review `docs/reviews/2026-12-06-H5.md` M28, A19. Builds on
CH5.4a (`docs/helmholtz/tasks/CH5.4a.md`, report `tetraleaf-validate/results/helmholtz-ch5-4a.md`); CH5.4b2's plan
is `docs/helmholtz/tasks/CH5.4b2.md` (drafted as CH5.4b's).

## How this task came about
CH5.4b started on 2026-12-07 to verify CH5.4a's candidate. Its first stage (`f1000`, NEON, W1 at 500 + 6–8i,
10⁻³, the form off and on; locust) found that the diagonal form's added error, not the degrees, made f = 1000
miss: ∇φ 0.045 ε with the form off, 1.26 ε with it on, at the same degrees. The form's classes are tested at θ ε,
the FMM's ε, on every level (`operator_diagonal::select`, and Auto's choice between the form and the waves),
while on complex k the degrees and the waves meet the complex-k term's tighter ε_l (CH5.1b). Under damping the
field the error is relative to shrinks, so the form's error stays at the scale of ε. A prototype
(`DiagonalTolerance::Level`, the classes at the term's ε_l) on the same cases (locust, outside the stages;
`runs/ch5-4b/neon-proto`):

| case (W1, NEON) | rule | ε | form off | form at ε | form at ε_l |
| --- | --- | --- | ---: | ---: | ---: |
| 500 + 6i | `CH5_1B_COMPLEX` (the default) | 10⁻⁵ | 0.555 ε | **1.09 ε** | 0.555 ε |
| 500 + 7i | `CH5_1B_COMPLEX` | 10⁻⁵ | 0.671 ε | **1.29 ε** | 0.671 ε |
| 500 + 7i | the candidate | 10⁻³ | 0.132 ε | 0.674 ε | 0.132 ε |
| 500 + 7i | the candidate | 10⁻⁵ | 0.0065 ε | 0.213 ε | 0.0065 ε |
| 500 + 7i | f = 1000 | 10⁻³ | 0.045 ε | **1.26 ε** | 0.046 ε |

(∇φ at §9.1's samples.) About half of the H5 gate's miss is the form's. With the form at ε_l the default's
degrees still miss over all targets at 500 + 7i (1.64 ε at 10⁻⁵, 1.72 ε at 10⁻³), so the degrees need the term
too. CH5.4a measured the need, and chose the candidate's × 1.5, with the form at ε, so part of that need may have
been the form's. The user split CH5.4b: this task makes the form read ε_l (opt-in) and measures the need again
under it, so that the constants are chosen on the rule CH5.4b2 then verifies and makes the default.

## Goal
Give the diagonal form an opt-in rule that tests its classes on complex k at the level's ε_l, measure CH5.4a's
need again under it, and re-choose the term's constants by CH5.4a's rule, as CH5.4b2's candidate (the term and
the form's tolerance together).

## Acceptance (roadmap *Done when*)
"the diagonal form's classes on complex k tested at the level's tolerance of the degree term (opt-in
`DiagonalTolerance::Level`; real k and Yukawa unchanged bit for bit), unit-tested against `diagonal_rule_classes`
at ε_l; the form's added error under the form at ε reported on the window (A19; CH5.4b's `form` and `f1000`
stages, AVX-512 and NEON); CH5.4a's need stage repeated with the form at ε_l on AVX-512 and NEON; the term's
constants re-chosen by CH5.4a's rule under it (the model, or the least multiple in {1.5, 2, 3} that covers every
measured need), within target on the window (Re kD 100–500 × Im kD 3–10, W1 and W1@16, D1's six ε) on both
classes with the form's added error reported; the default unchanged."

Within target (§9.1, D1's range): relative ℓ2 of φ and ∇φ at the samples ≤ ε and the worst box ≤ 100 ε
(`helmholtz_boxes`' measure). The form's added error is read against CH5.1c2's reading of `DIAGONAL_RATIO`
(1.1× the form off, or added at most 0.1 ε; proposal §9.1, "the error it adds, at most 0.1 ε").

## Read first
- `tetraleaf-validate/results/helmholtz-ch5-4a.md` §2, §4–§8; `docs/helmholtz/tasks/CH5.4a.md`.
- `tetraleaf-exec/src/helmholtz/operator_diagonal.rs` (`HelmholtzDiagonal`, `diagonal_rule_classes`, `select`,
  the module's "The rule"); `operator.rs` (`wave_tolerance`, the form's selection in `select_tables`, Auto's
  wave-level choice); `tests/helmholtz/diagonal.rs` (`the_damping_factor_of_the_rule`).
- `tetraleaf-validate/results/helmholtz-ch5-1c2.md` (the 1.1 ratio, the added error), `helmholtz-ch5-1c1.md`
  (the bound per pair under damping).

## Changes
- tetraleaf-exec `helmholtz::operator_diagonal`: `pub enum DiagonalTolerance { Fmm, Level }` (default `Fmm`, every
  release before); `DiagonalSettings::tolerance`; `select` tests level l's classes at the level's term tolerance
  under `Level` (a named `HelmholtzDiagonal::Tolerance` keeps its ε). `operator`: `term_tolerance` (the
  waves' `wave_tolerance` before its floor at min(ε, 10⁻⁸): the bound has no quadrature range, and a smaller ε_l
  only moves classes to RCR); `with_diagonal_tolerance`, `diagonal_tolerance`; Auto's wave-level choice reads the
  same tolerance; the complex-k term's setter re-chooses the tables when the form reads it.
  `fmm`: `HelmholtzFmmBuilder::diagonal_tolerance`. Exported from `helmholtz`.
- tetraleaf-validate: `Case::diagonal_tolerance` (`Fmm` named in `Case::new`, `None` in `Case::defaults`);
  `helmholtz_boxes --diagonal level` (the column "run" ends `, form level`).
- `tools/helmholtz/tasks/ch5-4-runs.sh`: `FORM` for `need` and `window` (`--diagonal level`, `off,level`). Tables:
  `ch5-4-tables.py` reads the form's runs (the form off, at ε, at ε_l) and the added error.
- Report `tetraleaf-validate/results/helmholtz-ch5-4b1.md`.
- Public API: `DiagonalTolerance`, the operator's and builder's setters, `Case::diagonal_tolerance`. No default
  changes; no tetraleaf-plan change, no convention, no dependency.

## Tests that prove it
- `tests/helmholtz/diagonal.rs` `the_form_at_the_levels_tolerance`: under `Level` the operator's classes on
  each level are `diagonal_rule_classes` at the term's ε_l (k = 40 + 0i, + 4i, + 12i, ε = 10⁻⁴, CH5.4a's
  candidate term), a subset of those at ε and fewer on some damped level; real k the same classes; a named
  `Tolerance(ε)` unchanged; the default `Fmm`; the term set before or after the setting gives the same classes.
- Existing: every Helmholtz test unchanged (the default `Fmm` is every earlier output bit for bit),
  `check_defaults` (validate), the four MPI executables at 2 and 4 ranks.
- FMM evidence (the f64 direct sum): the machine runs. Pair evidence: the bound per pair is CH5.1c1's,
  unchanged (the rule reads the same E at a smaller tolerance, so each class the form keeps meets θ ε_l); the
  degrees' pair evidence is CH5.4a's scans (the term's constants only rise or stay).

## Checks
`/verify` (fmt; Clippy default, workspace all targets, `cargo +stable clippy`, `--features rustfft`; docs
`-D warnings`; `cargo test` and `--workspace` at opt-level 1; the four Helmholtz MPI executables at 2 and 4
ranks). Laplace protection: no Laplace path. `ch5-4-tables.py selftest`, `shellcheck`, a `DRY_RUN` of each stage.

## Machine runs
Accuracy only, `helmholtz_boxes`, one rank with every core, complex charges, gradients, the constant density,
`--m2l defaults --pruning default`, D1's six ε, references cached (CH5.4b's caches). Kathleen `singlenode`
1 × 40 AVX-512 (c11b-004, -013 excluded); locust 1 × 72 NEON. Outputs `runs/ch5-4b1/<class>` (and CH5.4b's
`runs/ch5-4b/<class>` for the stages run before the split), archived to `~/projects/fmm-archive/<machine>/runs/`.
1. `f1000` (NEON) and `form` (NEON; AVX-512 job 689088 on this branch, the default `Fmm` the same bits as
   before), the candidate with `--diagonal off,default`: the form's added error at ε over the window (A19).
   NEON's ran on CH5.4b's branch before the split (the binary at d1bc8f50).
2. `need` with `FORM=level` (AVX-512, NEON): CH5.4a's need stage (W1 and W1@16, Re kD 100, 300, 500 × Im kD
   3–8, 10; the default and f ∈ {10, 30, 100, 300, 1000}) with the form at ε_l: 252 launches per class.
   Decides: the least f per case under the form at ε_l, and whether the default's term (`CH5_1B_COMPLEX`) with
   the form at ε_l covers it.
3. The constants by CH5.4a's rule: the model (s = 2/√3, n = 1/√3) first; where a measured least f exceeds
   its S, n (then s) by the least multiple in {1.5, 2, 3} covering every case on both classes.
4. `window` with `FORM=off,level` (AVX-512, NEON): the chosen candidate (and the default's term beside it)
   on W1 and W1@16 at Re kD 100–500 × Im kD 3–10: 160 launches per class. Decides: within target on the window
   with the form at ε_l, and the form's added error under it.
The rest (AVX2, the ends, random charges, CH5.1b's runs, the A B B A cost, Im kD to 1,000, the default) is
CH5.4b2's, under this task's signed-off candidate.

## Constraints and risks
- Constraint 1 (Laplace): no Laplace path (the Helmholtz diagonal form and degree modules, the harness).
  Constraint 2 (determinism): the classes are a function of k, the level and ε; the level call is unchanged.
  Constraint 9: `term_tolerance` reads k̂₀, the level and ε only, the same on every rank.
- The five rules:
  - Wider scope: `Level` changes the form's classes wherever the term tightens (complex k from Im kD > 0);
    the cases left out here (AVX2, the ends, strong damping, random charges) are CH5.4b2's verification.
  - Pair and FMM evidence: the bound per pair is unchanged (CH5.1c1); FMM evidence in stages 1, 2 and 4.
  - The worst case the record names: W1's constant density (CH5.4a); W1@16's 10⁻⁸ box at 500 + 4i.
  - A changed default re-opens calibrations: no default changes here. The calibration this task re-opens is
    CH5.4a's own constants (measured with the form at ε); CH5.4b2 lists the rest when it switches the default.
  - The machine class: the form's choice under Auto reads `Isa` (its costs and the time rule): two classes
    here, AVX2 in CH5.4b2.
- Risk: the form at ε_l takes fewer classes, so more pairs run RCR: the cost rises (indicative here, A B B A
  in CH5.4b2).

## Pending runs
None. Every stage ran, all exit 0. Kathleen (AVX-512): 689074 and 689075 (need, W1 and W1@16; node-c11a-032,
node-c11a-039), 689088 (form; node-c11a-014), 689112 (window; node-c11a-032). locust (NEON): `f1000`, `form` and
the prototype on CH5.4b's tree before the split; need and window on this branch, one detached chain each. Raw
outputs in `~/projects/fmm-archive/{kathleen,locust}/runs/ch5-4b1/` and `~/projects/fmm-archive/locust/runs/ch5-4b/`.
Report `tetraleaf-validate/results/helmholtz-ch5-4b1.md`.

## Deviations
- Stage 1 on AVX-512 ran on this branch (job 689088) after the first job (689048, `form` and `weak` on CH5.4b's tree)
  was cancelled by mistake after 5 `form` launches at the split, together with 689049 (`ends` and `random`,
  CH5.4b2's). The default `Fmm` gives the same bits
  on both trees.
- Stage 4 ran the model (`norm:12,0.1,100,1.1547005,0.57735027`), since stage 3's rule chose it (the model covers
  every case under the form at ε_l).
- Stage 3 read the need as the largest least S with the default counted (the report §4, §5): at 500 + 4i the
  least f (100) lies above the model's S (54.6), but the default passes at its own S (41.6), which acts per level
  with the ramp. The window runs 500 + 4i under the model.
- Self-review by a subagent: nothing blocking; its notes applied (the §4 columns defined, the reading of the
  rule stated in §5, Yukawa's claim cited to the code, the summary's figures, the f32 floor under `Level` in
  the docs, an Auto case under `Level` for CH5.4b2).
- Tables gained `formcost` (the form on over off, indicative) beside the planned modes.

## Record
- Debug test time (opt-level 0, M6, load about 5): `tetraleaf-exec`'s `helmholtz` test executable 165 s (153
  passed); the new test about 10 s.

## Open questions
The report's §11: (1) the model with the form at ε_l as CH5.4b2's candidate (or CH5.4a's × 1.5 for margin over
all targets); (2) the form's tolerance part of the candidate; (3) the default unchanged here. Signed off
2026-12-07, the user: "Q1-3 as recommended".
