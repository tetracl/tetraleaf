# Helmholtz CH5.4b1: the diagonal form at the level's tolerance, and the term's constants again

Task plan: `docs/helmholtz/tasks/CH5.4b1.md`. Branch `tbetcke/h-ch5-4b1`. Roadmap CH5.4b1 (CH5.4b split into
CH5.4b1 and CH5.4b2 on 2026-12-07, the user: "Split: b1 form, b2 verify (Recommended)"). Proposal §3.5
("Complex k"), §3.6 (the diagonal form's bound and rule), §5.6, §9.1; §10 CH5.1. Review
`docs/reviews/2026-12-06-H5.md` M28, A19. Builds on CH5.4a (`helmholtz-ch5-4a.md`).

Runs: `tools/helmholtz/tasks/ch5-4-runs.sh`, stages `f1000` and `form` (CH5.4b's, the form at ε), `need` and `window`
with `FORM=level` and `FORM=off,level` (this task's). Tables: `tools/helmholtz/tasks/ch5-4-tables.py`, modes `need`,
`summary`, `misses`, `form`, `formcost`, `classes`, `alltargets` (`--form off|eps|level` picks the rows). Raw
outputs: `~/projects/fmm-archive/kathleen/runs/ch5-4b1/avx512/`, `~/projects/fmm-archive/locust/runs/ch5-4b1/neon/`
and, for the stages run before the split, `~/projects/fmm-archive/locust/runs/ch5-4b/{neon,neon-proto}/`.

## 0. Summary

- **The finding (§2).** On complex k the diagonal form's classes were tested at θ ε, the FMM's ε, while the
  degrees and the waves meet the complex-k term's ε_l (CH5.1b), which is smaller wherever the field is damped.
  The field the error is relative to shrinks with the damping, so the form's error stays at the scale of ε
  while everything else is at ε_l. New, opt-in: `DiagonalTolerance::Level` tests level l's classes at the
  term's ε_l. The default (`Fmm`) is every earlier output bit for bit, and so are real k and Yukawa under
  `Level`.
- **The form's added error at ε (A19, §3).** With CH5.4a's candidate on the window (80 cases per class and tree,
  six ε), the form at ε adds up to 0.216 ε on AVX-512 (10⁻⁵) and 0.542 ε on NEON (W1, 10⁻³ at Re kD = 500). It is
  above both readings of `DIAGONAL_RATIO` (1.1× the form off and 0.1 ε) in 19 of 480 runs on AVX-512 and 22 of
  480 on NEON, mostly at 10⁻⁵. With f = 1000 (every level at ε/1000) it adds 1.0–1.4 ε, which was f = 1000's
  "miss" in CH5.4a. With the form at ε_l the added error in the window is at most 0.008 ε (§6).
- **The need again (§4).** CH5.4a's need stage, with the form at ε_l, on AVX-512 and NEON (504 launches,
  3,024 runs): the least f within target is 10–100. Under the form at ε, CH5.4a measured 10–300. The model
  (s = 2/√3, n = 1/√3, i.e. S = max(ramp, min(e^{Im kD}, |k|D/2))) covers every case on both classes. Of the
  two cases where CH5.4a found the model short, 500 + 7i's need of 300 was the form's, and 500 + 4i's
  (AVX-512 W1@16's 10⁻⁸ box) is now met by the ramp, which passes there. Even `CH5_1B_COMPLEX` alone passes
  every need run at the samples (worst 0.724 ε) once the form reads ε_l.
- **The constants (§5).** By CH5.4a's rule the model comes first, and it covers the need: the candidate is
  `norm:12,0.1,100,1.1547005,0.57735027` with `DiagonalTolerance::Level`.
- **The window (§6).** The model with the form at ε_l, beside the default's term, on W1 and W1@16, Re kD
  100–500 × Im kD 3–10, D1's six ε, the form off and at ε_l: 960 of 960 runs within target on
  AVX-512 and 960 of 960 on NEON (with the form at ε_l worst ℓ2 0.308 ε and 0.316 ε, worst box 65.5 ε and 27.4 ε;
  with it off 0.315 ε and 0.316 ε). The form at ε_l adds at most 0.004 ε to ℓ2 (ratio ≤ 1.08); its one large effect is a box at 10⁻⁸ (AVX-512
  W1@16 500 + 3i: 12.5 ε with the form off, 65.5 ε at ε_l, within the 100 ε bound).
- **Over all targets (§7; B19: reported, not gated).** The model reads above ε over all targets in 3 NEON runs
  (W1, 300 + 8i to + 10i, 10⁻³: ∇φ 1.05–1.09 ε, 0.27–0.28 ε at the samples, the same with the form off).
  AVX-512 has none (worst 0.961 ε). `CH5_1B_COMPLEX` with the form at ε_l reaches 2.07 ε (AVX-512) and 2.01 ε (NEON).
  CH5.4a's × 1.5 constants read at most 0.437 ε over all targets with the form off (CH5.4b's `form` stage,
  NEON), at 1.01–1.06× the model's build and evaluation (indicative).
- **Cost (§8, indicative).** The form at ε_l over the form off: 0.82–0.95× in geometric mean (build and one
  evaluation, both runs in one launch). The form at ε over the form off (the × 1.5 term): 0.82–0.93×. The form at ε_l keeps most
  of the form's saving.
- **Questions (§11).** The model with the form at ε_l as CH5.4b2's candidate (recommended), or CH5.4a's × 1.5
  for margin over all targets; the form's tolerance part of the candidate; the default unchanged here.

## 1. Setup

- `helmholtz_boxes`, one rank with every core: Kathleen `singlenode` 1 × 40 (AVX-512 native; c11b-004 and
  c11b-013 excluded) and locust 1 × 72 (NEON). Complex charges, gradients, the constant density (the record's
  worst for the degrees), `--m2l defaults --pruning default`, D1's six ε (10⁻³ … 10⁻⁸), references cached per
  case. Within target: §9.1's ℓ2 of φ and ∇φ at the samples ≤ ε and the worst box ≤ 100 ε. Trees and rules as
  CH5.4a §1: W1 at §9.1's N and W1@16; `default` (`CH5_1B_COMPLEX`), `f<f>` (every level and the waves at
  ε/f), `norm:c,c₂,F,s,n`.
- The form: `--diagonal off` (no diagonal form), the default (the classes at ε, "form at ε" below) and
  `--diagonal level` (`DiagonalTolerance::Level`, "the form at ε_l"). A launch named `-offon` runs the form off,
  then at ε; `-off_level` the form off, then at ε_l; `-level` the form at ε_l only. Both runs of a launch use
  the same tree, reference and degrees.
- Jobs: Kathleen 689074 (need W1, node-c11a-032, 1 h 03 min), 689075 (need W1@16, node-c11a-039, 47 min),
  689088 (form, node-c11a-014, 1 h 16 min), 689112 (window, node-c11a-032, 2 h 24 min). 689048 (the first form
  job, node-c11a-032, cancelled by mistake after 5 launches at the split) and 689049 (ends and random charges, cancelled at the split)
  are not used. locust: the `f1000` and `form` stages and the prototype (`neon-proto`) on CH5.4b's tree
  (d1bc8f50) before the split; then the need and window stages with the form at ε_l on this branch, one detached
  chain each. 252 need and 160 window launches on NEON, all exit 0. On AVX-512 252 need, 80 form and 160 window launches, all exit 0.

## 2. The form's tolerance

The diagonal form's rule (§3.6, CH1.3d1, CH5.1c1) keeps class c on level l when its bound E(l, c) ≤ θ ε.
Auto chooses between the form and the waves on a wave level at the same ε. On complex k the degrees and the
waves meet ε_l = ε min(1, e^{c₂ Im(k) a}/S) (CH5.1b; S from CH5.4a's `FieldNorm` when set). Under damping the
far field the error is relative to is smaller than the bound's scale by the same factor. So the form's error
on a damped level was at ε while the rest was at ε_l: about ε added in the FMM's relative error.

`DiagonalTolerance { Fmm, Level }` (`operator_diagonal`, default `Fmm`) and `DiagonalSettings::tolerance`. Under
`Level`, `select` tests level l's classes at `term_tolerance(l)`, and so does Auto's choice of the waves. That
is the waves' `wave_tolerance` before its floor at min(ε, 10⁻⁸): the bound has no quadrature range, and a
smaller ε_l only moves classes to RCR. A named `HelmholtzDiagonal::Tolerance(ε)` keeps its ε. Setting the
complex-k term after the setting re-chooses the tables. The builder's `diagonal_tolerance`, `Case::diagonal_tolerance`
and `helmholtz_boxes --diagonal level` expose it.

The test `tests/helmholtz/diagonal.rs` `the_form_at_the_levels_tolerance` (k = 40 + 0i, + 4i, + 12i, ε = 10⁻⁴,
CH5.4a's candidate term) checks the classes against `diagonal_rule_classes` at ε_l. They are a subset of those
at ε and fewer on a damped level (40 + 12i, level 2: 27 → 18). Real k gives the same classes. A named tolerance
is unchanged, and the term set before or after gives the same classes.

The prototype on the cases that found it (NEON W1, ∇φ at the samples; `neon-proto`):

| case | rule | ε | form off | form at ε | form at ε_l |
| --- | --- | --- | ---: | ---: | ---: |
| 500 + 6i | `CH5_1B_COMPLEX` | 10⁻⁵ | 0.555 ε | **1.09 ε** | 0.555 ε |
| 500 + 7i | `CH5_1B_COMPLEX` | 10⁻⁵ | 0.671 ε | **1.29 ε** | 0.671 ε |
| 500 + 7i | CH5.4a's × 1.5 | 10⁻³ | 0.132 ε | 0.674 ε | 0.132 ε |
| 500 + 7i | CH5.4a's × 1.5 | 10⁻⁵ | 0.0065 ε | 0.213 ε | 0.0065 ε |
| 500 + 7i | f = 1000 | 10⁻³ | 0.045 ε | **1.26 ε** | 0.046 ε |

About half of H5.G's miss (1.29 ε) is the form's.

## 3. The form's added error at ε (A19)

CH5.4a's candidate (`norm:12,0.1,100,1.7320508,0.8660254`) with `--diagonal off,default` over the window, W1 and
W1@16, Re kD 100–500 × Im kD 3–10, six ε (stage `form`: AVX-512 job 689088, NEON on CH5.4b's tree), and NEON's
`f1000` stage (W1, 500 + 6i to + 8i, 10⁻³). Added error = ℓ2 with the form at ε minus ℓ2 with it off, at §9.1's
samples, in ε:

| stage | class | tree | rule | runs | above 1.1× and 0.1 ε | worst added / ε | worst ratio |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: |
| f1000 | NEON | W1 | f1000 | 3 | 3 | **1.38** | 30.1 |
| f1000 | NEON | W1 | f300 | 3 | 3 | **0.349** | 3.01 |
| f1000 | NEON | W1 | × 1.5 | 3 | 3 | **0.542** | 5.61 |
| form | AVX-512 | W1 | × 1.5 | 240 | 11 | **0.216** | 40.2 |
| form | AVX-512 | W1@16 | × 1.5 | 240 | 8 | **0.135** | 30.8 |
| form | NEON | W1 | × 1.5 | 240 | 14 | **0.542** | 40.2 |
| form | NEON | W1@16 | × 1.5 | 240 | 8 | **0.136** | 30.8 |

By ε (stage `form`, both trees; runs above both readings of 80, and the worst added error):

| class | 10⁻³ | 10⁻⁴ | 10⁻⁵ | 10⁻⁶ | 10⁻⁷ | 10⁻⁸ |
| --- | --- | --- | --- | --- | --- | --- |
| AVX-512 | 0, 0.001 | 3, 0.131 | 14, 0.216 | 2, 0.138 | 0, 0.068 | 0, 0.004 |
| NEON | 7, 0.542 | 0, 0.080 | 13, 0.217 | 2, 0.140 | 0, 0.067 | 0, 0.004 |

Every run stayed within target with the form at ε under the × 1.5 term (CH5.4a's window), but the form takes up
to half of ε. The runs above both readings sit at Re kD = 500 (and 300 + 6i at 10⁻⁶), where the term's ε_l is
smallest. A tighter term gives a larger ratio (f = 1000: 30×). The form's error is fixed at the scale of ε
while the rest shrinks. That is CH5.4a §8's "the reason a tighter ε_l gives a larger error". With the form at
ε_l this added error is at most 0.008 ε (§6). The form's error is the bound's E at θ ε_l per class, and the
pair bound itself is CH5.1c1's, unchanged.

## 4. The need with the form at ε_l (stage `need`, `FORM=level`)

CH5.4a's need stage (W1 and W1@16, Re kD 100, 300, 500 × Im kD 3–8, 10; the default and f ∈ {10, 30, 100, 300,
1000}; six ε) with `--diagonal level`. AVX-512 (jobs 689074, 689075) and NEON: 504 launches, 3,024 runs, all
exit 0. Over classes and trees (the per-case table is `ch5-4-tables.py --form level need`):

| Re kD | Im kD | largest least f | within ε/2 | largest least S (the default counted) | default S | model's norm part | model covers |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 100 | 3 | 10 | 30 | 10 | 31.2 | 20.1 | yes |
| 100 | 4 | 30 | 30 | 30 | 41.6 | 50 | yes |
| 100 | 5 | 30 | 30 | 30 | 52 | 50.1 | yes |
| 100 | 6 | 30 | 30 | 30 | 62.4 | 50.1 | yes |
| 100 | 7 | 30 | 100 | 30 | 72.7 | 50.1 | yes |
| 100 | 8 | 30 | 100 | 30 | 83.1 | 50.2 | yes |
| 100 | 10 | 30 | 100 | 30 | 100 | 50.2 | yes |
| 300 | 3 | 10 | 10 | 10 | 31.2 | 20.1 | yes |
| 300 | 4 | 10 | 30 | 10 | 41.6 | 54.6 | yes |
| 300 | 5 | 30 | 100 | 30 | 52 | 148 | yes |
| 300 | 6 | 30 | 100 | 30 | 62.4 | 150 | yes |
| 300 | 7 | 100 | 100 | 72.7 | 72.7 | 150 | yes |
| 300 | 8 | 100 | 100 | 83.1 | 83.1 | 150 | yes |
| 300 | 10 | 100 | 100 | 100 | 100 | 150 | yes |
| 500 | 3 | 10 | 100 | 10 | 31.2 | 20.1 | yes |
| 500 | 4 | 100 | 100 | 41.6 | 41.6 | 54.6 | yes |
| 500 | 5 | 100 | 100 | 52 | 52 | 148 | yes |
| 500 | 6 | 100 | 100 | 62.4 | 62.4 | 250 | yes |
| 500 | 7 | 100 | 100 | 72.7 | 72.7 | 250 | yes |
| 500 | 8 | 100 | 100 | 83.1 | 83.1 | 250 | yes |
| 500 | 10 | 100 | 100 | 100 | 100 | 250 | yes |

"Within ε/2": the least f with every run within ε/2 and the box within 50 ε (a margin, not used by the rule). "The
model's norm part": min(e^{Im kD}, |k|D/2); the model's S is the larger of it and the ramp (default S). "Least S
(the default counted)": the least S that passes, where a passing default counts at its own S. The
term's S applies per level with its own ramp, while f applies one factor to every level, so the default can
pass where an f of the same size does not (500 + 4i: the default, S = 41.6, passes; f = 30 misses AVX-512
W1@16's 10⁻⁸ box at 176 ε). Under the form at ε CH5.4a's largest least f reached 300 at 500 + 7i. With the form
at ε_l f = 100 passes everywhere: NEON W1 500 + 7i at f = 100 reads 0.456 ε (CH5.4a: f = 100 missed, 1.15 ε at
10⁻⁵).

`CH5_1B_COMPLEX` with the form at ε_l passes all 252 need runs per class at the samples (worst ℓ2 0.724 ε, NEON
W1 500 + 7i; worst box 65.5 ε, AVX-512 W1@16 500 + 3i at 10⁻⁸). Over all targets it does not (§7).

## 5. The constants

CH5.4a's rule: the model (s = 2/√3, n = 1/√3) first; where a measured least f exceeds its S, n (then s) by the
least multiple in {1.5, 2, 3} covering every case on both classes. Here the need is read as the largest least S
with the default counted (§4): at 500 + 4i the least f is 100, above the model's 54.6, but the default passes at
S = 41.6, since its S acts per level with the ramp while f is one factor on every level. The model's S is at least
the default's on every level, and the window (§6) runs 500 + 4i under it. Read so, the model covers every case,
and the candidate is the model with the form at ε_l:

    S = max(min(100, max(1, 12 Im(k) a₀)), min(e^{(2/√3) Im(k) a₀}, |k| a₀/√3)),   ε_l = ε min(1, e^{0.10 Im(k) a}/S),

that is S_norm = min(e^{Im kD}, |k|D/2) with a₀ = D√3/2, the model of review M28; `norm:12,0.1,100,1.1547005,0.57735027`
in the harness, `FieldNorm::MODEL` in code, and `DiagonalTolerance::Level`. The ramp and c₂ are CH5.1b's. The
model's S is at most CH5.4a's × 1.5's, and 0.67× it where |k|D/2 binds (Re kD ≥ 300 at Im kD ≥ 6).

## 6. The window (stage `window`, `FORM=off,level`)

The model beside `CH5_1B_COMPLEX`, both with the form off and at ε_l, on W1 and W1@16, Re kD ∈ {100, …, 500} ×
Im kD ∈ {3, …, 10}, six ε: 40 cases per tree, class and rule, each run with the form off and at ε_l. With the form at ε_l, per class, tree and rule (need and window stages together for the default):

| class | tree | rule | launches | runs | runs outside | worst ℓ2 / ε | worst box / ε |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| AVX-512 | W1 | `CH5_1B_COMPLEX` | 61 | 366 | 0 | 0.422 | 52.1 |
| AVX-512 | W1 | the model | 40 | 240 | 0 | 0.308 | 12 |
| AVX-512 | W1@16 | `CH5_1B_COMPLEX` | 61 | 366 | 0 | 0.252 | 65.5 |
| AVX-512 | W1@16 | the model | 40 | 240 | 0 | 0.252 | 65.5 |
| NEON | W1 | `CH5_1B_COMPLEX` | 61 | 366 | 0 | 0.724 | 61.5 |
| NEON | W1 | the model | 40 | 240 | 0 | 0.316 | 27.4 |
| NEON | W1@16 | `CH5_1B_COMPLEX` | 61 | 366 | 0 | 0.253 | 28.3 |
| NEON | W1@16 | the model | 40 | 240 | 0 | 0.253 | 27.4 |

With the form off, the same 240 runs per row of the window: worst ℓ2 0.315 / 0.252 / 0.316 / 0.252 ε for the
model (AVX-512 W1, W1@16, NEON W1, W1@16), worst box 12 / 26.8 / 27.4 / 26.8 ε; no run outside. Both worst boxes of
65.5 ε are W1@16 500 + 3i at 10⁻⁸ on AVX-512, where the model and `CH5_1B_COMPLEX` have the same S (the ramp,
31.2) and the same degrees: 12.5 ε with the form off, 65.5 ε with the form at ε_l (ℓ2 0.078 ε either way). The
form's classes at ε_l still put a box error there, within the bound. CH5.4a's named worst case (AVX-512 W1@16
500 + 4i, the 10⁻⁸ box) is within target under the model with the form at ε_l.

The form's added error, the form at ε_l over the form off (§3's measure):

| class | tree | rule | runs | above 1.1× and 0.1 ε | worst added / ε | worst ratio |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| AVX-512 | W1 | `CH5_1B_COMPLEX` | 240 | 0 | 0.006 | 1.05 |
| AVX-512 | W1 | the model | 240 | 0 | 0.002 | 1.05 |
| AVX-512 | W1@16 | `CH5_1B_COMPLEX` | 240 | 0 | 0.0033 | 1.07 |
| AVX-512 | W1@16 | the model | 240 | 0 | 0.0039 | 1.08 |
| NEON | W1 | `CH5_1B_COMPLEX` | 240 | 0 | 0.008 | 1.03 |
| NEON | W1 | the model | 240 | 0 | 0.002 | 1.02 |
| NEON | W1@16 | `CH5_1B_COMPLEX` | 240 | 0 | 0.001 | 1.01 |
| NEON | W1@16 | the model | 240 | 0 | 0.001 | 1.01 |

No run of the model is outside target on either class, with the form off or at ε_l.

## 7. Over all targets (reported, not gated)

§9.1's gate reads the 1,000 samples; the harness also reports ℓ2 over every target of the reference (all points
where N ≤ 200,000, else the samples and two targets per box of the deepest level; B19's measure). With the form
at ε_l:

| class | tree | rule | runs | worst ℓ2 / ε, samples | worst ℓ2 / ε, all targets | all targets > ε | at |
| --- | --- | --- | ---: | ---: | ---: | ---: | --- |
| AVX-512 | W1 | `CH5_1B_COMPLEX` | 366 | 0.422 | **2.07** | 26 | 400 + 10i, 10⁻⁴ |
| AVX-512 | W1 | the model | 240 | 0.308 | 0.961 | 0 | 200 + 10i, 10⁻⁴ |
| AVX-512 | W1@16 | `CH5_1B_COMPLEX` | 366 | 0.252 | 0.5 | 0 | 300 + 6i, 10⁻⁸ |
| AVX-512 | W1@16 | the model | 240 | 0.252 | 0.412 | 0 | 200 + 10i, 10⁻⁴ |
| NEON | W1 | `CH5_1B_COMPLEX` | 366 | 0.724 | **2.01** | 42 | 500 + 5i, 10⁻⁵ |
| NEON | W1 | the model | 240 | 0.316 | **1.09** | 3 | 300 + 10i, 10⁻³ |
| NEON | W1@16 | `CH5_1B_COMPLEX` | 366 | 0.253 | 0.413 | 0 | 200 + 10i, 10⁻⁴ |
| NEON | W1@16 | the model | 240 | 0.253 | 0.413 | 0 | 200 + 10i, 10⁻⁴ |

(`CH5_1B_COMPLEX`'s rows count the need and window stages.)

The model's three NEON runs above ε are W1 at 300 + 8i, + 9i and + 10i at 10⁻³: ∇φ 1.05, 1.08 and 1.09 ε over all
targets against 0.27–0.28 ε at the samples, the same with the form off (so the degrees, not the form), and about
2,650 of 18,412 boxes of the deepest level above ε in ∇φ (worst 20.9 ε). The model's S there is 150; CH5.4a's
× 1.5 (S = 225) reads at most 0.437 ε over all targets on its `form` stage's form-off rows (W1 and W1@16, the
whole window, NEON; the form off equals the form at ε_l to the digits shown, §2). `CH5_1B_COMPLEX` with the form
at ε_l misses over all targets in many more runs (up to 2.07 ε): the old ramp's degrees are short over all
targets, which the samples do not show.

## 8. Cost (indicative)

Build plus one evaluation, the form on over the form off in the same launch (`formcost`; both runs in one
process, so CH4.3b2c's run-order drift applies; no decision rests on these):

| stage | class | tree | rule | form on | runs | on / off: geometric mean | smallest | largest |
| --- | --- | --- | --- | --- | --- | ---: | ---: | ---: |
| form | AVX-512 | W1 | × 1.5 | at ε | 240 | 0.86 | 0.62 | 1.34 |
| form | AVX-512 | W1@16 | × 1.5 | at ε | 240 | 0.82 | 0.49 | 1.15 |
| form | NEON | W1 | × 1.5 | at ε | 240 | 0.93 | 0.47 | 1.57 |
| form | NEON | W1@16 | × 1.5 | at ε | 240 | 0.89 | 0.61 | 1.06 |
| window | AVX-512 | W1 | the model | at ε_l | 240 | 0.87 | 0.63 | 1.30 |
| window | AVX-512 | W1@16 | the model | at ε_l | 240 | 0.84 | 0.48 | 1.12 |
| window | NEON | W1 | the model | at ε_l | 240 | 0.95 | 0.80 | 1.12 |
| window | NEON | W1@16 | the model | at ε_l | 240 | 0.90 | 0.61 | 1.05 |

`CH5_1B_COMPLEX` at ε_l: 0.86, 0.82, 0.95, 0.89 in the same order.

The model against CH5.4a's × 1.5, both with the form off (different launches and stages on the same machine):
× 1.5 / model 1.063 (W1) and 1.014 (W1@16) on NEON, 1.038 and 1.049 on AVX-512, in geometric mean. The × 1.5 term's
degrees are 0–2 higher on most levels, and 11–14 higher on one level in 20 of 480 runs on each class. CH5.4b2 times
the chosen term A B B A.

## 9. For CH5.4b2

- **The candidate** is this report's signed-off answer (§11): the term's constants and `DiagonalTolerance::Level`
  together. CH5.4b2's plan (`docs/helmholtz/tasks/CH5.4b2.md`) and its wip branch (`tbetcke/h-ch5-4b2-wip`,
  local, with CH5.4a's × 1.5 constants as `FieldNorm::CH5_4B`) take the signed-off constants.
- **Over all targets.** §7's misses are outside the gate (B19), but CH5.4b2's stages should report the
  all-target ℓ2 beside the samples' (the `alltargets` mode), on AVX2, the ends and the random charges.
- **Strong damping.** n |k| a₀ grows with |k|. The model's S at 30 + 1000i is 500 (the × 1.5's 750), against
  CH5.1b's measured needs of 10–100 at Im kD 100–300. M29's scan to Im kD = 1,000 is CH5.4b2's.
- **The calibrations a changed default re-opens** (the five rules' fourth): with the form at ε_l the form takes
  fewer classes on damped levels and Auto's choice between the form and the waves reads ε_l. CH5.1c1's radii and
  CH5.1c2's `DIAGONAL_RATIO` reading were measured with the form at ε; CH5.2's weak damping and CH5.3's FMM3D
  comparison under `CH5_1B_COMPLEX`. CH5.1b §9's list adds the rest. No default changes here.
- **AVX2** has not run (CH5.4b2's first item): Auto's choice of the form reads `Isa`.

## 10. What does not change

The default (`DiagonalTolerance::Fmm`, `ComplexDegrees::Scaled(CH5_1B_COMPLEX)`): every output bit for bit;
every earlier Helmholtz test passes unchanged. Real k under `Level` gives the same classes (the test, §2); Yukawa
takes no diagonal form (`select` is not called for it, and its imaginary k̂ is outside Auto's range), so `Level`
cannot change it. No Laplace path is touched.

## 11. Questions for sign-off

1. **CH5.4b2's candidate: the model with the form at ε_l.** `FieldNorm::MODEL` (s = 2/√3, n = 1/√3) with CH5.1b's
   ramp, and `DiagonalTolerance::Level`. It covers the need on both classes (§4) and is within target on the
   window (§6), by CH5.4a's rule. Recommended: yes. Alternatives: CH5.4a's × 1.5 constants with the form at ε_l
   (all-target ℓ2 ≤ 0.44 ε where the model reaches 1.09 ε at 10⁻³, §7; about 1.01–1.06× the cost, §8, and a
   larger S at strong damping); `CH5_1B_COMPLEX` with the form at ε_l (passes at the samples, misses up to 2.07 ε
   over all targets).
2. **The form's tolerance is part of the candidate.** CH5.4b2 verifies and makes the default the term and
   `DiagonalTolerance::Level` together (the roadmap's CH5.4b2 line already says so). Recommended: yes.
3. **The default stays unchanged in CH5.4b1** (as planned). Recommended: yes.

Signed off 2026-12-07, the user: "Q1-3 as recommended". CH5.4b2's candidate is the model with the form at ε_l,
the form's tolerance part of it; the default is unchanged here.
