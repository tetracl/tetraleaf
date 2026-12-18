# Helmholtz CH5.1c1: the damping factor's fit per pair in the input-relative measure

Task: docs/helmholtz/tasks/CH5.1c1.md (roadmap CH5.1c1, the first of CH5.1c's two parts; proposal §10
CH5.1; §3.6 "The bound" and "Complex k", §5.6). The diagonal form's rule takes an offset class c of a
level to the form where

E = C_T u |k||t| max_{j ≤ 2p} (2j + 1)|h_j(k|t|)| e^{Im(k)(|t| + 2a)} + C₀ u ≤ θ ε,

with S6's damping factor e^{Im(k)(|t| + 2a)}, fitted in the per-pair relative norm. CH4.3a (report §5,
question 2) found it over-predicting the input-relative rounding by up to 10²⁵ while E′, the bound without
it, under-predicts by up to 3.4·10⁶. This report fits a factor in between, per pair, over S6's damped
units and the FMM's levels on CH5.1a's damped W1 grid at CH5.1b's degrees:

E_d(β_t, β_a) = C_T u |k||t| max_j (2j + 1)|h_j(k|t|)| e^{Im(k)(β_t |t| + β_a 2a)} + C₀ u,

S6's factor at (1, 1), E′ at (0, 0). It is pair evidence: it recommends a factor, which CH5.1c2 confirms in
the FMM on three machine classes before any default changes (gates/H6.md §7).

## 0. Summary

1. **The factor of the radii alone fits; the distance's adds nothing.** With every measured input-relative
   error held within 2 c E_d (c = 1.25, the undamped excess of item 4, an allowance the plan did not foresee:
   question 1), the least β_a is 0.898 at β_t = 0 and
   falls by about 1.15 per unit of β_t; every form with β_t > 0 takes fewer classes (§4). The model behind
   it: a signature of complex k grows by up to e^{Im(k) a} on each side of the pair, and the input-relative
   measure divides out the pair's own decay, so the rounding over the undamped field grows like
   e^{Im(k) 2a}, the form (0, 1).
2. **About 40 % more classes than S6's factor, none above ε.** Over the 741 (case, level, ε) origins of the
   damped W1 grid (the interpolated build): within ε 16,669 classes; S6's factor takes 11,291, the model's
   (0, 1) 15,734 and the fit's (0, 0.90) 15,858, none of them with an input-relative error above ε; E′ takes
   16,495, 238 of them above ε (§5). At Im kD ≥ 30 S6's factor takes few or none at 10⁻⁶ and 10⁻⁸ (300 +
   100i at 10⁻⁸: 0, the model 82 of 90 within ε).
3. **A finding against S6's factor in its own norm.** In a placement new here, `Far` (the sources in a cluster
   at the source box's corner farthest from the target box, the targets at the target box's farthest
   corner), the per-pair error exceeds 2E under S6's factor by up to 2.5·10⁵ (k a 54, η 0.2), on 4,256 of
   23,358 rows (direct build; §2); 4,487 such rows (both builds) have E ≤ θ·10⁻³, so the rule would take them,
   up to 1.4·10⁵ E per pair. There the signature and the target's waves grow in the same direction
   while the pair's field decays over |t| + 2a, so the per-pair rounding grows like e^{Im(k)(|t| + 4a)}:
   S6's factor covered S6's placements, not the farthest corners. Proposal §3.6 says it "covers at every
   placement" (question 3). In the input-relative measure the same rows are within 2 c E_d of the model.
   The FMM measure, not the per-pair one, is the rule's acceptance: CH4.3a's damped FMM runs stayed at
   1.000× Rotation's under S6's factor.
4. **An undamped excess in the `Far` placement.** Where S6's factor is near 1 (Im(k)(|t| + 2a) ≤ 0.5), `Far`
   measures up to 2.33 E′ with the direct build (k a 8.12, η 0.01, p 22, class 1; per pair 2.27 E): C_T about
   1.17× S6's for the farthest corners; and at E's floor up to 605 u (k a 108, η 0.002, p 125, against the chain
   in double-double) against 2 C₀u = 400 u: C₀ about 1.5× (2.53 E′). Both independent of the damping (§3);
   `Uniform`, CH4.3a's placement, stays within 0.90 × 2E′. No damping factor answers for it, so the fit allows
   c = 1.25 (without it the fit is bound by the floor row at x_a = 0.43 and asks β_a = 2.24, which the rows that
   grow with damping never ask). CH4.3a's FMM margin of 16 covers both (question 4).
5. **The harness reproduces CH4.3a.** In the `Uniform` placement every row in S6's range (k a ≥ 2.8) is within
   2E per pair under S6's factor but 62 rows (of 46,716, both builds), all at p ≥ 65 with E within 3.7× its
   floor, where f64 RCR rounds more than the diagonal form (CH4.2a's and CH4.3a's reading; the per-pair column
   is not re-read in double-double here); their input-relative errors are within 2E (at most 1.12 E; 11 of them
   read against the chain in double-double; §2).

Recommendation for CH5.1c2: the model's factor e^{Im(k) 2a} (β_t = 0, β_a = 1), within 0.8 % of the fit's
classes and with a margin e^{0.1 Im(k) 2a} over the fit's bound on the damped rows; the near-real rows of item 4
get no margin from any factor (they reach 2.33 E under it, within 2 c E) (questions 1 and 2).

## 1. Setup

- Kathleen job 688123, node-c11a-019, `singlenode`, 2026-12-05 10:04–10:07 (173 s), release
  `helmholtz_diagonal_pairs` from `2bcbe48d`, 40 threads (units in parallel, the largest degree first), no
  MPI, nothing timed. `tools/helmholtz/tasks/ch5-1c1-runs.sh <out> smoke pairs`; the tables below from
  `tools/helmholtz/tasks/ch5-1c1-tables.py check|fit|classes|worst`. Raw output (15 MB) in
  `~/projects/fmm-archive/kathleen/runs/ch5-1c1/`.
- Units (k a, η, p), 896 (module docs of `tetraleaf_validate::helmholtz_diagonal_pairs`):
  - **S6's damped units**, 155: η = 0.1 and 1, k a = 2^{j/2} for j = 3–14 (2.83–128), p of the default rule at
    x = Re(k) a and ε/f for D1's six ε and f = 1, 10, 100 (the tolerances CH5.1b's term asks), kept where the
    default pruning (θ_D = 0.01) keeps the level at ε with its leaves one level below (the least pruning any
    tree gives it). S6 swept to k a 400; above 128 lies outside D1 (W1 at kD = 500 reaches 108 on level 2).
  - **The FMM's levels on CH5.1a's damped W1 grid**, 741: Re kD ∈ {10, 30, 100, 300, 500} × Im kD ∈ {1, 3, 10,
    30, 100, 300} (η 0.002–30), the domain the unit cube, levels l ≥ 2 with k a_l ≥ 1.35 (the bound's rule
    reaches below S6's 2.8, the time rule does not), D1's six ε, p = `DegreeRule::CALIBRATED.degree_for`
    (CH5.1b's complex-k term), kept as above. Every origin gave a unit of its own (the term moves p with
    Im k a₀), p 9–140 (S6's units p 8–162).
- Per unit both builds of the transfer functions (`Direct`, C_T = 0.15; `Interpolated`, 0.23, the default), two
  placements of 48 complex charges and 32 targets (`Uniform`: uniform in each box and its corners, CH4.3a's;
  `Far`: clusters within 5 % of the width at the two farthest corners), the 34 classes: 121,856 rows, none
  non-finite.
- Measures per row: **per pair**, the larger of the relative ℓ2 errors of φ̃ and ∇φ̃ of the diagonal form
  against RCR at (p, p) after ref's L2P (CH1.3d1's, CH4.3a's); **input-relative**, the same differences over the
  charges' undamped field (k replaced by Re k; CH1.3c's weighting, CH4.3a §5), read against ref's chain in
  double-double where it lies between 2 C₀u and 10³ C₀u (11,164 rows), so that RCR's rounding at the floor is
  not taken for the form's. Each row keeps E′ − C₀u, C₀u, Im(k)|t| and Im(k) 2a, from which the scripts form any
  E_d.

## 2. The harness against CH4.3a

Per pair against RCR under S6's factor, k a ≥ 2.8 (S6's range), per placement and build; the near-real rows
(Im(k)(|t| + 2a) ≤ 0.5) apart.

| placement | build | rows | largest per pair ÷ E | above 2E | near-real: largest ÷ E | near-real above 2E | below 2.8 above 2E |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| uniform | direct | 23,358 | 5.46 | 41 | 1.00 | 0 | 0 |
| uniform | interpolated | 23,358 | 4.48 | 21 | 0.95 | 0 | 0 |
| far | direct | 23,358 | 2.53·10⁵ | 4,256 | 10.6 | 2 | 527 |
| far | interpolated | 23,358 | 1.55·10⁵ | 4,029 | 10.9 | 1 | 553 |

- `Uniform`: the 62 rows above 2E all have p ≥ 65 and E ≤ 3.7 C₀u (56 of them p ≥ 72 and E < 3 C₀u), the
  largest at k a 108, p 129, class 33, per pair 2.05·10⁻¹³ against E = 3.8·10⁻¹⁴, input-relative 1.2·10⁻¹⁵:
  read as RCR's own rounding at E's floor (CH4.3a §4: up to 3.3 E there against RCR, where CH4.3a re-read per pair
  in double-double at p ≥ 72; this study re-reads only the input-relative column, which is within 2E on all 62,
  at most 1.12 E).
- `Far`: the excess grows with damping, the largest at k a 54, η 0.2, p 77, class 22 (per pair 2.3·10⁵
  against E = 0.90, a class the rule never takes; the input-relative 1.9·10⁻²³). Of the `Far` rows above 2E per pair
  (both builds), 4,487 have E ≤ θ·10⁻³ and 3,172 E ≤ θ ε at their unit's largest ε: classes the rule takes, up to
  1.4·10⁵ E per pair. Its near-real rows above 2E per pair: two at E's floor read
  against RCR (k a 16.2, p 31, class 18: 10.6–10.9 E per pair, 1.41–1.49 E′ input-relative in double-double) and
  one genuine (k a 8.12, η 0.01, p 22, class 1, direct: 2.27 E; §3).
- The pair's field decays like e^{−Im(k) d} over its distances d ≤ |t| + 2a, while the rounding of T F at the
  sample direction ŝ = −t̂ carries e^{Im(k) a} from the source cluster's signature and e^{Im(k) a} from the
  target cluster's waves, both largest there: per pair ~ e^{Im(k)(|t| + 4a)}, beyond S6's factor by
  e^{Im(k) 2a}. S6's placements (uniform, corners, W1 patches) never put both clusters at the far corners.

## 3. The undamped excess

The largest input-relative error over 2E′ where S6's factor is at most e^{0.5}; rounding no damping factor
answers for.

| placement | build | near-real rows | input ÷ 2E′ | row |
| --- | --- | ---: | ---: | --- |
| far | direct | 4,956 | 1.164 | k a 8.12, η 0.01, p 22, class 1 |
| far | interpolated | 4,956 | 0.717 | k a 8.12, η 0.01, p 22, class 1 |
| uniform | direct | 4,956 | 0.901 | k a 2.03, η 0.0033, p 9, class 0 |
| uniform | interpolated | 4,956 | 0.798 | k a 1.62, η 0.033, p 15, class 26 |

- The floor row k a 108.25, η 0.002, p 125, class 20, `Far` (Im(k)(|t| + 2a) = 1.33, just outside the near-real
  cut) reads 6.7·10⁻¹⁴ = 605 u against the chain in double-double, 2.53 E′ (direct) and 2.30 E′
  (interpolated): CH4.3c1 measured at most 149 u at the floor up to p = 251 on its placements, and C₀ = 200
  gives 2 C₀u = 400 u. With x_a = Im(k) 2a = 0.43 no plausible β_a mends it: at c = 1 it alone asks β_a = 2.24.
- So the farthest corners ask about 1.17× S6's C_T (direct build; E far above its floor) and about 1.5× its C₀ (the
  floor row, 605 u against 400 u), real k as much as damped. The fit below allows c = 1.25 (the largest near-real
  excess, 1.164, rounded up to 0.25; the floor row at 2.53 E′ = 1.27 × 2E′ needs no more under the fitted β_a):
  measured ≤ 2.5 E_d. This changes nothing in the rule; it keeps the damping factor from absorbing C_T's and C₀'s
  share (questions 1 and 4).

## 4. The fit

The least β_a per β_t with every row's input-relative error within 2 c E_d (both placements):

| β_t | β_a, c = 1 | β_a at c = 1.25, direct | interpolated | both |
| ---: | ---: | ---: | ---: | ---: |
| 0.0 | 2.242 | 0.881 | 0.898 | 0.898 |
| 0.1 | 2.033 | 0.766 | 0.783 | 0.783 |
| 0.2 | 1.825 | 0.650 | 0.667 | 0.667 |
| 0.3 | 1.617 | 0.535 | 0.552 | 0.552 |
| 0.4 | 1.409 | 0.419 | 0.436 | 0.436 |
| 0.5 | 1.201 | 0.304 | 0.321 | 0.321 |
| 0.6 | 0.993 | 0.188 | 0.206 | 0.206 |
| 0.7 | 0.784 | 0.073 | 0.090 | 0.090 |
| 0.8 | 0.576 | −0.042 | −0.025 | −0.025 |
| 0.9 | 0.368 | −0.158 | −0.141 | −0.141 |
| 1.0 | 0.160 | −0.273 | −0.256 | −0.256 |

- At c = 1.25 one row binds every β_t: k a 3.25, η 10, p 27, interpolated, `Uniform`, class 0 (W1 30 + 300i,
  level 3, 10⁻⁸; x_a = 65), a level the conservative pruning cut keeps and a real tree with coarser leaves may
  prune. It is a floor-level row: its Hankel term without the factor is about 10⁻³⁹ and its input-relative error
  5.1 C₀u (read in double-double), so its β_a is the exponent that lifts the term to the floor. The next rows grow
  with the damping (input-relative errors up to 10⁹ C₀u) and ask nearly as much: 0.881 (k a 32.48, η 1, p 53,
  `Far`), 0.881 (k a 32.0, η 1, p 55, `Uniform`), 0.880 (k a 2.17, η 10, p 25, `Far`), 0.873 (k a 54.1, η 0.2,
  p 77, `Far`). The fit is insensitive to c from 1.25 to 3 (β_a 0.87–0.90 at β_t = 0).
- Per η the largest needed β_a at β_t = 0 (c = 1.25): 0.77–0.87 at η 0.1–0.3, 0.83–0.88 at η 0.33–1, 0.82–0.90 at
  η 3–10, and at most 0.74 below η 0.1 (where x_a is small and the rows sit near the undamped excess): towards the
  model's 1, never above it.
- β_t trades against β_a at about 1.15 per unit (x_t/x_a ≈ 1.15 for the nearest classes, which bind); with
  β_t = 1 (S6's distance) β_a turns negative. The distance's factor is not what the measure asks.

## 5. The classes

Classes taken on the W1 set's 741 origins (each origin a kept level at one ε; summed over the origins), in
brackets those whose input-relative error exceeds ε at some placement:

| form (β_t, β_a) | interpolated | direct |
| --- | ---: | ---: |
| within ε | 16,669 | 16,743 |
| S6's factor (1, 1) | 11,291 | 11,433 |
| E′ (0, 0) | 16,495 (238) | 16,573 (227) |
| (0, 0.90), the fit | 15,858 | 15,958 |
| (0, 1), the model | 15,734 | 15,835 |
| (0.5, 0.35) | 15,534 | 15,625 |
| (0.8, 0) | 15,345 | 15,437 |
| (1.0, −0.25) | 15,204 | 15,299 |

Per W1 case (interpolated, summed over its kept levels; selected ε):

| Re kD | Im kD | ε | levels | within ε | S6 | E′ | (0, 1) | (0, 0.9) |
| ---: | ---: | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 30 | 100 | 10⁻⁶ | 2–4 | 77 | 0 | 86 (9) | 72 | 72 |
| 30 | 100 | 10⁻⁸ | 2–4 | 47 | 0 | 61 (14) | 38 | 44 |
| 100 | 10 | 10⁻⁶ | 2–6 | 75 | 59 | 73 | 68 | 68 |
| 100 | 30 | 10⁻⁶ | 2–6 | 76 | 16 | 75 (2) | 65 | 68 |
| 100 | 100 | 10⁻³ | 3–6 | 129 | 77 | 129 | 127 | 127 |
| 100 | 100 | 10⁻⁸ | 2–6 | 60 | 0 | 69 (9) | 50 | 57 |
| 300 | 30 | 10⁻⁶ | 2–7 | 129 | 82 | 127 | 121 | 121 |
| 300 | 100 | 10⁻⁶ | 2–7 | 124 | 10 | 130 (6) | 112 | 115 |
| 300 | 100 | 10⁻⁸ | 2–7 | 90 | 0 | 100 (10) | 82 | 84 |
| 300 | 300 | 10⁻⁸ | 3–7 | 80 | 0 | 93 (13) | 67 | 73 |
| 500 | 10 | 10⁻⁶ | 2–8 | 155 | 148 | 152 | 150 | 150 |
| 500 | 30 | 10⁻⁸ | 2–8 | 121 | 70 | 116 (2) | 108 | 114 |

- At Im kD ≤ 3 every form takes about the same classes (S6's factor is near 1). From Im kD = 10 S6's factor
  loses classes, and from Im kD = 30 at 10⁻⁶ and 10⁻⁸ nearly all; on the cases from Im kD = 30 with at least ten
  classes within ε the model takes 67–100 % of them (the least W1 30 + 30i at 10⁻⁷); E′ takes classes above ε from
  Im kD = 30.
- These are the bound's classes, before the time rule: on levels where the waves or RCR are cheaper, or where
  k a < 2.8 (`DIAGONAL_AUTO_MIN_KA`), Auto takes no class whatever the bound. What the FMM gains in classes
  and time is CH5.1c2's.

## 6. The worst ratios

The largest input-relative error over E per (η, k a), both builds and placements, every degree (selected rows;
the full table from `ch5-1c1-tables.py worst`):

| η | k a | input ÷ E, S6 | input ÷ E′ | input ÷ E, (0, 1) | input ÷ E, (0, 0.9) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.002 | 108.25 | 1.74 | 2.53 | 2.33 | 2.35 |
| 0.01 | 32.48 | 0.87 | 3.52 | 1.84 | 1.96 |
| 0.01 | 8.12 | 1.64 | 2.33 | 1.98 | 2.01 |
| 0.1 | 128.00 | 9.3·10⁻¹⁶ | 8.3·10⁸ | 6.4·10⁻³ | 8.3·10⁻² |
| 0.1 | 16.00 | 3.3·10⁻³ | 9.84 | 0.42 | 0.58 |
| 0.1 | 2.83 | 0.64 | 2.17 | 1.23 | 1.30 |
| 0.2 | 54.13 | 2.2·10⁻¹² | 4.1·10⁸ | 0.16 | 1.40 |
| 1 | 32.48 | 3.0·10⁻³⁶ | 1.9·10⁹ | 1.1·10⁻³ | 0.74 |
| 1 | 6.50 | 1.6·10⁻⁸ | 1.4·10⁴ | 0.13 | 0.47 |
| 1 | 1.35 | 6.0·10⁻³ | 3.41 | 0.23 | 0.30 |
| 3 | 2.17 | 1.5·10⁻⁸ | 2.1·10⁴ | 0.098 | 0.36 |
| 10 | 3.25 | 1.8·10⁻³⁵ | 5.13 | 6.6·10⁻³ | 2.36 |
| 10 | 1.62 | 3.9·10⁻¹⁸ | 1.1·10¹² | 0.049 | 1.24 |

- S6's factor over-predicts the damped rows by up to 10³⁶ (CH4.3a: 10²⁵ on its fewer units); E′ under-predicts
  by up to 2.5·10¹⁴ (η 1/3, k a 65), 1.2·10¹⁴ (η 0.2, k a 108), 1.1·10¹² (η 10) and 8·10⁸ (η 0.1, k a 128).
- Under the model every damped row (η ≥ 0.1) is within 1.23 E (η 0.1, k a 2.83); the rows above 2E are near-real
  (η ≤ 0.01) and the undamped excess of §3, which S6's factor meets at 1.64–1.74 E only because its factor is
  e^{0.2–1.4} there.
- The fit's (0, 0.90) reaches 2.36 E (η 10, k a 3.25: the binding row, within 2.5 E); the model's bound lies e^{0.1 x_a}
  above the fit's (e^{6.5} on that row, e^{0.54} at η 0.1, k a 27); on the near-real rows the two are the same.

## 7. What CH5.1c2 runs

- The factor (0, 1) (or as signed off) an option of the diagonal rule in f64: `tetraleaf_ref`'s bound with the
  factor's exponents, the tables' `class_bounds` with them, the exec rule's setting, the harness's option (f32
  keeps S6's factor: D3 runs f32 only for real k and weak damping, unmeasured here).
- The FMM on damped W1, W1@16 and W2 (both densities, D1's six ε) under the defaults with S6's factor, the model's
  and the form off (RCR's errors), on AVX-512, AVX2 (Kathleen) and NEON (locust): the errors within 1.1 of RCR's,
  within ε and the 100 ε box, the levels and classes taken and the times; and CH5.1c's second Also (W1 500 + 10i at
  10⁻⁶, every level's degree at ε/1000 worse than at ε/100).
- The undamped excess (§3) in the FMM measure: the real-k cases beside the damped ones, with the box measure.

## 8. Questions for sign-off

Signed off 2026-12-05 on #305: "Q1-4 as rexommended" (every question as recommended). Question 3 is applied in
the same PR (proposal §3.6 "Complex k", Appendix A); questions 1, 2 and 4 are on the roadmap's CH5.1c2.

1. **The reading of "within 2E".** The roadmap's CH5.1c1 and the plan ask every point within 2E; at c = 1 the
   fit is bound by the farthest corners' undamped rows (β_a = 2.24 at β_t = 0, from one floor row at x_a = 0.43),
   which no damping factor mends (§3). *Recommended*: read it as within 2 c E_d with c = 1.25, the near-real
   excess of the `Far` placement rounded up (rows up to 2.33 E under the model, the C_T and C₀ excess of question
   4), every damped row within 2E (at most 1.23 E under the model). Alternatives: c = 1 with β_a = 2.25 (S6's
   classes and fewer: the factor then grows faster than S6's on every level with Im(k) a ≳ 1); or the fit on the
   `Uniform` placement alone (β_a 0.90 at c = 1).
2. **The factor CH5.1c2 confirms.** *Recommended*: the model's e^{Im(k) 2a} (β_t = 0, β_a = 1): every damped row
   within 1.23 E, about 40 % more classes than S6's factor (15,734 against 11,291 of 16,669 within ε), none above
   ε, and its bound e^{0.1 Im(k) 2a} above the fit's. The plan said to recommend the candidate that takes the most
   classes (the fit's (0, 0.90), 15,858); the model is recommended instead for that margin, at 0.8 % fewer classes.
   Alternatives: the fit's (0, 0.90); keep S6's factor (no CH5.1c2 change).
3. **Proposal §3.6, "Complex k".** It says S6's factor "covers at every placement". *Recommended*: amend it now
   (the PR edits §3.6 with "(amended at CH5.1c1)" and a line in Appendix A): S6's factor covers S6's placements
   in the per-pair norm; with both clusters at the farthest corners the per-pair rounding grows like
   e^{Im(k)(|t| + 4a)}; the rule is judged by the input-relative measure per pair (here) and the FMM's (CH5.1c2).
   Alternative: amend at CH5.1c2 together with the factor.
4. **The undamped excess of the farthest corners** (C_T about 1.17× and C₀ about 1.5× S6's, direct build).
   *Recommended*: no change to C_T or C₀ (CH4.3a's FMM margin of 16; θ = 1/2 leaves the measured rounding within
   1.17 ε where E ≤ θ ε above the floor); CH5.1c2 reports the FMM's real-k cases beside the damped (its roadmap
   line's Also). Alternative: a task to refit C_T and C₀ over the `Far` placement for real k.
