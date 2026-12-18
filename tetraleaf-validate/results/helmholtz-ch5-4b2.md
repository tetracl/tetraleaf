# Helmholtz CH5.4b2: the term's verification and the default

Task plan: `docs/helmholtz/tasks/CH5.4b2.md`. Branch `tbetcke/h-ch5-4b2`. Roadmap CH5.4b2. Proposal §3.5 ("Complex k"),
§3.6 (the diagonal form's rule), §5.6, §9.1; §10 CH5.1. Review `docs/reviews/2026-12-06-H5.md` M28, M29, A18, A19,
B26. Builds on CH5.4a (`helmholtz-ch5-4a.md`) and CH5.4b1 (`helmholtz-ch5-4b1.md`), whose signed-off candidate this
task verifies and makes the default.

Runs: `tools/helmholtz/tasks/ch5-4-runs.sh`, stages `window` (AVX2), `ends`, `random`, `ch51b`, `weak`, `time`, with the
binary and the script frozen at 61b2bccd in `runs/ch5-4b2/bin/` on each machine. Tables:
`tools/helmholtz/tasks/ch5-4b2-tables.py`, modes `summary`, `misses`, `alltargets`, `form`, `byim`, `pairs`, `time`. Raw
outputs: `~/projects/fmm-archive/kathleen/runs/ch5-4b2/{avx512,avx2}/` and
`~/projects/fmm-archive/locust/runs/ch5-4b2/neon/`.

## 0. Summary

- **The candidate, now the default.** `CH5_4B_COMPLEX` (CH5.1b's ramp with `FieldNorm::MODEL`, s = 2/√3,
  n = 1/√3) as `DegreeRule::CALIBRATED`'s complex-k term, and `DiagonalTolerance::Level` (the diagonal form's
  classes tested at the term's ε_l) as `HelmholtzFmmBuilder`'s default. The level tolerance is

  ε_l = ε · min(1, e^{0.10 Im(k) a_l} / S), S = max(min(100, max(1, 12 Im(k) a₀)), min(e^{Im kD}, |k|D/2)),

  with D the side of the domain's cube and a₀ = D√3/2 its circumradius (the ramp is 10.4 Im kD): S is CH5.1b's ramp up to Im kD ≈ 3.65, and beyond it the larger of
  the ramp and the field's norm min(e^{Im kD}, |k|D/2) (the ramp's cap of 100 stays the larger wherever |k|D < 200,
  e.g. 30 + 100i). Where the ramp is the larger the degrees and waves are the old default's, and the change is
  the form's tolerance alone. `DegreeRule::CH5_1B` and `--rule ch5-1b` keep the old term; real k and Yukawa are unchanged bit for
  bit (§11).
- **Within target everywhere but one known case.** On AVX-512, AVX2 and NEON, every stage's candidate run is
  within ε at the samples and within the 100 ε box, except W1 at 30 + 1000i (§9.1's N), which returns NaN under the
  old default and the candidate alike: level 2 (k a = 6.49) takes the diagonal form under strong damping, CH5.5's
  defect, which the H5 gate thought unreachable under the defaults (§9).
- **AVX2 on the window (§2).** 480 runs of the candidate, the form at ε_l: 0 outside, worst 0.308 ε and a 65.5 ε box,
  none above ε over all targets; the form adds at most 0.004 ε. CH5.4b1's 960 of 960 on AVX-512 and NEON, now on
  the third class.
- **The ends and the scan to Im kD = 1,000 (§3, M29).** The candidate is nowhere worse than the old default on the
  same case and class beyond rounding (its box larger in 5 cases, by 0.01 ε), and at the strong end it removes the old default's only box misses: W1@16 at
  Re kD 30–500 + 1000i, 10⁻⁸, worst box 130–145 ε under the old default, 62 ε under the candidate. On NEON's W1
  ends the worst ℓ2 falls from 0.451 ε to 0.126 ε.
- **Random charges (§4, A18).** 116 launches per class, OLD and CAND: within target but for the NaN case; worst
  0.0124 ε (AVX-512, AVX2) and 0.0298 ε (NEON). The over-solve on random charges stays as A18 found it.
- **CH5.1b's runs repeated (§5).** 110 launches (660 runs) per class: 0 outside on all three. Worst 0.278 ε (AVX-512,
  AVX2) and 0.323 ε (NEON), boxes ≤ 19.8 ε and 29.6 ε; CH5.1b's own worst under its term was 0.733 ε and 57.7 ε.
- **CH5.2's weak cases (§6).** W2 at §9.1's N and W3 at 10⁶, CH5.2's 22 values of k, both densities, the form
  off and at ε_l: 0 outside; worst 0.565 ε (AVX-512) and 0.605 ε (NEON), CH5.2's own figures (the worst is at
  Im kD 0.1, below the crossover). The form at ε_l adds at most 0.0057 ε (A19's reading: above 1.1× and 0.1 ε in
  no run).
- **Over all targets (§7, B19, reported).** None on AVX-512 or AVX2; 3 NEON runs above ε (five distinct cases with CH5.4b1 §7's
  300 + 8i and + 9i, the same rule; added at CHA.9) over all targets (1.01–1.09 ε; 0.28–0.32 ε at
  the samples), CH5.4b1's known 300 + 10i, plus 300 + 30i and 500 + 100i. The old default on the same W1 grid is above ε in 10
  runs, up to 1.80 ε; at 300 + 10i and 300 + 30i (10⁻³) the two rules give the same digits.
- **Cost (§8, B26).** A B B A, build plus one evaluation, candidate over the old default on random charges:
  1.00–1.10× in geometric mean per ε on AVX-512, 1.06–1.10× on AVX2 and 1.02–1.05× on NEON; per case at most
  1.16× (AVX-512, 500 + 30i at 10⁻⁵), 1.21× (AVX2, 300 + 5i at 10⁻⁸) and 1.11× (NEON). The evaluation carries it
  (1.05–1.16× in geometric mean); the build is 0.96–1.00× but for one millisecond-scale case. Below the crossover,
  where only the form's tolerance changes, 0.98–1.06× (100 + 2.5i, 500 + 2.5i).
- **The verified range (§9).** Re kD ≤ 500 and Im kD ≤ 1,000 on W1 and W1@16 (constant density, random
  charges), Im kD ≤ 300 on CH5.1b's grid, Im kD ≤ 50 on CH5.2's weak cases; D1's six ε; AVX-512, AVX2 and NEON.
  Outside it: W1 at Re kD 30 + 1000i (NaN, CH5.5).
- **Questions (§12).** The default switch; the proposal's amendments; the stated range.

## 1. Setup

- `helmholtz_boxes`, one rank with every core: Kathleen `singlenode` 1 × 40 (AVX-512 native; AVX2 as `P2P=avx2
  CLASS=avx2`, the harness naming the ISA; c11b-004 and c11b-013 excluded) and locust 1 × 72 (NEON). Complex
  charges, gradients, `--m2l defaults --pruning default`, D1's six ε (10⁻³ … 10⁻⁸) unless named, references cached
  per case (the f64 direct sum). Within target (§9.1, D1's range): ℓ2 of φ and ∇φ at the 1,000 samples ≤ ε and the
  worst box of the deepest level ≤ 100 ε. "All" is the ℓ2 over every target of the reference (B19), reported, not
  gated.
- Rules, always named on the command line so no launch reads the binary's default:
  - OLD: `--complex scaled:12,0.1,100 --diagonal fmm` (`CH5_1B_COMPLEX` with the form at ε; the default before
    this task).
  - CAND: `--complex norm:12,0.1,100,1.1547005383792515,0.5773502691896258 --diagonal level` (MODEL's digits, so
    the new default is these runs' rule bit for bit).
- Trees: W1 at §9.1's N (the sphere, N grows with Re kD), W1@16 (10⁵, leaf size 16), W2 and W2x100 at 10⁵
  (CH5.1b's grid), W2 at §9.1's N and W3 at 10⁶ (CH5.2's).
- Jobs: Kathleen 689337 (AVX-512 `ends`, `random`, `ch51b`, `weak`; node-c11b-030, 4 h 33 min); 689336 (AVX2
  `window`, `ends`, `random` and 107 of `ch51b`'s 110 launches; node-c11a-115, cut at its 6 h limit inside one launch,
  whose partial output was removed); 689431 (AVX2, the last 3 `ch51b` launches with `SKIP_DONE`, then `time`;
  node-c11a-115, 24 min); 689411 (AVX-512 `time`; node-c11a-025, 15 min); 689445 (AVX-512 and AVX2, `time` at
  100 + 2.5i and 500 + 2.5i, after the self-review; node-c11a-115). locust: one detached chain (`ends`, `random`, `ch51b`, `weak`, then `time` with the quiet gate; 470
  launches, 21:34–01:02 on 2026-12-07/08, others' load ≤ 3 % during `time`), and the old rule on CH5.1b's W1 grid
  (50 launches, §7), and the `time` stage at 100 + 2.5i and 500 + 2.5i (24 launches, §8).

| stage | what | AVX-512 | AVX2 | NEON |
| --- | --- | ---: | ---: | ---: |
| `window` | W1, W1@16, Re kD 100–500 × Im kD 3–10, OLD's degrees and CAND's, the form off and at ε_l | (CH5.4b1) | 160 | (CH5.4b1) |
| `ends` | W1, W1@16: Re kD 100–500 × Im kD 1, 2.5; Re kD 30–500 × Im kD 500, 1,000; OLD and CAND | 72 | 72 | 72 |
| `random` | W1 random charges, the window's and the ends' cases; OLD and CAND | 116 | 116 | 116 |
| `ch51b` | CH5.1b's grid (W1@16, W2, W2x100 at 10⁵) and W1 grid (both densities); CAND | 110 | 110 | 110 (+50 OLD) |
| `weak` | W2 at §9.1's N, W3 at 10⁶, CH5.2's 22 k, both densities; CAND, the form off and at ε_l | 88 | – | 88 |
| `time` | W1 random charges, 7 k × 3 ε, OLD and CAND, A B B A, one setting per launch | 84 | 84 | 84 |

Every launch exited 0: 470 + 50 + 24 on NEON, 470 + 24 on AVX-512, 542 + 24 on AVX2.

## 2. AVX2 on the window (A19 on the third class)

`window` with `FORM=off,level`, as CH5.4b1 §6 ran it on AVX-512 and NEON: W1 and W1@16, the constant density, Re kD
100–500 × Im kD 3–10, D1's six ε; OLD's degrees (`scaled:12,0.1,100`) and the candidate's, each with the form off and
at ε_l in one launch (so OLD's rows here are its degrees with the form at ε_l, not the old default).

| tree | degrees | form | runs | outside | worst ℓ2 / ε | worst box / ε | worst all / ε | all > ε |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| W1 | CAND | at ε_l | 240 | 0 | 0.308 | 12 | 0.961 | 0 |
| W1 | CAND | off | 240 | 0 | 0.315 | 12 | 0.959 | 0 |
| W1 | OLD | at ε_l | 240 | 0 | 0.422 | 52.1 | **2.07** | 17 |
| W1 | OLD | off | 240 | 0 | 0.417 | 52.2 | **2.07** | 17 |
| W1@16 | CAND | at ε_l | 240 | 0 | 0.252 | 65.5 | 0.412 | 0 |
| W1@16 | CAND | off | 240 | 0 | 0.252 | 26.8 | 0.408 | 0 |
| W1@16 | OLD | at ε_l | 240 | 0 | 0.252 | 65.5 | 0.5 | 0 |
| W1@16 | OLD | off | 240 | 0 | 0.252 | 28.3 | 0.408 | 0 |

AVX2 matches AVX-512 to the digits shown on every row that CH5.4b1 §6 and §7 report (worst ℓ2 0.308 ε, the 65.5 ε box at
W1@16 500 + 3i, 10⁻⁸, all-target 0.961 ε; OLD's degrees 2.07 ε over all targets). The form's added error (`form`):

| tree | degrees | runs | above 1.1× and 0.1 ε | worst added / ε | worst ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| W1 | CAND | 240 | 0 | 0.002 | 1.05 |
| W1 | OLD | 240 | 0 | 0.006 | 1.05 |
| W1@16 | CAND | 240 | 0 | 0.0039 | 1.08 |
| W1@16 | OLD | 240 | 0 | 0.0033 | 1.07 |

## 3. The ends and the scan to Im kD = 1,000 (M29)

`ends`: W1 and W1@16, the constant density, Re kD 100–500 (steps of 100) × Im kD 1 and 2.5, and Re kD 30, 100, 300,
500 × Im kD 500 and 1,000; OLD and CAND, D1's six ε: 18 cases per tree, rule and class.

| class | tree | rule | runs | outside | worst ℓ2 / ε | worst box / ε | worst all / ε |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| AVX-512 | W1 | OLD | 108 | 5 (NaN) | 0.099 | 6.67 | 0.297 |
| AVX-512 | W1 | CAND | 108 | 5 (NaN) | 0.099 | 5.36 | 0.297 |
| AVX-512 | W1@16 | OLD | 108 | **4** | 0.0907 | **145** | 0.664 |
| AVX-512 | W1@16 | CAND | 108 | 0 | 0.0866 | 62 | 0.283 |
| AVX2 | W1 | OLD | 108 | 6 (NaN) | 0.099 | 6.67 | 0.297 |
| AVX2 | W1 | CAND | 108 | 6 (NaN) | 0.099 | 5.36 | 0.297 |
| AVX2 | W1@16 | OLD | 108 | **4** | 0.0907 | **145** | 0.664 |
| AVX2 | W1@16 | CAND | 108 | 0 | 0.0866 | 62 | 0.283 |
| NEON | W1 | OLD | 108 | 6 (NaN) | 0.451 | 27 | 0.989 |
| NEON | W1 | CAND | 108 | 6 (NaN) | 0.126 | 12.2 | 0.289 |
| NEON | W1@16 | OLD | 108 | **4** | 0.14 | **145** | 0.664 |
| NEON | W1@16 | CAND | 108 | 0 | 0.0903 | 62 | 0.283 |

- **The old default's box misses at Im kD = 1,000.** W1@16 at 30, 100, 300 and 500 + 1000i at 10⁻⁸: ℓ2 0.007–0.011 ε but
  the worst box 130–145 ε, on every class, to the digits shown (the classes' differences, in P2P, P2M and L2P, are
  below them). The candidate's S there is |k|D/2 = 500–559 against the ramp's 100; its worst box at Im kD 1,000 is 62 ε. The H5 gate
  (M29) checked W1@16 at 30 + 1000i at 10⁻⁶ only (worst box 12.3 ε), and the proposal states Im kD 1,000 verified
  there; at 10⁻⁸ the old default misses the box bound, at every Re kD of the scan.
- **The NaN (§9).** W1 at 30 + 1000i, every ε on NEON and AVX2 (six) and 10⁻⁴ … 10⁻⁸ on AVX-512 (five; at 10⁻³
  AVX-512's level 2 takes no form class, and the run is 2·10⁻¹³). OLD and CAND alike.
- **Below the crossover** (Im kD 1 and 2.5) the two rules take the same degrees and waves; the differences are the
  form's tolerance alone: NEON's W1 worst 0.451 ε (OLD, the form at ε) against 0.126 ε (CAND).
- Per case and class (`ends` and `random`, the worst over the six ε compared case by case): the candidate's ℓ2 is
  nowhere larger than the old default's, and its worst box is larger in 5 cases, by 0.01 ε (W1 300 + 1i and
  500 + 2.5i on AVX-512 and AVX2, W1@16 500 + 1i on NEON; e.g. 5.35 → 5.36 ε), which is rounding.

## 4. Random charges (A18)

`random`: W1, random charges, the window's 40 cases (Re kD 100–500 × Im kD 3–10) and the ends' cases, OLD
and CAND: 58 cases per rule and class.

| class | rule | runs | outside | worst ℓ2 / ε | worst box / ε | worst all / ε |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| AVX-512 | OLD | 348 | 5 (NaN) | 0.0124 | 1.47 | 0.015 |
| AVX-512 | CAND | 348 | 5 (NaN) | 0.0124 | 1.47 | 0.0149 |
| AVX2 | OLD | 348 | 6 (NaN) | 0.0124 | 1.47 | 0.015 |
| AVX2 | CAND | 348 | 6 (NaN) | 0.0124 | 1.47 | 0.0149 |
| NEON | OLD | 348 | 6 (NaN) | 0.0298 | 1.48 | 0.0368 |
| NEON | CAND | 348 | 6 (NaN) | 0.0298 | 1.2 | 0.0368 |

On random charges the field does not cancel, and both terms over-solve by 30–100× in ε (A18; `DegreeRule::CH2_3D2`
stays the opt-out). The candidate adds nothing there: its S reads only k and the domain.

## 5. CH5.1b's runs repeated

`ch51b`: CH5.1b's `grid` (W1@16, W2 and W2x100 at 10⁵; Re kD 30, 100, 300, 500 × Im kD 1, 10, 30, 100, 300) and
CH5.1a's W1 grid (Re kD 10, 30, 100, 300, 500 × the same Im kD, both densities), the candidate, D1's six ε: 110
launches, 660 runs per class.

| class | tree | density | runs | outside | worst ℓ2 / ε | worst box / ε | worst all / ε | all > ε |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| AVX-512 | W1 | constant | 150 | 0 | 0.278 | 9.67 | 0.457 | 0 |
| AVX-512 | W1 | random | 150 | 0 | 0.00838 | 1.47 | 0.0149 | 0 |
| AVX-512 | W1@16 | constant | 120 | 0 | 0.162 | 19.8 | 0.195 | 0 |
| AVX-512 | W2 10⁵ | constant | 120 | 0 | 0.0967 | 6.94 | 0.0756 | 0 |
| AVX-512 | W2x100 10⁵ | constant | 120 | 0 | 0.112 | 5.66 | 0.156 | 0 |
| AVX2 | W1 | constant | 150 | 0 | 0.278 | 9.67 | 0.457 | 0 |
| AVX2 | W1 | random | 150 | 0 | 0.00838 | 1.47 | 0.0149 | 0 |
| AVX2 | W1@16 | constant | 120 | 0 | 0.162 | 19.8 | 0.195 | 0 |
| AVX2 | W2 10⁵ | constant | 120 | 0 | 0.0967 | 6.94 | 0.0756 | 0 |
| AVX2 | W2x100 10⁵ | constant | 120 | 0 | 0.112 | 5.66 | 0.156 | 0 |
| NEON | W1 | constant | 150 | 0 | 0.323 | 29.6 | **1.09** | 3 |
| NEON | W1 | random | 150 | 0 | 0.0242 | 1.2 | 0.0349 | 0 |
| NEON | W1@16 | constant | 120 | 0 | 0.206 | 19.8 | 0.197 | 0 |
| NEON | W2 10⁵ | constant | 120 | 0 | 0.108 | 6.94 | 0.0917 | 0 |
| NEON | W2x100 10⁵ | constant | 120 | 0 | 0.123 | 5.58 | 0.151 | 0 |

CH5.1b's acceptance (every run of the grid within target on three classes) holds under the candidate. CH5.1b's worst
under its own term was 0.733 ε and a 57.7 ε box (NEON W1 constant); here 0.323 ε and 29.6 ε.

## 6. CH5.2's weak cases and the form's added error

`weak`: CH5.2's 22 values of k (Re kD 30–500, Im kD 0.1–50, η ≤ 0.1) on W2 at §9.1's N and W3 at 10⁶, both
densities, the candidate with the form off and at ε_l in one launch (the same tree, reference and degrees):
528 runs per class with the form at ε_l and as many off (1,056 in all).

| class | tree | density | runs (each form) | outside | worst ℓ2 / ε | worst box / ε | worst all / ε |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| AVX-512 | W2 | constant | 132 | 0 | 0.565 | 61.6 | 0.607 |
| AVX-512 | W2 | random | 132 | 0 | 0.177 | 10.7 | 0.242 |
| AVX-512 | W3 10⁶ | constant | 132 | 0 | 0.141 | 6.86 | 0.169 |
| AVX-512 | W3 10⁶ | random | 132 | 0 | 0.167 | 6.84 | 0.165 |
| NEON | W2 | constant | 132 | 0 | 0.605 | 61.6 | 0.507 |
| NEON | W2 | random | 132 | 0 | 0.212 | 15.3 | 0.27 |
| NEON | W3 10⁶ | constant | 132 | 0 | 0.147 | 6.86 | 0.177 |
| NEON | W3 10⁶ | random | 132 | 0 | 0.169 | 7.01 | 0.174 |

The worst figures are CH5.2's own (0.565 ε x86, 0.605 ε NEON, the box 61.6 ε at W2 500 + 0.1i, 10⁻⁷): they sit at
Im kD 0.1–0.3, below the crossover. The form's added error (`form`; CH5.1c2's reading of `DIAGONAL_RATIO`: a run
counts if its ℓ2 with the form is above 1.1× the form off and the added error above 0.1 ε):

| class | tree | runs | above both | worst added / ε | worst ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| AVX-512 | W2 | 264 | 0 | 0.0057 | 1.43 |
| AVX-512 | W3 10⁶ | 264 | 0 | 0.0033 | 1.1 |
| NEON | W2 | 264 | 0 | 0.004 | 1.08 |
| NEON | W3 10⁶ | 264 | 0 | 0.0002 | 1.03 |

(The 1.43 ratio is at an ℓ2 of about 0.01 ε.) With CH5.4b1's window (AVX-512 and NEON, ≤ 0.004 ε) and §2 (AVX2,
≤ 0.004 ε with the candidate's degrees), the form at ε_l adds at most 0.006 ε on every class and stage, above
1.1× and 0.1 ε in no run: A19 is closed. The *Done when*'s other A19 item, CH5.4a §8's margin at 10⁻³ (NEON W1,
Re kD 500: f = 1000 missing where f = 300 passed), was the form at ε (1.0–1.4 ε added under f = 1000) and went
with the form at ε_l (CH5.4b1 §3); not run again.

## 7. Over all targets (B19, reported, not gated)

Over every stage, the candidate is above ε over all targets in 3 NEON runs (five distinct cases with CH5.4b1 §7's 300 + 8i and
+ 9i, the same rule; added at CHA.9) and none on AVX-512 or AVX2:

| class | stage | tree | k | ε | ℓ2 / ε, samples | box / ε | all / ε |
| --- | --- | --- | --- | --- | ---: | ---: | ---: |
| NEON | ch51b | W1 | 300 + 10i | 10⁻³ | 0.283 | 20.9 | 1.09 |
| NEON | ch51b | W1 | 300 + 30i | 10⁻³ | 0.275 | 20.8 | 1.07 |
| NEON | ch51b | W1 | 500 + 100i | 10⁻⁴ | 0.323 | 29.6 | 1.01 |

The first is CH5.4b1 §7's (the degrees, not the form: the same with the form off). For comparison the old default
ran on CH5.1a's W1 grid on NEON (50 launches, both densities, D1's six ε; run for this table after the chain). It
reproduces CH5.1b's figures to the digit (worst 0.733 ε, box 57.7 ε, W1 constant 500 + 30i at 10⁻⁵), and over all
targets it is above ε in 10 of 150 constant-density runs:

| rule | runs | outside | worst ℓ2 / ε | worst box / ε | worst all / ε | all > ε |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| OLD (`CH5_1B_COMPLEX`, the form at ε) | 150 | 0 | 0.733 | 57.7 | 1.80 | 10 |
| CAND (the new default) | 150 | 0 | 0.323 | 29.6 | 1.09 | 3 |

At 300 + 10i and 300 + 30i (10⁻³) the two rules read the same to the digits shown: the candidate's S there is 150
against the ramp's 100 (|k|D/2 = 150 caps e^{Im kD}), one degree more on level 2 at 300 + 10i and the rest equal, and
the deep levels that carry the all-target error take the same degrees. The candidate's other above-ε runs are
a subset of the old default's cases. The random charges are far within over all targets under both (≤ 0.035 ε).

## 8. Cost (B26)

`time`: W1 at §9.1's N, random charges, 100 + 5i, 300 + 5i, 500 + {5, 10, 30, 100}i, 30 + 300i × ε ∈ {10⁻³,
10⁻⁵, 10⁻⁸}; OLD and CAND, one setting per launch, in the order A B B A (OLD, CAND, CAND, OLD); build plus one
evaluation, the mean of each rule's two launches. NEON with the quiet gate (others ≤ 3 %); Kathleen one node per
class, exclusive.

| class | ε | cases | CAND / OLD: geometric mean | smallest | largest | build | evaluate |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| AVX-512 | 10⁻³ | 7 | 1.004 | 0.882 | 1.084 | 0.961 | 1.058 |
| AVX-512 | 10⁻⁵ | 7 | 1.097 | 1.000 | 1.160 | 0.975 | 1.163 |
| AVX-512 | 10⁻⁸ | 7 | 1.050 | 0.990 | 1.108 | 0.980 | 1.075 |
| AVX2 | 10⁻³ | 7 | 1.098 | 1.002 | 1.600 | 1.107 | 1.089 |
| AVX2 | 10⁻⁵ | 7 | 1.059 | 0.978 | 1.118 | 0.988 | 1.092 |
| AVX2 | 10⁻⁸ | 7 | 1.085 | 1.026 | 1.208 | 0.995 | 1.133 |
| NEON | 10⁻³ | 7 | 1.015 | 1.000 | 1.041 | 1.002 | 1.050 |
| NEON | 10⁻⁵ | 7 | 1.046 | 1.000 | 1.086 | 0.999 | 1.112 |
| NEON | 10⁻⁸ | 7 | 1.031 | 0.971 | 1.112 | 0.992 | 1.056 |

AVX-512: Kathleen 689411 (node-c11a-025); AVX2: 689431 (node-c11a-115). 30 + 300i takes 0.01–0.03 s under both
rules, at the harness's two-digit resolution, so its ratios (1.000–1.600) are rounding: AVX2's 1.600 at 10⁻³ is
0.02 s against 0.01 s in build and evaluation alike. Without it, the geometric means per ε are 1.005–1.114
(AVX-512), 1.031–1.078 (AVX2) and 1.017–1.054 (NEON). Per case the largest are 500 + 30i at 10⁻⁵ (1.160× on AVX-512,
1.086× NEON), 300 + 5i at 10⁻⁸ (1.208× AVX2) and 500 + 10i at 10⁻⁸ (1.112× NEON); the smallest (0.882×, AVX-512 100 + 5i
at 10⁻³) is a 0.25 s case. The cost is in the evaluation, from the higher degrees on the damped levels beyond the
crossover (Im kD 5–100 here); the build does not move beyond the noise.

**Below the crossover** (added after the self-review: there only the form's tolerance changes, which the cases above
do not isolate): 100 + 2.5i and 500 + 2.5i × the same three ε, A B B A, Kathleen 689445 (node-c11a-115) and locust
with the quiet gate:

| class | 100 + 2.5i: 10⁻³, 10⁻⁵, 10⁻⁸ | 500 + 2.5i: 10⁻³, 10⁻⁵, 10⁻⁸ |
| --- | --- | --- |
| AVX-512 | 1.042, 1.029, 0.981 | 0.996, 0.997, 1.049 |
| AVX2 | 1.055, 0.976, 1.024 | 0.997, 0.998, 1.053 |
| NEON | 1.000, 1.000, 1.000 | 1.008, 1.002, 1.043 |

Within 0.98–1.06×, mostly the noise of sub-second cases; the one consistent rise is 500 + 2.5i at 10⁻⁸ (1.04–1.05×
on every class, in the build and the evaluation alike), where the form at ε_l takes fewer classes than at ε.

## 9. The verified range

Under the new default, within target on AVX-512, AVX2 and NEON (CH5.2's weak cases on AVX-512 and NEON, §10):
- W1 at §9.1's N and W1@16, the constant density and random charges: Re kD 100–500 × Im kD 1–10 (CH5.4b1's window
  and the ends' low end) and Re kD 30–500 × Im kD 500 and 1,000, except W1 at 30 + 1000i.
- CH5.1b's grid and CH5.1a's W1 grid: Re kD 10–500 × Im kD 1–300.
- CH5.2's weak cases: Re kD 30–500 × Im kD 0.1–50 on W2 at §9.1's N and W3 at 10⁶.
- D1's six ε throughout.

**The NaN case.** W1 at 30 + 1000i (7,162 points): levels 0–1 pruned, the leaves on level 2 or 3 (by class and ε),
and level 2 (k a = 6.49) on the diagonal form: NaN at every ε, under OLD and CAND alike; with `--diagonal off`
2·10⁻¹³. The H5 gate (G1) found the NaN on W1@16 with pruning off and judged it unreachable under the defaults;
the leaf level stops the pruning here. It is not this task's change; CH5.5's roadmap line takes the case
(CH5.5 guards the form on strongly damped levels), and the range above leaves it out until CH5.5.

## 10. The calibrations a changed default re-opens

- **D8's waves and the raise** (read p_l and ε_l): unchanged in form; the errors under the new default's choices
  are §3–§6's, within target. Still binds as written.
- **The diagonal form's time rule and the waves' cost model (Auto):** not refitted; they now read ε_l for the form's
  classes, so on damped levels fewer classes pass and Auto picks the form less often (the unit test
  `the_time_rule_at_the_levels_tolerance`: 40 + 12i, level 3 has one class at ε and none at ε_l, and keeps its
  waves). The cost of that alone is §8's below-crossover table (0.98–1.06×). Still binds.
- **CH5.1c2's `DIAGONAL_RATIO` reading and S6's damping factor:** measured with the form at ε. With the form at
  ε_l the added error falls to ≤ 0.006 ε (§6, CH5.4b1 §6), well inside the reading; the factor is unchanged.
  Still binds; nothing to refit.
- **CH5.2's weak-damping verification:** repeated in §6 on its own trees, AVX-512 and NEON; AVX2 not run (the plan's
  choice; CH5.2's AVX2 runs were within target and below the crossover the only change is the form's tolerance).
- **CH5.3's FMM3D comparison:** our errors there under the new default are §5's (CH5.1a's W1 grid, within ε);
  FMM3D's side is unchanged. Our times there were not re-measured; by §8 they grow by 1.00–1.10× in geometric mean
  (per case up to 1.21×) where Im kD > 3.65, so CH5.3's 0.17–0.40× over FMM3D default (Kathleen, geometric means
  per Re kD) is estimated at 0.17–0.44× (an estimate: CH5.3 ran 4 × 10 ranks and other densities). The conclusion
  (ours well below FMM3D's time) stands; no rerun needed.
- **f32 (D3's floor):** read on ε_l under `Level`: a damped level with ε_l < 10⁻⁴ takes no form in f32 (the unit
  test `the_form_in_f32_at_the_levels_tolerance`).

## 11. What changes and what does not

- Changes: `DegreeRule::CALIBRATED`'s complex term (`CH5_4B_COMPLEX`), `HelmholtzFmmBuilder`'s default
  `diagonal_tolerance` (`Level`). Complex k's outputs change wherever a damped level's form has classes (any
  Im k > 0) and, beyond Im kD ≈ 3.65, in the degrees and waves.
- Unchanged: real k and Yukawa bit for bit (ε_l = ε at Im k = 0, and Yukawa takes no form); the operator's own
  `DiagonalTolerance` default stays `Fmm` (the builder sets `Level`); no Laplace path.
- Kept, named: `DegreeRule::CH5_1B`, `DiagonalTolerance::Fmm`, the harness's `--rule ch5-1b` and `--diagonal fmm`.
- What the old default needs by name: `helmholtz_boxes` names both parts (`--rule ch5-1b --diagonal fmm`);
  `helmholtz_accuracy` names the rule (`--rule ch5-1b`) but not the form's tolerance (it runs the builder's,
  `Level`); `helmholtz_fmm3d` names neither (its `--rule` takes `calibrated` and `ch4-3c3`). The runs scripts of
  CH5.1a, CH5.1b, CH5.1c2, CH5.2 and CH5.3 that ran the defaults run the new default on a binary built after this
  change, so their reports repeat only on the binary of their time (each report names its commit). No task needs
  the old default through those two harnesses; one that does adds the option.

## 12. Questions for sign-off

Signed off 2026-12-08 (the user: "Q1-3 as recommended"); the proposal is amended (§3.5, §3.6, §5.6, Appendix A).

1. **The default.** Complex k's default becomes `CH5_4B_COMPLEX` with `DiagonalTolerance::Level` (this branch).
   Recommended: yes. Alternative: keep `CH5_1B_COMPLEX` with the form at ε (the old default; its ends miss the box at
   Im kD 1,000, §3, and the window at 500 + 6i–7i, the H5 gate).
2. **The proposal's amendments** (inline "(amended at CH5.4b2)" and an Appendix A line): §3.5's complex-k paragraph
   (the term's S with the field's norm; the verified range of §9), §3.6's rule (on complex k a class is tested at
   θ ε_l), §5.6 (the degrees' term, the window's misses mended, the NaN case left to CH5.5). Recommended: yes.
3. **The verified range** as §9 states it, with W1 at 30 + 1000i left to CH5.5. CH5.4's *Done when* asks this case
   within ε; under the new default (as under the old) it returns NaN silently, with exit 0, until CH5.5 refuses or
   reroutes such levels. Recommended: yes, CH5.5 next on the list (item 18) before H5.G.
