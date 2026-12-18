# Helmholtz CH5.1c2: the damping factor in the FMM, and the sign-off

Task plan: `docs/helmholtz/tasks/CH5.1c2.md`. Branch `tbetcke/h-ch5-1c2`. Proposal §10 CH5.1; §3.6 ("The
bound", "Complex k", amended at CH5.1c1), §5.6, §3.5, §9.1.

Runs: `tools/helmholtz/tasks/ch5-1c2-runs.sh`, stages `smoke`, `w1`, `grid`, `real`, `also`, `times`. Tables:
`tools/helmholtz/tasks/ch5-1c2-tables.py`, modes `summary`, `classes`, `cases`, `ratios`, `misses`, `real`,
`also`, `times`. Raw outputs: `~/projects/fmm-archive/kathleen/runs/ch5-1c2/` (`avx512`, `avx2`) and
`~/projects/fmm-archive/locust/runs/ch5-1c2/neon/` (with `diag/`, the two M2L studies of §4, and
`first-times/`, the discarded first times stage of §6).

The diagonal form's rule takes an offset class of a level to the form where

E = C_T u |k||t| max_j (2j + 1)|h_j(k|t|)| e^{Im(k)(β_t |t| + β_a 2a)} + C₀ u ≤ θ ε,

S6's damping factor at (β_t, β_a) = (1, 1), CH5.1c1's factor of the radii at (0, 1), and an intermediate
factor (0.5, 1) added after the smoke run (the plan's correction). CH5.1c1 fitted (0, 1) per pair in the
input-relative measure (pair evidence); this report is the FMM's evidence on three machine classes.

## 0. Summary

1. **Neither the radii's factor nor the intermediate one meets the acceptance; S6's factor stays the
   default.** Both take W1 500 + 10i at 10⁻⁵ (constant density) outside ε on every class: ∇φ 1.58 ε (AVX-512, AVX2) and 1.60 ε (NEON)
   against 0.10 ε for the form off and for S6's factor. The cause is the two classes of level 5 (k a 13.5,
   p 28) that S6's factor leaves on RCR (34 of 34 against 32). The radii's factor also takes W1@16 500 +
   300i at 10⁻⁸ to a worst box of 317 ε on AVX-512 and AVX2 (55 ε off, the
   27 + 25 classes of levels 4 and 5 that S6's factor does not take) (§3). S6's factor is within ε and the
   100 ε box in every run on every class.
2. **What the radii's factor would have gained.** 1.37–1.52× S6's classes over the trees, more at the
   tighter ε (1.16–1.18× at 10⁻³, 1.77–1.82× at 10⁻⁸) (§5); on the four cases where the classes differ most, the
   FMM's build and evaluation took 0.63–0.99× S6's time (§6). The input-relative pair fit (CH5.1c1)
   over-admits in the FMM's output-relative measure; it does not carry over (the plan's named risk).
3. **The strict 1.1 ratio against the form off is missed by the current default too.** S6's factor exceeds
   1.1× the form off in 187 runs over the three classes (up to 6.32×), its added error at most
   0.088 ε, every run within ε and the box. Two sources (§4): (a) the form off is not RCR where D8's
   waves run: with the form on, Auto may put a level on RCR that the form off gives to the waves, and RCR
   is less accurate than the waves there (W2 500 + 100i at 10⁻⁸: 5.8–6.2× with no class taken; the whole
   difference is level 5's M2L); (b) S6's own classes where RCR's error lies far below ε (W1 500 + 3i at
   10⁻⁵: level 5's classes carry the 5× in φ, 0.005 ε). The rule targets θ ε, not 1.1× of an error 10³×
   below it. Real k misses it too, mildly (item 4): CH4.3b2c's strict reading for real k rested on 21
   cases on W1 and W3, without W1@16, W2 or the constant density (question 2).
4. **Real k (the undamped excess, C_T and C₀ kept):** every run within ε and the box; the form's ratio
   against the form off 0.94–1.31×: 9 runs above 1.1× (one per tree and class; φ at kD = 30, 10⁻⁵, the
   constant density, 1.21–1.31× at 0.02 ε, ∇φ unchanged; and W1 500 at 10⁻⁶, 1.111×), far milder than the
   damped runs' 6.32× but outside the strict reading; no sign in the FMM's measure that the farthest
   corners' per-pair excess (CH5.1c1 §3) needs C_T or C₀ raised (§7).
5. **CH5.1c's second Also is the waves, not the degrees** (§8). At ε/1000 every level's degree tightens, but
   with the form off levels 4–6 run on the waves at the precision of ε (∇φ 2.0–2.4 ε under the factors,
   3.2–3.4 ε off), and at ε/100 the level choice differs. Under the library's own degrees the case is at
   0.025 ε. It is a property of the study's setting (`--complex tightened --yukawa c,0`), not of a default.

Nothing in this PR changes a default: the factor is an option (`DampingFactor`, `with_diagonal_damping`,
`HelmholtzFmmBuilder::diagonal_damping`; f32 always S6's), `DEFAULT_DIAGONAL_DAMPING` is S6's. So no
calibration is re-opened (§9).

## 1. Setup

Accuracy and classes share launches; the times have a launch per setting (§6). Every launch is
`helmholtz_boxes` on one rank with every core, complex charges, gradients, the library's defaults (`--m2l
defaults`: CH5.1b's complex-k degrees `CH5_1B_COMPLEX`, pruning on, Auto with D8's waves and the diagonal
form's time rule, which applies only where k a ≥ 2.8), D1's six ε (10⁻³ to 10⁻⁸), both densities, and
`--diagonal off,s6,0.5:1,radii`: each ε runs under the form off and under the form's default rule with each
factor in turn. References are cached per case.

Within target (§9.1, D1): the relative ℓ2 of φ and ∇φ at the samples ≤ ε, and the worst box of the deepest
level ≤ 100 ε. ℓ2 / ε below is the larger of φ's and ∇φ's, box / ε the larger of the two worst boxes. The
ratio is a run's ℓ2 over the form off's in the same launch and ε, the larger of φ's and ∇φ's, read strictly
(`DIAGONAL_RATIO`, 1.1, as CH4.3b2c read it); "added" is the run's ℓ2 less the form off's, over ε. Classes
are each run's diagonal classes summed over its levels.

Trees and grids:
- W1 (§9.1's N from Re kD): Re kD ∈ {10, 30, 100, 300, 500} × Im kD ∈ {1, 3, 10, 30, 100, 300} (stage `w1`).
- W1@16 (W1's sphere at 10⁵ points, 16 per leaf) and W2 (W2's sphere at 10⁵, cap 10×): Re kD ∈ {30, 100,
  300, 500} × Im kD ∈ {1, 10, 30, 100, 300} (stage `grid`).
- Real k: W1 at kD ∈ {10, …, 500}, W1@16 and W2 at {30, …, 500}, `--diagonal off,default` (stage `real`).

Machines (classes of record, constraint 9; the time rule reads `Isa`):
- **AVX-512:** Kathleen `singlenode`, 1 × 40 (Xeon Gold 6248), native.
- **AVX2:** the same nodes with `--p2p avx2`.
- **NEON:** locust, 1 × 72 Grace cores.

Kathleen jobs 688137 (build, smoke), 688138 (AVX-512: `w1`, `also`), 688139 (AVX2: `w1`, `also`), 688140
(AVX-512: `grid`, `real`), 688141 (AVX2: `grid`, `real`) and 688173 (AVX-512: `times`), on node-c11a-090
and node-c11b-041 (the slow c11b-004 and -013 excluded). locust: `w1 grid real also` detached from
2026-12-05 14:24, `times` at 18:27 (load 1.4, GPU idle; the script records `uptime` only, no quiet gate:
the locust times ran ungated on a shared node). Every launch exited 0.

## 2. The errors per class, tree and factor

| class | tree | form | runs | outside target | worst ℓ2 / ε | worst box / ε | above 1.1× off | largest ratio | largest added / ε | classes |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| AVX-512 | W1 | off | 360 | 0 | 0.314 | 28.8 | – | – | – | 0 |
| AVX-512 | W1 | s6 | 360 | 0 | 0.319 | 28.8 | 24 | 6.321 | 0.088 | 15,888 |
| AVX-512 | W1 | 0.5:1 | 360 | 1 | 1.58 | 28.8 | 35 | 45.378 | 1.5 | 19,702 |
| AVX-512 | W1 | radii | 360 | 1 | 1.58 | 28.8 | 71 | 45.378 | 1.5 | 21,892 |
| AVX-512 | W1@16 | off | 240 | 0 | 0.206 | 55 | – | – | – | 0 |
| AVX-512 | W1@16 | s6 | 240 | 0 | 0.171 | 55 | 11 | 2.337 | 0.033 | 10,830 |
| AVX-512 | W1@16 | 0.5:1 | 240 | 0 | 0.864 | 55 | 15 | 29.695 | 0.83 | 13,672 |
| AVX-512 | W1@16 | radii | 240 | 1 | 0.864 | 317 | 43 | 29.695 | 0.83 | 15,498 |
| AVX-512 | W2 | off | 240 | 0 | 0.0967 | 5.45 | – | – | – | 0 |
| AVX-512 | W2 | s6 | 240 | 0 | 0.0967 | 6.96 | 28 | 6.170 | 0.012 | 12,346 |
| AVX-512 | W2 | 0.5:1 | 240 | 0 | 0.0967 | 9 | 46 | 22.240 | 0.044 | 16,394 |
| AVX-512 | W2 | radii | 240 | 0 | 0.0967 | 9 | 64 | 22.240 | 0.044 | 18,768 |
| AVX2 | W1 | off | 360 | 0 | 0.314 | 28.8 | – | – | – | 0 |
| AVX2 | W1 | s6 | 360 | 0 | 0.319 | 28.8 | 24 | 6.321 | 0.088 | 15,888 |
| AVX2 | W1 | 0.5:1 | 360 | 1 | 1.58 | 28.8 | 35 | 45.378 | 1.5 | 19,756 |
| AVX2 | W1 | radii | 360 | 1 | 1.58 | 28.8 | 71 | 45.378 | 1.5 | 21,960 |
| AVX2 | W1@16 | off | 240 | 0 | 0.206 | 55 | – | – | – | 0 |
| AVX2 | W1@16 | s6 | 240 | 0 | 0.171 | 55 | 11 | 2.337 | 0.033 | 10,948 |
| AVX2 | W1@16 | 0.5:1 | 240 | 0 | 0.864 | 55 | 15 | 29.695 | 0.83 | 13,808 |
| AVX2 | W1@16 | radii | 240 | 1 | 0.864 | 317 | 43 | 29.695 | 0.83 | 15,634 |
| AVX2 | W2 | off | 240 | 0 | 0.0967 | 5.45 | – | – | – | 0 |
| AVX2 | W2 | s6 | 240 | 0 | 0.0967 | 6.96 | 28 | 6.170 | 0.012 | 12,464 |
| AVX2 | W2 | 0.5:1 | 240 | 0 | 0.0967 | 9 | 46 | 22.240 | 0.044 | 16,594 |
| AVX2 | W2 | radii | 240 | 0 | 0.0967 | 9 | 64 | 22.240 | 0.044 | 18,972 |
| NEON | W1 | off | 360 | 0 | 0.733 | 57.6 | – | – | – | 0 |
| NEON | W1 | s6 | 360 | 0 | 0.733 | 57.7 | 28 | 5.961 | 0.048 | 15,778 |
| NEON | W1 | 0.5:1 | 360 | 1 | 1.6 | 57.7 | 36 | 15.461 | 1.2 | 19,578 |
| NEON | W1 | radii | 360 | 1 | 1.6 | 57.7 | 47 | 36.803 | 1.2 | 21,646 |
| NEON | W1@16 | off | 240 | 0 | 0.206 | 55 | – | – | – | 0 |
| NEON | W1@16 | s6 | 240 | 0 | 0.206 | 55 | 9 | 2.349 | 0.029 | 9,926 |
| NEON | W1@16 | 0.5:1 | 240 | 0 | 0.865 | 55 | 12 | 29.695 | 0.83 | 12,528 |
| NEON | W1@16 | radii | 240 | 0 | 0.865 | 55 | 22 | 29.695 | 0.83 | 14,084 |
| NEON | W2 | off | 240 | 0 | 0.108 | 5.36 | – | – | – | 0 |
| NEON | W2 | s6 | 240 | 0 | 0.108 | 6.96 | 24 | 5.840 | 0.012 | 11,834 |
| NEON | W2 | 0.5:1 | 240 | 0 | 0.108 | 9.02 | 32 | 23.505 | 0.05 | 14,900 |
| NEON | W2 | radii | 240 | 0 | 0.108 | 9.02 | 48 | 23.505 | 0.05 | 17,168 |

"outside target" counts runs outside ε or the 100 ε box; "above 1.1× off" the runs whose ratio exceeds 1.1.
The form off's rows are the reference of the ratios.

## 3. The runs outside target

| class | tree | density | Re kD | Im kD | ε | form | ℓ2 φ, ∇φ / ε | box φ, ∇φ / ε |
| --- | --- | --- | ---: | ---: | --- | --- | --- | --- |
| AVX-512 | W1 | constant | 500 | 10 | 1e-5 | 0.5:1 | 0.0054, 1.58 | 0.04, 9.53 |
| AVX-512 | W1 | constant | 500 | 10 | 1e-5 | radii | 0.0054, 1.58 | 0.04, 9.53 |
| AVX-512 | W1@16 | constant | 500 | 300 | 1e-8 | radii | 0.000354, 0.0881 | 1.31, 317 |
| AVX2 | W1 | constant | 500 | 10 | 1e-5 | 0.5:1 | 0.0054, 1.58 | 0.04, 9.53 |
| AVX2 | W1 | constant | 500 | 10 | 1e-5 | radii | 0.0054, 1.58 | 0.04, 9.53 |
| AVX2 | W1@16 | constant | 500 | 300 | 1e-8 | radii | 0.000354, 0.0881 | 1.31, 317 |
| NEON | W1 | constant | 500 | 10 | 1e-5 | 0.5:1 | 0.00531, 1.6 | 0.04, 26.2 |
| NEON | W1 | constant | 500 | 10 | 1e-5 | radii | 0.00531, 1.6 | 0.04, 26.2 |

Every miss is a run of the radii's or the intermediate factor; none of S6's factor or the form off. The W1
miss (on every class) is level 5 at k a 13.5 (p 28): S6's factor takes 32 of its 34 classes, the other two
take all 34, and the two extra classes take ∇φ from 0.10 ε to 1.58–1.6 ε (6,597 of 18,829 boxes above ε,
against 529). Under S6's factor those two classes fail only by the distance's part of the factor,
e^{Im(k)|t|} ≤ e^{1.6} ≈ 5 on level 5 at Im kD = 10; without it the bound admits them, and they add 1.48 ε
to the constant density's gradient against θ ε = 0.5 ε: the radii's factor under-predicts the FMM's error
there at least 3×. The W1@16 box (AVX-512 and AVX2; NEON within target) is the 27 + 25 classes on levels 4
and 5 at 10⁻⁸ that S6's factor does not take (it takes none on any level; the intermediate factor 9 + 0,
within target).

## 4. The 1.1 ratio

Runs above 1.1× the form off, by factor (all three classes):

| class | factor | runs above 1.1× | largest ratio | largest added / ε |
| --- | --- | ---: | ---: | ---: |
| AVX-512 | s6 | 63 | 6.321 | 0.088 |
| AVX-512 | 0.5:1 | 96 | 45.378 | 1.5 |
| AVX-512 | radii | 178 | 45.378 | 1.5 |
| AVX2 | s6 | 63 | 6.321 | 0.088 |
| AVX2 | 0.5:1 | 96 | 45.378 | 1.5 |
| AVX2 | radii | 178 | 45.378 | 1.5 |
| NEON | s6 | 61 | 5.961 | 0.048 |
| NEON | 0.5:1 | 80 | 29.695 | 1.2 |
| NEON | radii | 117 | 36.803 | 1.2 |

S6's factor is today's default, so its rows are what `main` does. Its largest:

| class | tree | density | Re kD | Im kD | ε | form | ℓ2 φ, ∇φ / ε | off | ratio | added / ε | classes by level |
| --- | --- | --- | ---: | ---: | --- | --- | --- | --- | ---: | ---: | --- |
| AVX-512 | W1 | constant | 500 | 3 | 1e-5 | s6 | 0.00481, 0.119 | 0.000761, 0.0314 | 6.321 | 0.088 | 0 0 34 34 34 34 0 |
| AVX2 | W1 | constant | 500 | 3 | 1e-5 | s6 | 0.00481, 0.119 | 0.000761, 0.0314 | 6.321 | 0.088 | 0 0 34 34 34 34 0 |
| AVX-512 | W2 | constant | 500 | 100 | 1e-8 | s6 | 0.000348, 0.0146 | 5.64e-05, 0.00238 | 6.170 | 0.012 | 0 0 0 0 0 0 0 |
| AVX2 | W2 | constant | 500 | 100 | 1e-8 | s6 | 0.000348, 0.0146 | 5.64e-05, 0.00238 | 6.170 | 0.012 | 0 0 0 0 0 0 0 |
| NEON | W1 | constant | 300 | 3 | 1e-4 | s6 | 0.00608, 0.105 | 0.00102, 0.0645 | 5.961 | 0.04 | 0 0 34 34 34 34 34 |
| NEON | W2 | constant | 500 | 100 | 1e-8 | s6 | 0.000353, 0.0146 | 7.1e-05, 0.0025 | 5.840 | 0.012 | 0 0 0 0 0 0 0 |
| AVX-512 | W2 | random | 500 | 30 | 1e-8 | s6 | 0.000402, 0.00211 | 0.000315, 0.000389 | 5.424 | 0.0017 | 0 0 0 27 27 16 0 |
| AVX2 | W2 | random | 500 | 30 | 1e-8 | s6 | 0.000402, 0.00211 | 0.000315, 0.000389 | 5.424 | 0.0017 | 0 0 0 27 27 16 0 |
| NEON | W2 | random | 500 | 30 | 1e-8 | s6 | 0.000404, 0.00211 | 0.000342, 0.000403 | 5.236 | 0.0017 | 0 0 0 27 0 16 0 |
| AVX-512 | W2 | random | 500 | 100 | 1e-8 | s6 | 0.000587, 0.00245 | 0.000192, 0.000469 | 5.224 | 0.002 | 0 0 0 0 0 0 0 |
| AVX2 | W2 | random | 500 | 100 | 1e-8 | s6 | 0.000587, 0.00245 | 0.000192, 0.000469 | 5.224 | 0.002 | 0 0 0 0 0 0 0 |
| NEON | W2 | random | 500 | 100 | 1e-8 | s6 | 0.000589, 0.00245 | 0.000197, 0.000469 | 5.224 | 0.002 | 0 0 0 0 0 0 0 |

Two M2L studies on locust (`--study m2l`, NEON; outputs `neon/diag/w2-500-100-1e-8-{off,s6}.md` and
`neon/diag/w1-500-3-1e-5-{off,s6}.md` in the locust archive) separate the sources:

- **W2 500 + 100i, 10⁻⁸, constant (5.84× on NEON, 6.17× on AVX-512; no class taken by S6's factor).**
  With the form off, levels 4, 5 and 6 run D8's waves. With the form on, Auto keeps 4 and 6 on the waves
  and puts level 5 on RCR, where the form has no class. Level 5 on RCR, in the form off's run, gives
  exactly the form-on run's errors (3.53·10⁻¹², 1.46·10⁻¹⁰): RCR at p 35 is 6× less accurate than the
  waves there, both far inside ε (0.015 ε). The ratio compares RCR with the waves, not the form with RCR.
  The roadmap's "RCR's (the form off)" holds only where the form off runs RCR.
- **W1 500 + 3i, 10⁻⁵, constant (4.99× NEON, 6.32× AVX-512; the attribution measured on NEON only, where
  AVX-512's ∇φ is 3.8× the form off's against NEON's 1.44×).** Levels 2–5 take all 34 classes under S6's
  factor. Putting level 5 back on RCR gives the form off's errors (9.71·10⁻⁹, 1.10·10⁻⁶); levels 2–4
  contribute nothing. Level 5's classes carry 5× in φ (0.005 ε) and 1.44× in ∇φ (0.16 ε against 0.11 ε):
  within θ ε, as the rule intends, but not within 1.1× of an error far below ε.

So the strict ratio is not met by S6's factor for complex k, and cannot be met by any factor that admits
more classes. Nor is it met strictly for real k on this task's trees (§7: 9 runs, up to 1.31× at 0.02 ε);
CH4.3b2c's "within 1.1× everywhere" (its §3) came from 21 cases on W1 and W3, without W1@16, W2 or the
constant density. Every run of S6's factor is within ε and the box; its added error is at most 0.088 ε.

## 5. The classes

| class | tree or ε | S6 | 0.5:1 | radii | radii ÷ S6 |
| --- | --- | ---: | ---: | ---: | ---: |
| AVX-512 | W1 | 15,888 | 19,702 | 21,892 | 1.38 |
| AVX-512 | W1@16 | 10,830 | 13,672 | 15,498 | 1.43 |
| AVX-512 | W2 | 12,346 | 16,394 | 18,768 | 1.52 |
| AVX-512 | 1e-3 | 10,980 | 12,638 | 12,784 | 1.16 |
| AVX-512 | 1e-4 | 9,996 | 12,836 | 13,300 | 1.33 |
| AVX-512 | 1e-5 | 5,756 | 7,782 | 8,984 | 1.56 |
| AVX-512 | 1e-6 | 4,550 | 6,428 | 7,536 | 1.66 |
| AVX-512 | 1e-7 | 4,324 | 5,446 | 7,270 | 1.68 |
| AVX-512 | 1e-8 | 3,458 | 4,638 | 6,284 | 1.82 |
| AVX2 | W1 | 15,888 | 19,756 | 21,960 | 1.38 |
| AVX2 | W1@16 | 10,948 | 13,808 | 15,634 | 1.43 |
| AVX2 | W2 | 12,464 | 16,594 | 18,972 | 1.52 |
| AVX2 | 1e-3 | 11,216 | 13,028 | 13,192 | 1.18 |
| AVX2 | 1e-4 | 9,996 | 12,836 | 13,300 | 1.33 |
| AVX2 | 1e-5 | 5,756 | 7,782 | 8,984 | 1.56 |
| AVX2 | 1e-6 | 4,550 | 6,428 | 7,536 | 1.66 |
| AVX2 | 1e-7 | 4,324 | 5,446 | 7,270 | 1.68 |
| AVX2 | 1e-8 | 3,458 | 4,638 | 6,284 | 1.82 |
| NEON | W1 | 15,778 | 19,578 | 21,646 | 1.37 |
| NEON | W1@16 | 9,926 | 12,528 | 14,084 | 1.42 |
| NEON | W2 | 11,834 | 14,900 | 17,168 | 1.45 |
| NEON | 1e-3 | 11,874 | 13,600 | 13,736 | 1.16 |
| NEON | 1e-4 | 10,066 | 13,098 | 13,682 | 1.36 |
| NEON | 1e-5 | 5,136 | 6,542 | 7,868 | 1.53 |
| NEON | 1e-6 | 4,172 | 5,340 | 6,548 | 1.57 |
| NEON | 1e-7 | 3,468 | 4,732 | 6,068 | 1.75 |
| NEON | 1e-8 | 2,822 | 3,694 | 4,996 | 1.77 |

Per (class, tree) the classes summed over the grid's runs (both densities, D1's six ε); per ε over every
tree.

## 6. The times the radii's factor gains

One setting per launch, S6, radii, radii, S6, the random density, the defaults otherwise; each time is the
mean of the two launches of a setting. Cases: the four with the most classes gained at one ε by the `w1` and
`grid` stages (0–54 under S6's factor against 58–96 under the radii's). The plan said 10⁻⁶ and 10⁻⁸; a
first times stage there (W1 500 + 300i and 500 + 100i at 10⁻⁶, 300 + 300i at 10⁻⁸, W1@16 500 + 300i at
10⁻⁶) took the same classes under both factors or none (the time rule picks RCR or the waves there), its
launches 2–8 s, and was discarded (`first-times/`).

| class | tree | k D | ε | classes S6, radii | build S6, radii s | evaluate S6, radii s | build ÷ | evaluate ÷ | sum ÷ |
| --- | --- | --- | --- | --- | --- | --- | ---: | ---: | ---: |
| AVX-512 | W1 | 300 + 30i | 1e-7 | 54, 90 | 0.99, 1.17 | 2.86, 2.42 | 1.171 | 0.848 | 0.931 |
| AVX-512 | W1 | 500 + 100i | 1e-5 | 27, 96 | 2.21, 2.42 | 6.83, 4.97 | 1.093 | 0.728 | 0.817 |
| AVX-512 | W1 | 500 + 100i | 1e-7 | 0, 85 | 2.10, 2.51 | 7.88, 6.51 | 1.195 | 0.827 | 0.904 |
| AVX-512 | W2 | 500 + 100i | 1e-5 | 27, 96 | 0.50, 0.71 | 2.38, 1.11 | 1.420 | 0.465 | 0.631 |
| NEON | W1 | 300 + 30i | 1e-7 | 0, 90 | 0.77, 0.85 | 0.92, 0.82 | 1.118 | 0.891 | 0.994 |
| NEON | W1 | 500 + 100i | 1e-5 | 0, 96 | 2.69, 2.75 | 2.08, 1.75 | 1.026 | 0.842 | 0.945 |
| NEON | W1 | 500 + 100i | 1e-7 | 0, 58 | 2.67, 2.75 | 2.36, 2.21 | 1.034 | 0.936 | 0.988 |
| NEON | W2 | 500 + 100i | 1e-5 | 27, 96 | 0.28, 0.33 | 0.52, 0.28 | 1.182 | 0.538 | 0.761 |

The evaluation gains 0.47–0.94×, the build loses 1.03–1.42× (more classes to tabulate); the sum 0.63–0.99×.
These are the cases picked for the largest difference, so the gains elsewhere are smaller. The radii's
factor is not proposed (§3), so these times decide nothing; they bound what a factor between S6's and the
radii's could still gain.

## 7. Real k

| class | tree | runs | outside target | worst ℓ2 / ε | worst box / ε | above 1.1× off | ratio range | classes |
| --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| AVX-512 | W1 | 60 | 0 | 0.359 | 19.3 | 1 | 0.974–1.111 | 4,770 |
| AVX-512 | W1@16 | 48 | 0 | 0.288 | 23.6 | 1 | 0.941–1.311 | 4,466 |
| AVX-512 | W2 | 48 | 0 | 0.681 | 51.9 | 1 | 0.974–1.286 | 4,996 |
| AVX2 | W1 | 60 | 0 | 0.359 | 19.3 | 1 | 0.974–1.111 | 4,770 |
| AVX2 | W1@16 | 48 | 0 | 0.288 | 23.6 | 1 | 0.941–1.311 | 4,534 |
| AVX2 | W2 | 48 | 0 | 0.681 | 51.9 | 1 | 0.974–1.286 | 5,064 |
| NEON | W1 | 60 | 0 | 0.405 | 21.2 | 1 | 0.992–1.212 | 5,270 |
| NEON | W1@16 | 48 | 0 | 0.288 | 23.6 | 1 | 0.941–1.305 | 4,526 |
| NEON | W2 | 48 | 0 | 0.689 | 51.9 | 1 | 0.973–1.282 | 5,042 |

Every factor is 1 for real k, so the form's rule is the same under every factor; "above 1.1× off" is the form
(S6's rule) against the form off, the property that `check_diagonal` gates on its cases. One run per tree and
class exceeds 1.1×, all within ε and the box: φ at kD = 30, 10⁻⁵, the constant density on W1@16 and W2
(every class; 1.28–1.31×, 0.018–0.023 ε against 0.014–0.018 ε; ∇φ equal) and on NEON's W1 (1.21×), and W1
at kD = 500, 10⁻⁶, the random density on x86 (∇φ 1.111×, 0.120 against 0.108 ε). Levels 2 and 3 take all 34
classes there. These cases lie outside CH4.3b2c's strict reading, whose cases were W1 and W3 only
(question 2). CH5.1c1's undamped excess (C_T about 1.17× and C₀ about
1.5× S6's per pair at the farthest corners) does not show as an FMM miss: C_T and C₀ stay (#305's question 4).

## 8. CH5.1c's second Also: W1 500 + 10i at 10⁻⁶

Every level at ε/f (CH5.1b's factor stage: `--complex tightened --yukawa c,0`), the constant density:

| class | case | f | form | ℓ2 φ, ∇φ / ε | box φ, ∇φ / ε | classes by level |
| --- | --- | ---: | --- | --- | --- | --- |
| AVX-512 | W1 500 + 10i, 1e-6 | 100 | off | 0.0139, 3.29 | 0.04, 13.9 | 0 0 0 0 0 0 0 |
| AVX-512 | W1 500 + 10i, 1e-6 | 100 | s6 | 0.00151, 0.696 | 0.03, 26.3 | 0 0 34 34 32 32 16 |
| AVX-512 | W1 500 + 10i, 1e-6 | 100 | 0.5:1 | 0.00151, 0.696 | 0.03, 26.3 | 0 0 34 34 32 32 16 |
| AVX-512 | W1 500 + 10i, 1e-6 | 100 | radii | 0.00252, 0.823 | 0.03, 26.3 | 0 0 34 34 34 32 16 |
| AVX-512 | W1 500 + 10i, 1e-6 | 1000 | off | 0.0137, 3.23 | 0.04, 10.7 | 0 0 0 0 0 0 0 |
| AVX-512 | W1 500 + 10i, 1e-6 | 1000 | s6 | 0.00954, 2.04 | 0.03, 5.92 | 0 0 32 32 32 29 0 |
| AVX-512 | W1 500 + 10i, 1e-6 | 1000 | 0.5:1 | 0.00954, 2.04 | 0.03, 5.92 | 0 0 34 32 32 29 0 |
| AVX-512 | W1 500 + 10i, 1e-6 | 1000 | radii | 0.00954, 2.04 | 0.03, 5.93 | 0 0 34 34 32 29 0 |
| AVX2 | W1 500 + 10i, 1e-6 | 100 | off | 0.0139, 3.29 | 0.04, 13.9 | 0 0 0 0 0 0 0 |
| AVX2 | W1 500 + 10i, 1e-6 | 100 | s6 | 0.00151, 0.696 | 0.03, 26.3 | 0 0 34 34 32 32 16 |
| AVX2 | W1 500 + 10i, 1e-6 | 100 | 0.5:1 | 0.00151, 0.696 | 0.03, 26.3 | 0 0 34 34 32 32 16 |
| AVX2 | W1 500 + 10i, 1e-6 | 100 | radii | 0.00252, 0.823 | 0.03, 26.3 | 0 0 34 34 34 32 16 |
| AVX2 | W1 500 + 10i, 1e-6 | 1000 | off | 0.0137, 3.23 | 0.04, 10.7 | 0 0 0 0 0 0 0 |
| AVX2 | W1 500 + 10i, 1e-6 | 1000 | s6 | 0.00954, 2.04 | 0.03, 5.92 | 0 0 32 32 32 29 0 |
| AVX2 | W1 500 + 10i, 1e-6 | 1000 | 0.5:1 | 0.00954, 2.04 | 0.03, 5.92 | 0 0 34 32 32 29 0 |
| AVX2 | W1 500 + 10i, 1e-6 | 1000 | radii | 0.00954, 2.04 | 0.03, 5.93 | 0 0 34 34 32 29 0 |
| NEON | W1 500 + 10i, 1e-6 | 100 | off | 0.015, 3.41 | 0.05, 24.1 | 0 0 0 0 0 0 0 0 |
| NEON | W1 500 + 10i, 1e-6 | 100 | s6 | 0.0115, 2.4 | 0.04, 25.2 | 0 0 34 34 32 32 0 0 |
| NEON | W1 500 + 10i, 1e-6 | 100 | 0.5:1 | 0.0115, 2.4 | 0.04, 25.2 | 0 0 34 34 32 32 0 0 |
| NEON | W1 500 + 10i, 1e-6 | 100 | radii | 0.0116, 2.44 | 0.05, 25.2 | 0 0 34 34 34 32 0 0 |
| NEON | W1 500 + 10i, 1e-6 | 1000 | off | 0.015, 3.4 | 0.05, 11.8 | 0 0 0 0 0 0 0 0 |
| NEON | W1 500 + 10i, 1e-6 | 1000 | s6 | 0.0114, 2.36 | 0.04, 8.19 | 0 0 32 32 32 29 0 0 |
| NEON | W1 500 + 10i, 1e-6 | 1000 | 0.5:1 | 0.0114, 2.36 | 0.04, 8.19 | 0 0 34 32 32 29 0 0 |
| NEON | W1 500 + 10i, 1e-6 | 1000 | radii | 0.0114, 2.36 | 0.04, 8.19 | 0 0 34 34 32 29 0 0 |

At f = 1000, ∇φ is 2.0–2.4 ε under the three factors and 3.2–3.4 ε with the form off; at f = 100 it is
0.7–2.4 ε under the factors (0.7–0.8 ε on x86, 2.4 ε on NEON, where level 6 takes no class of the form against 16 on x86) and 3.3–3.4 ε
off. The roadmap's "ε/1000 does worse than ε/100" holds under the form on x86 (2.04 against 0.70 ε) and
not off or on NEON (equal within 3 %). The M2L studies (`--study levels,m2l`, AVX-512; outputs `avx512/also-study-w1-500-10-1e-6-*.md` in the
Kathleen archive) give the source: at f = 1000 with the form off,
levels 4–6 run D8's waves, and the waves carry the error (each level's part 0.24–0.48 of Σ|e|², the ∇φ
error flat over |v| / r at 1.6–2.1 ε per level: the waves' precision, which the factor stage's tightening
of the degrees does not reach). With the form on, levels 2–5 take the form and level 6 stays on the waves,
which carry 99 % of the error (level 6's part 0.99; 5.92 ε worst box, at a box with every target inside its
own box). At f = 100 the tighter degrees change which levels the cost model gives to the waves. Under the
library's own degrees (no factor stage) the same case is at 2.4·10⁻⁸ (0.025 ε) under every setting, the
worst box 1.47 ε. The error source that binds at the finest tolerances is the waves' own precision under a
tightened degree, not the degree; it concerns only the study's setting, so no follow-up is proposed.

## 9. The calibrations a changed default re-opens

None: the default stays S6's (question 1). Had the radii's factor been adopted, CH5.1b's complex-k degree
term (fitted with S6's classes) would have re-opened, and the W1 miss of §3 at the default degrees is that
answer. The time rule's costs (CH4.3b1, per class and pair) and CH4.3a's FMM margin (real k) are
unaffected by the factor.

## 10. Questions for sign-off

1. **Keep S6's factor as the default; the factor stays an option.** Neither the radii's factor (CH5.1c1's
   fit) nor the intermediate one is within ε in the FMM on all cases (§3, every class). Recommended: S6's
   factor stays `DEFAULT_DIAGONAL_DAMPING`; `DampingFactor` and the builder's `diagonal_damping` stay as f64
   options for studies; proposal §3.6's "Complex k" amended to say the FMM refuted the radii's factor as a
   default. Alternatives: adopt the radii's factor regardless (rejected: outside ε); fit a factor between
   S6's and the intermediate one with the FMM as the measure (a new task, off the list; the gains of §5–6
   bound what it could bring).
2. **The 1.1 ratio, complex and real k.** S6's factor, today's default, misses the strict 1.1 ratio
   against the form off in 187 damped runs (up to 6.32×, added error ≤ 0.088 ε, all within ε and the box;
   §4), and the real-k default in 9 runs (up to 1.31×, φ at 0.02 ε; §7), on trees CH4.3b2c's strict
   reading did not run. Part of it is the reference: the form off runs D8's waves, not RCR. Recommended:
   record that the ratio (`DIAGONAL_RATIO`) holds against RCR on the levels the form takes and is read
   with the added error (≤ 0.1 ε), for real and complex k; no default changes. Alternatives: keep the strict reading and open a task to make the rule
   meet it for complex k (a margin on E for Im k > 0, losing classes); or measure the ratio against RCR
   on every level (the harness's `--m2l` with the waves off) before deciding.
3. **Real k: C_T and C₀ kept** (§7; #305's question 4 confirmed in the FMM's measure). Recommended: kept.
4. **CH5.1c's second Also closed without a follow-up** (§8): the binding source at ε/1000 is the waves'
   precision in the factor stage's setting; the defaults are at 0.025 ε. Recommended: closed. Alternative:
   a task on the waves' precision under the factor stage's tightened degrees, off the list.

Signed off 2026-12-05 by the user, "Q1-4 as recommended": questions 1–4 as recommended; proposal §3.6 and §9.1
amended (Appendix A).
