# Helmholtz CH5.2: the damping-dependent truncation and bound on weakly damped complex k

Task plan: `docs/helmholtz/tasks/CH5.2.md`. Branch `tbetcke/h-ch5-2`. Proposal §10 CH5.2 ("error within target
for weakly damped cases"); §3.5 (the complex-k degree term), §3.6 (S6's damping factor), §5.6, §9.1.

Runs: `tools/helmholtz/tasks/ch5-2-runs.sh`, stages `smoke`, `weak`, `all`. Tables: `tools/helmholtz/tasks/ch5-2-tables.py`,
modes `check`, `summary`, `ramp`, `density`, `misses`, `worst`, `ratios`, `regimes`, `all`. Raw outputs:
`~/projects/fmm-archive/kathleen/runs/ch5-2/` (`avx512`, `avx2`) and `~/projects/fmm-archive/locust/runs/ch5-2/neon/`.

Nothing in the library changed. The task runs today's defaults on the cases the record left out: the degrees
by CH5.1b's term `CH5_1B_COMPLEX` (ε_l = ε min(1, e^{0.10 Im(k) a} / min(100, max(1, 12 Im(k) a₀))), the waves at
ε_l), the diagonal form's bound with S6's factor e^{Im(k)(|t| + 2a)} (kept at CH5.1c2), and the grid (2P − 1)(4P − 3)
and bandwidth 2P − 2, which follow P_l. "Weakly damped" is η = Im k / Re k ≤ 0.1, S6's weak case.

## 0. Summary

1. **Every weakly damped case is within target on every class.** 22 values of k (Re kD 30–500, Im kD 0.1–50,
   η ≤ 0.1) × 5 trees × 2 densities × D1's six ε: 1,320 runs of the defaults per class, 3,960 over AVX-512, AVX2
   and NEON, and as many with the form off. None is outside ε or the 100 ε box. The worst ℓ2 is 0.565 ε on x86 and
   0.733 ε on NEON; the worst box is 65.5 ε (x86) and 61.6 ε (NEON) (§2). Most runs have high-frequency levels:
   222–234 of each tree's 264 per class have a level in regime H, and the runs take 11,350–25,674 classes per
   tree (§6).
2. **The weak end of the term's ramp holds.** For Im kD < 1 the term tightens by only 1.04× (0.1) and 3.1× (0.3).
   There the worst ℓ2 is 0.565–0.612 ε at Im kD = 0.1 and 0.37–0.38 ε at 0.3, the constant density on W2 in each
   case. That matches real k (CH5.1c2 §7: W2 0.681–0.689 ε). At Im kD = 1, where CH5.1b's runs without the ramp
   missed (up to 1.23 ε), the worst is 0.098–0.108 ε (§3).
3. **A12: W2 at §9.1's N, both densities, six ε, the box measure.** Within target on every class: worst ℓ2
   0.565 ε (x86) and 0.605 ε (NEON), the constant density in both; worst box 61.6 ε (W2 500 + 0.1i, constant,
   10⁻⁷, every class). The H4 gate's real-k worst box was 76.3 ε (§2, §4).
4. **B19: the all-target ℓ2 beside the samples.** The constant density with the reference at every point stays
   within ε in every run (1,176 runs): worst 0.547 ε (W1 500 + 10i, 10⁻⁴, NEON). The all-target ℓ2 is 0.58–4.59×
   the samples' (∇φ). The ratio exceeds 2 in 103 runs, every one at most 0.359 ε over all, most on the 10⁵-point
   trees at Re kD 300–500; the largest is W1@16 500 + 50i at 10⁻⁶ on x86 (0.0053 → 0.024 ε) (§5).
5. **W3 under complex k**, run for the first time: within target, worst ℓ2 0.225 ε, worst box 7.82 ε (§2).
6. **The 1.1 ratio, as signed off at CH5.1c2.** The default exceeds 1.1× the form off in 140 (AVX-512), 140
   (AVX2) and 116 (NEON) of 1,320 runs, up to 8.63×. The added error is at most 0.088 ε, so no run is above both
   1.1× and 0.1 ε (§7).
7. No default changed, so no calibration is re-opened (§8). Questions for sign-off: §9.

## 1. Setup

Every launch runs `helmholtz_boxes` on one rank with every core, complex charges, gradients, `--m2l defaults`
(every setting the library's: `CH5_1B_COMPLEX`, pruning on, Auto with the waves and the time rule, S6's factor)
and `--diagonal off,default` (the form off, the ratio's reference, then the default). D1's six ε run per launch.
The reference is the f64 direct sum (`tetraleaf_ref::helmholtz::p2p::direct_sum`). It covers every point for
N ≤ 200,000 and in the `all` stage; otherwise §9.1's 1,000 samples plus two targets per box of the deepest
level. It is cached per case.

- `weak`: Re kD ∈ {30, 100, 300, 500} × Im kD ∈ {0.1, 0.3, 1, 3, 10, 30, 50} with Im kD ≤ 0.1 Re kD (22 values
  of k), on W1 and W2 at §9.1's N (W1 up to 1,989,437 points, W2 up to 3,188,840 at kD = 500), W1@16 and W2
  at 10⁵ points (the all-target trees of CH5.1c2), and W3 at 10⁶ (§9.1's W3, under-resolved), with the random
  and the constant density: 220 launches per class.
- `all`: B19's constant density, the reference at every point (`--full-max 4000000`), on W1 at 300 + {0.3, 3,
  30}i and 500 + 10i and W2 at 300 + 3i, on AVX-512 and NEON.
- Machines (constraint 9; the time rule, Batched's crossover and the waves' costs read `Isa`):
  - Kathleen `singlenode`, 1 × 40 Cascade Lake (Xeon Gold 6248), AVX-512 native and AVX2 (`--p2p avx2`), slow
    c11b-004 and -013 excluded.
    - 688205 (build, smoke; node-c11b-017).
    - 688212 and 688213 (W1 and W2 at §9.1's N; node-c11a-077, -092). Both reached the 6 h limit with 33 of
      W2's 44 launches done.
    - 688214 and 688215 (W1@16, W2 at 10⁵ points, W3; node-c11a-061, -077).
    - 688323 and 688325 (the 11 W2 launches left per class; node-c11a-077).
    - 688216 (`all`, AVX-512; node-c11a-061).
  - locust, 1 × 72 Neoverse-V2 (NEON): every stage in one detached run, 2026-12-05 22:20 to 2026-12-06 07:16.
  - Every launch exited 0 and `check` reads back every launch's twelve runs.
- **References shared across classes.** W2's reference at Re kD = 500 (526,251 of 3,188,840 targets) takes 3,377 s
  on Kathleen against about 1,000 s on locust. The 11 W2 launches at 500 left after the time limit therefore read
  NEON's cached references. The cache's header names the case and grid: workload, k, density, N, domain, deepest
  level, sample and seed. The sampled targets are a function of those alone, so a matching header means the same
targets. It names no machine class, and a file is read only where its header matches. The two
  references of 500 + 0.1i (random), computed on both machines, differ by 1.2·10⁻¹⁵ (φ) and 4.6·10⁻¹⁵ (∇φ) in
  relative ℓ2 (the largest per target 9.3·10⁻¹³). That is far below 10⁻⁸, so the runs measure the same error.
  The `all` stage's caches were copied likewise. W1 at 300 matched and was read. W1 500 + 10i and W2 300 + 3i did
  not: the x86 trees are one level shallower than NEON's there, since the leaf rule reads the class. Kathleen
  computed those two itself.

Columns: ℓ2 is §9.1's relative ℓ2 at the samples over ε, the larger of φ's and ∇φ's. The box is the worst box of
the deepest level over ε. Within target: ℓ2 ≤ 1 and box ≤ 100. The regimes are one letter per level (D pruned,
L low-frequency, H high-frequency; CH5.1a).

## 2. The errors per class and tree

`ch5-2-tables.py summary`, the defaults (S6's factor):

| class | tree | runs | outside target | worst ℓ2 / ε | worst box / ε | runs with an H level | classes | largest ratio to off | largest added / ε | above 1.1× and 0.1 ε |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| AVX-512 | W1 | 264 | 0 | 0.319 | 28.8 | 230 | 24,112 | 6.321 | 0.088 | 0 |
| AVX-512 | W2 | 264 | 0 | 0.565 | 61.6 | 230 | 25,606 | 4.109 | 0.011 | 0 |
| AVX-512 | W1@16 | 264 | 0 | 0.261 | 65.5 | 230 | 22,250 | 5.038 | 0.082 | 0 |
| AVX-512 | W2 (10⁵) | 264 | 0 | 0.547 | 52 | 234 | 24,610 | 8.627 | 0.012 | 0 |
| AVX-512 | W3 (10⁶) | 264 | 0 | 0.225 | 7.62 | 224 | 16,002 | 5.204 | 0.0068 | 0 |
| AVX2 | W1 | 264 | 0 | 0.319 | 28.8 | 230 | 24,112 | 6.321 | 0.088 | 0 |
| AVX2 | W2 | 264 | 0 | 0.565 | 61.6 | 230 | 25,674 | 4.109 | 0.011 | 0 |
| AVX2 | W1@16 | 264 | 0 | 0.261 | 65.5 | 230 | 22,590 | 5.038 | 0.082 | 0 |
| AVX2 | W2 (10⁵) | 264 | 0 | 0.547 | 52 | 234 | 24,950 | 8.627 | 0.012 | 0 |
| AVX2 | W3 (10⁶) | 264 | 0 | 0.225 | 7.62 | 224 | 16,138 | 5.204 | 0.0068 | 0 |
| NEON | W1 | 264 | 0 | 0.733 | 57.7 | 222 | 24,192 | 5.961 | 0.048 | 0 |
| NEON | W2 | 264 | 0 | 0.605 | 61.6 | 222 | 24,192 | 4.186 | 0.0092 | 0 |
| NEON | W1@16 | 264 | 0 | 0.262 | 28.3 | 222 | 21,222 | 4.984 | 0.082 | 0 |
| NEON | W2 (10⁵) | 264 | 0 | 0.612 | 52 | 224 | 24,250 | 8.250 | 0.012 | 0 |
| NEON | W3 (10⁶) | 264 | 0 | 0.205 | 7.82 | 222 | 11,350 | 1.168 | 0.00028 | 0 |

`misses`: 0 runs outside target, over both forms, every stage and class. The form off is within target
everywhere too.

The worst runs (`worst`, the defaults):

| class | by | tree | k | density | ε | ℓ2 / ε (φ, ∇φ) | box / ε (φ, ∇φ) | regimes |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| AVX-512, AVX2 | ℓ2 | W2 | 300 + 0.1i | constant | 1e-5 | 0.0453, 0.565 | 10.8, 25.4 | LLHHHHHL |
| AVX-512, AVX2 | ℓ2 | W2 (10⁵) | 300 + 0.1i | constant | 1e-5 | 0.0499, 0.547 | 5.77, 28 | LLHHHHH |
| AVX-512, AVX2 | box | W1@16 | 500 + 3i | constant | 1e-8 | 0.00172, 0.0798 | 1, 65.5 | LLHHHHL |
| AVX-512, AVX2 | box | W2 | 500 + 0.1i | constant | 1e-7 | 0.0287, 0.108 | 21, 61.6 | LLHHHHLLL |
| NEON | ℓ2 | W1 | 500 + 30i | constant | 1e-5 | 0.000779, 0.733 | 0.06, 57.7 | DDHHHHLL |
| NEON | ℓ2 | W1 | 500 + 50i | constant | 1e-5 | 0.000783, 0.732 | 0.06, 57.2 | DDLHHHLL |
| NEON | ℓ2 | W2 (10⁵) | 300 + 0.1i | constant | 1e-5 | 0.0546, 0.612 | 5.76, 28 | LLHHHHH |
| NEON | box | W2 | 500 + 0.1i | constant | 1e-7 | 0.0287, 0.108 | 21, 61.6 | LLHHHLLLL |

The two x86 classes agree in every error; they differ only in the classes taken on a few levels (AVX2's time
rule takes up to 340 more per tree). NEON's worst ℓ2, W1 500 + 30i at 10⁻⁵, is ∇φ at 0.733 ε. The same case
reads 0.082 ε on x86, whose tree has 40,090 leaves against NEON's 137,768 (one level more, at degree 28): the
leaf rule reads the class, and NEON's deeper tree carries a larger ∇φ error, still within ε.

## 3. The ramp: the worst per Im kD

`ramp`, over every tree, Re kD, density and ε:

| class | Im kD | runs | outside target | worst ℓ2 / ε | where | worst box / ε |
| --- | ---: | ---: | ---: | ---: | --- | ---: |
| AVX-512 | 0.1 | 240 | 0 | 0.565 | W2 300 + 0.1i, constant, 1e-5 | 61.6 |
| AVX-512 | 0.3 | 240 | 0 | 0.37 | W2 500 + 0.3i, constant, 1e-4 | 23.5 |
| AVX-512 | 1 | 240 | 0 | 0.0977 | W2 300 + 1i, constant, 1e-4 | 9.31 |
| AVX-512 | 3 | 240 | 0 | 0.147 | W1 100 + 3i, constant, 1e-4 | 65.5 |
| AVX-512 | 10 | 180 | 0 | 0.319 | W1 500 + 10i, constant, 1e-4 | 41.9 |
| AVX-512 | 30 | 120 | 0 | 0.281 | W1 500 + 30i, constant, 1e-4 | 43.8 |
| AVX-512 | 50 | 60 | 0 | 0.251 | W1 500 + 50i, constant, 1e-4 | 21.3 |
| AVX2 | 0.1–50 | 1,320 | 0 | as AVX-512 | | as AVX-512 |
| NEON | 0.1 | 240 | 0 | 0.612 | W2 (10⁵) 300 + 0.1i, constant, 1e-5 | 61.6 |
| NEON | 0.3 | 240 | 0 | 0.376 | W2 500 + 0.3i, constant, 1e-4 | 23.5 |
| NEON | 1 | 240 | 0 | 0.108 | W2 (10⁵) 300 + 1i, constant, 1e-4 | 8.68 |
| NEON | 3 | 240 | 0 | 0.167 | W1 100 + 3i, constant, 1e-4 | 12.5 |
| NEON | 10 | 180 | 0 | 0.559 | W1 500 + 10i, constant, 1e-4 | 32.6 |
| NEON | 30 | 120 | 0 | 0.733 | W1 500 + 30i, constant, 1e-5 | 57.7 |
| NEON | 50 | 60 | 0 | 0.732 | W1 500 + 50i, constant, 1e-5 | 57.2 |

(The worst box of a row may come from another case than its worst ℓ2.)

The term's tightening max(1, 12 Im(k) a₀) is 1.04× at Im kD = 0.1 and 3.1× at 0.3 (W1's a₀ = √3/2 at D = 1). At
both, the constant density on W2 is the worst, at 0.37–0.61 ε: the level of real k (CH5.1c2 §7, W2 0.681–0.689 ε),
which the term leaves untouched as Im k → 0. From Im kD = 1, where the tightening reaches 10.4×, the worst falls
to about 0.1 ε. CH5.1b's runs without the ramp missed at that point (up to 1.23 ε). Above Im kD = 3 the worst
rises again on W1 at Re kD = 500. On NEON it reaches 0.73 ε at Im kD 30 and 50; the factor e^{0.10 Im(k) a}
loosens the tolerance there and the coarse levels are pruned (DD). No class is near ε, and the ramp's slope and
start stay as CH5.1b set them.

## 4. The densities (A12)

`density`, the defaults, over the three classes:

| tree | density | runs | worst φ ℓ2 / ε | worst ∇φ ℓ2 / ε | worst box / ε |
| --- | --- | ---: | ---: | ---: | ---: |
| W1 | constant | 396 | 0.0956 | 0.733 | 57.7 |
| W1 | random | 396 | 0.113 | 0.225 | 9.62 |
| W2 | constant | 396 | 0.0772 | 0.605 | 61.6 |
| W2 | random | 396 | 0.0872 | 0.212 | 20 |
| W1@16 | constant | 396 | 0.114 | 0.262 | 65.5 |
| W1@16 | random | 396 | 0.0936 | 0.258 | 10.3 |
| W2 (10⁵) | constant | 396 | 0.0679 | 0.612 | 52 |
| W2 (10⁵) | random | 396 | 0.0741 | 0.198 | 7.47 |
| W3 (10⁶) | constant | 396 | 0.145 | 0.225 | 6.91 |
| W3 (10⁶) | random | 396 | 0.145 | 0.205 | 7.82 |

The constant density is the worst for ∇φ and for the box on every surface tree: 2.7–3.3× the random charges'
∇φ, and 3–7× their box. On W3's volume the two densities read alike (∇φ 0.225 and 0.205 ε, box 6.91 and 7.82 ε). On W2 at §9.1's N (A12) both densities are
within target at all six ε on every class. The worst box, 61.6 ε at 500 + 0.1i and 10⁻⁷, lies below the H4 gate's
76.3 ε for real k at 500 and 10⁻⁷.

## 5. The all-target ℓ2 beside the samples (B19)

`all`: the relative ℓ2 over every point beside §9.1's at the samples, the defaults, the constant density. The
`all` stage plus the weak launches whose reference covers every point (N ≤ 200,000: W1@16, W2 at 10⁵, W1 and W2
at Re kD ≤ 100). Per stage case:

| class | tree | k | ε | samples φ, ∇φ / ε | all φ, ∇φ / ε | all ÷ samples (∇φ) |
| --- | --- | --- | --- | --- | --- | ---: |
| AVX-512 | W1 | 300 + 0.3i | 1e-3 … 1e-8 | ≤ 0.0227, ≤ 0.0855 | ≤ 0.0225, ≤ 0.108 | 0.98–1.26 |
| AVX-512 | W1 | 300 + 3i | 1e-3 … 1e-8 | ≤ 0.00148, ≤ 0.0839 | ≤ 0.00192, ≤ 0.109 | 1.20–2.47 |
| AVX-512 | W1 | 300 + 30i | 1e-3 … 1e-8 | ≤ 0.000285, ≤ 0.131 | ≤ 0.00064, ≤ 0.326 | 1.58–4.26 |
| AVX-512 | W1 | 500 + 10i | 1e-3 … 1e-8 | ≤ 0.0012, ≤ 0.319 | ≤ 0.00123, ≤ 0.371 | 1.03–1.35 |
| AVX-512 | W2 | 300 + 3i | 1e-3 … 1e-8 | ≤ 0.00327, ≤ 0.0479 | ≤ 0.00332, ≤ 0.0562 | 0.91–1.53 |
| NEON | W1 | 300 + 0.3i | 1e-3 … 1e-8 | ≤ 0.0228, ≤ 0.103 | ≤ 0.0233, ≤ 0.108 | 0.99–1.29 |
| NEON | W1 | 300 + 3i | 1e-3 … 1e-8 | ≤ 0.00608, ≤ 0.116 | ≤ 0.00545, ≤ 0.123 | 1.06–1.90 |
| NEON | W1 | 300 + 30i | 1e-3 … 1e-8 | ≤ 0.000558, ≤ 0.275 | ≤ 0.000619, ≤ 0.352 | 1.02–4.31 |
| NEON | W1 | 500 + 10i | 1e-3 … 1e-8 | ≤ 0.000879, ≤ 0.559 | ≤ 0.000857, ≤ 0.547 | 0.82–1.25 |
| NEON | W2 | 300 + 3i | 1e-3 … 1e-8 | ≤ 0.00333, ≤ 0.0632 | ≤ 0.00348, ≤ 0.0657 | 0.58–1.52 |

Per tree, over the stage and the weak launches with every point:

| class | tree | worst samples / ε | worst all / ε | largest all ÷ samples (∇φ) |
| --- | --- | ---: | ---: | ---: |
| AVX-512 | W1 | 0.319 | 0.371 | 4.26 |
| AVX-512 | W2 | 0.409 | 0.47 | 1.54 |
| AVX-512 | W1@16 | 0.261 | 0.359 | 4.59 |
| AVX-512 | W2 (10⁵) | 0.547 | 0.495 | 3.54 |
| AVX2 | W1 | 0.173 | 0.194 | 1.33 |
| AVX2 | W2 | 0.409 | 0.47 | 1.54 |
| AVX2 | W1@16 | 0.261 | 0.359 | 4.59 |
| AVX2 | W2 (10⁵) | 0.547 | 0.495 | 3.54 |
| NEON | W1 | 0.559 | 0.547 | 4.31 |
| NEON | W2 | 0.462 | 0.507 | 1.87 |
| NEON | W1@16 | 0.262 | 0.343 | 2.82 |
| NEON | W2 (10⁵) | 0.612 | 0.528 | 3.54 |

(AVX2 ran no `all` stage: its W1 and W2 rows are the weak launches at Re kD ≤ 100 only.)

The all-target ℓ2 is within ε in every one of the 1,176 runs, at most 0.547 ε (NEON W1 500 + 10i, 10⁻⁴); on
x86 at most 0.495 ε. The ratio to the samples' is 0.58–4.59×. It exceeds 2 in 103 runs, every one at most
0.359 ε over all: W1 at 300 + 3i and 300 + 30i, and mostly the 10⁵-point trees at Re kD 300–500 (W1@16 and W2,
CH5.1c2's all-target trees, under-resolved there), at weak and strong damping alike (W1@16 500 + 3i at 10⁻⁸ on
x86: 0.080 → 0.347 ε, 4.35×). The largest is W1@16 500 + 50i at 10⁻⁶ on x86 (∇φ 0.0053 → 0.024 ε, 4.59×).
Where the ratio is large the error is a small fraction of ε and the samples read it low. B19's Yukawa case
(W1@16 at κD = 300: 0.0213 ε at the samples, 0.198 ε over all) was 9.3×; on the weakly damped cases here the
ratio reaches at most 4.59×.

## 6. The levels and the classes

The regimes per case (`regimes`, the random density) show that the cases test the high-frequency levels. At
Re kD ≥ 100 every case runs a level in regime H at 10⁻³ on every class, and every case but W3 300 + 30i also at
10⁻⁶. At 10⁻⁸ the most strongly damped case of each Re kD leaves H on every tree and class (100 + 10i, 300 + 30i,
500 + 50i), except W2 at 10⁵ points, which keeps H at 300 + 30i and 500 + 50i on x86. The 100 + 3i cases also
leave H at 10⁻⁸, on NEON and on W3. The pruning and the bound intend this. At Re kD = 30 only 10⁻³ runs H (levels
3–4), so 5 of that Re kD's 6 ε test no high-frequency level; the count of runs with an H level (222–234 of each
tree's 264 per class, §2) includes this. W2 at §9.1's N on AVX-512, for instance:

| k | 10⁻³ | 10⁻⁶ | 10⁻⁸ |
| --- | --- | --- | --- |
| 100 + 0.1i | LLHHHLL, 102 | LLHHLLL, 61 | LLHLLLL, 32 |
| 300 + 0.1i | LLHHHHHL, 170 | LLHHHHLL, 118 | LLHHHLLL, 95 |
| 300 + 30i | DDHHHHHL, 168 | DLLHHLLL, 58 | DLLLLLLL, 0 |
| 500 + 0.1i | LLHHHHHLL, 170 | LLHHHHLLL, 134 | LLHHHHLLL, 127 |
| 500 + 50i | DDDHHHHHL, 170 | DDLHHHLLL, 72 | DDLLLLLLL, 0 |

(Regimes from the coarsest level, then the classes taken over the levels.) The x86 trees of W1 and W2 at Re kD
≥ 300 differ from NEON's by one level (the leaf rule reads the class, `Isa`). The classes taken differ with them:
AVX2 takes up to 340 more classes per tree than AVX-512 (its time rule), and NEON's W3 takes 11,350 against x86's
16,002–16,138. Every class's own regimes are in the raw outputs (`- regimes, <label>:` lines).

## 7. The 1.1 ratio

Read as signed off at CH5.1c2: the default against the form off, the 1.1 ratio with the added error at most
0.1 ε. `ratios` lists every run above 1.1×:

| class | runs above 1.1× | largest ratio | largest added / ε | above 1.1× and 0.1 ε |
| --- | ---: | ---: | ---: | ---: |
| AVX-512 | 140 of 1,320 | 8.627 | 0.088 | 0 |
| AVX2 | 140 of 1,320 | 8.627 | 0.088 | 0 |
| NEON | 116 of 1,320 | 8.250 | 0.082 | 0 |

The largest, W2 (10⁵) 500 + 50i at 10⁻⁸ (constant: 0.0132 ε against 0.0015 ε), takes 12 classes on x86 and none
on NEON. It is CH5.1c2's source (a): with the form on, Auto runs a level on RCR that the form off gives to the
waves, and RCR is less accurate there. The added error, 0.012 ε, is far below ε. The largest added error, 0.088 ε,
is W1 500 + 3i at 10⁻⁵ with the constant density on x86 (6.32×: ∇φ 0.119 ε against 0.031 ε; 3.85× and 0.082 ε on
W1@16, every class). That is CH5.1c2's source (b): level 5's classes carry several times an error far below ε.

## 8. The calibrations a changed default re-opens

None: no default changed. The degree term (`CH5_1B_COMPLEX`, fitted under S6's factor and the waves at ε_l)
and S6's factor run as signed off at CH5.1b and CH5.1c2.

## 9. Questions for sign-off

Signed off 2026-12-06 by the user, "Q1-3 as recommended".

1. **Close CH5.2 as within target on weakly damped cases, with no rule changed.** Recommended: yes. The
   proposal's §5.6 ends "Whether the diagonal form's damped bound still binds under these degrees is CH5.1c's."
   Amend it to: S6's factor stays the bound's under these degrees (CH5.1c2), and the FMM is within target on
   weakly damped cases (η ≤ 0.1; Re kD 30–500, Im kD 0.1–50; W1, W2, W3; both densities; D1's six ε; three
   classes) (CH5.2). Alternative: leave §5.6 as it is.
2. **The shared references (§1).** Of the x86 classes, 11 W2 launches each at Re kD = 500, and AVX-512's W1 at
   300 in the `all` stage, read NEON's cached references of the same case and grid. The two machines' references
   differ by about 10⁻¹⁵ in relative ℓ2. Recommended: accept them. Alternative: recompute them on Kathleen,
   about 22 node-hours for the W2 launches.
3. **The all-target ℓ2 (§5).** It stays within ε (at most 0.547 ε) but reads up to 4.59× the samples', at errors of at most 0.359 ε.
   Recommended: report it beside the samples wherever the reference covers every point, as this report and
   CH5.3's full-target crosscheck do, without adding it to §9.1's gated measure; the box measure (≤ 100 ε) already
   bounds the local error. Alternative: gate the all-target ℓ2 ≤ ε for N ≤ 200,000 in §9.1.

Reproduction: `tools/helmholtz/tasks/ch5-2-runs.sh <out> smoke weak all` (on Kathleen with `P2P=avx2` for AVX2, the
`weak` stage split by `WEAK_TREES`), then `python3 tools/helmholtz/tasks/ch5-2-tables.py <mode> avx512 avx2 neon`.
