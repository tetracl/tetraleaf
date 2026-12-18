# Helmholtz CH2.1d3a: Auto's Batched rule on Yukawa

Task: docs/helmholtz/tasks/CH2.1d3a.md (roadmap CH2.1d3a, split from CH2.1d3 on 2026-12-02; item 15 of
the priority list, Yukawa on the host; proposal §10 CH2.1, §3.12, §5.5). The code is
`tetraleaf_exec::helmholtz::{auto_yukawa_batched_max_degree, auto_yukawa_batched_min_columns}` and the
operator's and builder's level choice (module docs, "Yukawa"). Raw outputs are in
`~/projects/fmm-archive/kathleen/runs/ch2-1d3a/` and `~/projects/fmm-archive/locust/runs/ch2-1d3a/`; the
launches are `tools/helmholtz/tasks/ch2-1d3a-runs.sh`'s, the tables `tools/helmholtz/tasks/ch2-1d3a-tables.py`
(`pairs`, `levels`, `rule`).

## 0. Summary

- **The rule.** `HelmholtzM2l::Auto` on Yukawa runs fused Batched on a level where p_l ≤ d_b^Y and the
  level's m̂ ≥ m*^Y(p_l), else Rotation (Rotation on every level before); no waves (CH2.1d3b). The
  constants are Yukawa's own (one plane in and out whatever the charges), agreed over the ranks as the
  real classes' are: crossover 14 on AVX-512 and AVX2 with m* at μ = 1.2 (CH4.0's one-plane x86
  margin), 12 on NEON at μ = 1.45 (above CH4.0's 1.15), 10 for the scalar kernel with NEON's table.
- **Pair evidence** (§2): per pair Batched beats Rotation by 1.2× at 64 columns to p = 20 (AVX-512), 16
  (AVX2), 15 (NEON); at p 22–28 it reaches at most 1.03× at 64 columns (AVX-512) and 0.34–0.61× on AVX2
  and NEON.
- **Level evidence at full threads** (§3, 1 × 40 and 1 × 72, 10⁵ and 10⁶ points): Batched wins half to
  two thirds of the levels at p 7–13 (x86) and 7–11 (NEON), up to 7.1×; on NEON 13 of 59 at p 12–14 (at
  most 1.63×); from p = 15 8 of 78 (AVX-512), 4 of 78 (AVX2), none of 83 (NEON). Classes is the fastest
  on 4–17 of 261–290 levels and 3.0–5.0× the per-level best of the other two in total, and stays out. The pairs' crossover would take p = 15–18 levels that lose at 40 threads (one case's
  evaluation 1.151× Rotation's), so the crossover sits below the pairs': **a departure from CH4.0's
  one-thread method** (question 1), since the rule reads no thread count; on one thread it leaves some
  p = 15–18 levels' gains to Rotation (up to 1.8× on those levels).
- **The rule on the measured levels** (§4): total M2L 0.788× Rotation's (AVX-512), 0.842× (AVX2), 0.905×
  (NEON); every case's evaluation within 1.02× of Rotation's (modelled: Rotation's evaluation with its
  M2L sum replaced by the rule's); against the per-level best of Rotation
  and Batched above 1.10 on cases named there (largest 1.867, 1.267, 1.184: the p = 15 level left to
  Rotation, levels below m*, and the few-box levels m̂ does not separate).
- **Times** (§7, Auto against Rotation in one job, ABBA): at 10⁶ points where Batched runs, geometric
  mean 0.869× (AVX-512), 0.945× (AVX2), 0.885× (NEON), at most 1.059 (one AVX2 case, Batched on its
  64-box level 2 only); on CH2.1b's 114 cases (10⁵) 0.983× (Kathleen) and 0.972× (locust), at 10⁻³
  0.960× and 0.918×, the cases above 1.05 within the launches' noise there or named.
- **Accuracy** (§6): CH2.1b's 114 cases within ε (at most 0.267 ε), Auto's error 0.998–1.205× Rotation's
  (above 1.03 only at ≤ 0.02 ε), Rotation's checksum where Auto runs no Batched; the constant density's
  90 worst cases within ε and the box bound (worst box 70.51 ε, as before). Real and complex k: the
  harness's checksums under Auto and Rotation `main`'s on 24 runs (§6.3).
- **Auto runs the rule** (§5): on every level of 216 cases Auto's choice is the tables script's mirror
  of the constants.

## 1. Setup

- **Machines.** Kathleen: one exclusive node (2 × 20 Cascade Lake cores, AVX-512), `singlenode`, the
  slow nodes c11b-004 and c11b-013 excluded; jobs 687034 (node-c11a-091: `pairs` AVX-512 and AVX2,
  `levels` AVX-512), 687035 (node-c11b-015: `levels` with `--p2p avx2`, `levels1`), 687063
  (node-c11a-091: `pairs-high`, `levels-large` AVX-512), 687064 (node-c11a-142: `levels-large` AVX2,
  `levels1` at 10⁻³), 687088 (node-c11a-091: `sweep`, `accuracy`), 687089 (node-c11b-003: `time`,
  `worst`), 687098 (node-c11a-053: Auto against Rotation at 10⁶). locust (GH200, 72 Neoverse V2 cores, NEON): batches 1–6 behind the
  quiet gate (`GATE=1`; other processes ≤ 4 % of a core), outputs in `/data/ucahtbe/runs/ch2-1d3a`.
- **Builds.** Release, BLAS threads 1, one rank. `pairs`, `levels*` and `levels1` ran on the branch
  before the constants (b825c757); they time named methods, which do not read them. `sweep`, `accuracy`,
  `time` and `worst` ran at b825c757, the constants of this report.
- **Pairs.** `helmholtz_m2l --k 0+1 --ps 3,…,20` (`pairs`) and `--ps 22,24,26,28` (`pairs-high`) at
  c = 1, 2, 4, 8, 16, 32, 64 pairs per offset, one launch per c, ascending then descending (`-a`, `-b`):
  Rotation's time per pair over fused Batched's, one plane in and out (Yukawa's tables whatever the
  charges).
- **Levels.** `helmholtz_accuracy --levels --evaluations 2`, one rank × every core (1 × 40, 1 × 72), each
  of `--m2l rotation`, `batched-fused`, `classes`, `planewave` in a launch of its own, forward then
  reversed (one setting per launch, CH4.3b2c §6); real charges, `--kd 0 --kim κ` (D = 1), the
  library's degrees (the Yukawa term) and pruning, the V and W/X rules of the cost model. `levels`: W1,
  W3, W4's cube and clusters at 10⁵, κD = 1, 10, 100, ε = 10⁻³, 10⁻⁶, 10⁻⁸ (Kathleen also with
  `--p2p avx2`, which sets the column kernel's ISA). `levels-large`: the same trees at 10⁶, ε 10⁻³–10⁻⁶
  on Kathleen (AVX-512 and AVX2), 10⁻³, 10⁻⁴, 10⁻⁵, 10⁻⁶, 10⁻⁸ on locust; the 10⁶ trees reach the degrees
  11–14 that 10⁻⁴ and 10⁻⁵ give, which the 10⁵ runs did not. `levels1`: one thread, W1 and the cube at
  κD 1, 10 and 10⁻⁶; W1, the cube and the clusters at κD 1, 10, 100 and 10⁻³.

## 2. Pair evidence

Rotation's time per pair over fused Batched's, the fit of Batched ÷ Rotation as a/c + b (CH4.0 §1's
method) and m* = a/(1/μ − b) at CH4.0's margins (μ = 1.15 NEON, 1.2 one plane x86, 1.45 two planes x86).
p 3–20 from `pairs`, p 22–28 from `pairs-high`. The m* columns are rounded to the nearest 0.1; the adopted
tables (§4) round up, so they differ by 0.1 at some p.

Rotation ÷ Batched per pair at c = 1 and c = 64 columns per offset (the mean of the two launches),
and m* at the margins considered (the full tables, with the fit's a and b and every c, from `pairs`).

| p | AVX-512 c = 1 | c = 64 | m* 1.2 | AVX2 c = 1 | c = 64 | m* 1.2 | NEON c = 1 | c = 64 | m* 1.15 | m* 1.45 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 5.27 | 24.17 | 0.2 | 5.73 | 19.02 | 0.2 | 4.15 | 11.02 | 0.2 | 0.3 |
| 4 | 2.89 | 19.36 | 0.4 | 2.82 | 15.23 | 0.4 | 2.57 | 7.56 | 0.4 | 0.5 |
| 5 | 1.88 | 13.71 | 0.6 | 2.16 | 12.13 | 0.5 | 2.06 | 5.88 | 0.5 | 0.6 |
| 6 | 1.66 | 14.79 | 0.7 | 1.67 | 9.66 | 0.7 | 1.48 | 4.78 | 0.7 | 1.0 |
| 7 | 1.43 | 11.14 | 0.8 | 1.25 | 6.42 | 1.0 | 1.27 | 4.18 | 0.9 | 1.3 |
| 8 | 1.12 | 9.09 | 1.1 | 1.15 | 5.91 | 1.1 | 0.84 | 3.38 | 1.6 | 2.4 |
| 9 | 0.91 | 6.97 | 1.5 | 0.93 | 4.94 | 1.5 | 0.73 | 2.95 | 2.0 | 2.9 |
| 10 | 0.67 | 6.37 | 2.1 | 0.59 | 4.18 | 2.5 | 0.59 | 2.54 | 2.8 | 4.3 |
| 11 | 0.51 | 5.76 | 2.8 | 0.24 | 3.13 | 8.0 | 0.46 | 2.28 | 4.1 | 6.9 |
| 12 | 0.41 | 5.04 | 3.7 | 0.20 | 2.76 | 11.4 | 0.38 | 1.91 | 8.0 | 21.7 |
| 13 | 0.35 | 4.07 | 4.6 | 0.19 | 2.34 | 13.4 | 0.22 | 1.68 | 24.0 | ∞ |
| 14 | 0.23 | 3.64 | 7.8 | 0.16 | 2.02 | 26.5 | 0.16 | 1.40 | 332.5 | ∞ |
| 15 | 0.19 | 3.22 | 10.7 | 0.16 | 1.84 | 43.3 | 0.14 | 1.31 | 63.8 | ∞ |
| 16 | 0.18 | 3.15 | 11.8 | 0.15 | 1.66 | 1765.8 | 0.12 | 0.94 | ∞ | ∞ |
| 18 | 0.14 | 1.87 | 28.6 | 0.11 | 1.02 | ∞ | 0.10 | 0.58 | ∞ | ∞ |
| 20 | 0.12 | 1.20 | ∞ | 0.10 | 0.71 | ∞ | 0.08 | 0.50 | ∞ | ∞ |
| 22 | 0.11 | 1.03 | ∞ | 0.09 | 0.61 | ∞ | 0.07 | 0.46 | ∞ | ∞ |
| 24 | 0.10 | 0.93 | ∞ | 0.08 | 0.55 | ∞ | 0.07 | 0.41 | ∞ | ∞ |
| 26 | 0.09 | 0.84 | ∞ | 0.07 | 0.48 | ∞ | 0.05 | 0.37 | ∞ | ∞ |
| 28 | 0.09 | 0.76 | ∞ | 0.07 | 0.43 | ∞ | 0.05 | 0.34 | ∞ | ∞ |

At 64 columns Batched runs at least 1.2× Rotation per pair to p = 20 on AVX-512 (1.20×), 16 on AVX2
(1.66×; 1.02× at 18) and 15 on NEON (1.31×; 0.94× at 16); at p 22–28 it runs 0.34–1.03× on every class.
At one column it wins only to p ≈ 8 (x86) and 7 (NEON), so m* grows with p from 0.2 to 10–30 columns
before the fit's b passes 1/μ and m* is ∞.

## 3. Level evidence

### 3.1 The fastest method by degree, at full threads

Per level with V pairs, the fastest of the four methods, and Rotation's time over Batched's (min–max),
over `levels` and `levels-large` together.

Batched's wins over the levels where both ran, (Rotation ÷ Batched min–max):

| class | p = 7 | p = 8 | p = 9 | p = 10 | p = 11 | p = 12 | p = 13 | p = 14 | p = 15 | p = 16 | p = 17 | p = 18 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| AVX-512, 1 × 40 | 28/46 (0.48–7.10) | 14/20 (0.37–6.16) | 20/28 (0.29–4.40) | 13/26 (0.28–4.18) | 8/11 (0.04–3.91) | 11/24 (0.01–3.35) | 8/15 (0.18–2.79) | 2/13 (0.14–2.80) | 4/30 (0.09–2.07) | 0/3 (0.21–0.51) | 2/16 (0.13–1.37) | 2/18 (0.09–1.14) |
| AVX2, 1 × 40 | 30/46 (0.16–6.11) | 14/20 (0.45–3.95) | 19/28 (0.34–3.66) | 13/26 (0.17–2.96) | 7/11 (0.04–2.09) | 7/24 (0.01–2.00) | 6/15 (0.13–1.90) | 2/13 (0.06–1.44) | 3/30 (0.08–1.22) | 0/3 (0.18–0.49) | 1/16 (0.08–1.15) | 0/18 (0.05–0.83) |
| NEON, 1 × 72 | 33/53 (0.35–3.28) | 14/23 (0.22–2.83) | 15/29 (0.19–2.45) | 14/32 (0.16–2.09) | 6/11 (0.50–1.89) | 5/25 (0.08–1.63) | 4/17 (0.11–1.15) | 4/17 (0.05–1.05) | 0/34 (0.02–0.93) | 0/3 (0.20–0.34) | 0/17 (0.00–0.53) | 0/19 (0.00–0.42) |

At full threads Batched wins half to two thirds of the levels of p 7–13 on x86 (AVX-512 102 of 170,
AVX2 96 of 170; up to 7.1× on the clusters' fine levels, 2.8–3.9× at p 11–13 on the cube's and W3's level
4 at 10⁶) and about half of p 7–11 on NEON (82 of 148, up to 3.3×); at p 12–14 on NEON 13 of 59, at most
1.63×. From p = 15 it wins 8 of 78 levels on AVX-512 (at most 2.07×, all at m̂ ≥ 16.5), 4 of 78 on AVX2
(at most 1.22×) and none of 83 on NEON. Its losses at p ≤ 13 are of two kinds:

- **Few boxes.** Level 2 (64 boxes, m̂ 7.9–9.8) loses at every degree (0.2–0.8×), sub-millisecond, and
  the clusters' coarse levels at m̂ 1.0–1.2 (0.2–0.9×); CH4.0's residual of the few-box level at full
  threads (CH6.2h). The m* tables already exclude the levels of m̂ ≈ 1 from p ≈ 9 (x86) and 7 (NEON).
- **Mid-size levels at higher degree.** Level 3 of the cube and W3 (512 boxes, m̂ 21.1) at p = 15 runs
  0.62–0.76× on AVX-512, while level 4 (4096 boxes, m̂ 28.9) at the same degree runs 2.03–2.07×. The m̂
  of the two are close; the difference is the level call's split at 40 threads (⌈512/40⌉ = 13 targets
  per block: the blocks' columns per table read fall far below m̂). The rule reads no thread count
  (constraint 9).

Classes (16 one-plane class matrices and the transforms, CH2.1d1) ran in the same cases: it is the
fastest of the three on 10 of 261 levels (AVX-512), 17 of 261 (AVX2) and 4 of 290 (NEON), nearly all at
p = 7 on few-box levels, and in total 3.68×, 3.04× and 4.99× the per-level best of Rotation and Batched
(Classes over Batched per level 0.16–5.9×). Auto on Yukawa, as on real and complex k since CH4.0,
chooses between Batched and Rotation only.

### 3.2 One thread

`levels1` (Kathleen AVX-512, locust NEON, one thread): Batched wins every level at p 7–10 of W1 and the
cube (2.2–8.7× on AVX-512, 1.1–3.8× on NEON) and, on AVX-512, the 10⁵ cube's level 3 (512 boxes, m̂
21.1) at p = 15 (1.88×, κD = 1) and p = 18 (1.28×, κD = 10), the same levels that at 40 threads it loses
(0.76× and 0.35×). CH4.0's margins were set
on one thread; Yukawa's levels at full threads need a crossover below the pairs'.

## 4. The rule's constants

Each candidate (margin μ for the m* table from the pair fits, crossover d_b) evaluated on the measured
levels at full threads (84 cases on each Kathleen class, 96 on locust): a level runs Batched where
p ≤ d_b and m̂ ≥ m*(p), else Rotation; its M2L sum against the per-level best of Rotation and Batched
(worst case, geometric mean, total) and against Rotation; the evaluation with Rotation's M2L replaced by
the rule's.

| class | μ | d_b | worst rule ÷ best (case) | gmean | total ÷ best | total ÷ Rotation | evaluation ÷ Rotation |
| --- | ---: | ---: | --- | ---: | ---: | ---: | --- |
| avx512 | 1.15 | 12 | 2.489 (w3-1000000, κD 100, 1e-4) | 1.103 | 1.150 | 0.846 | 0.721–1.013 |
| avx512 | 1.15 | 14 | 1.867 (w3-1000000, κD 1, 1e-6) | 1.048 | 1.070 | 0.788 | 0.721–1.018 |
| avx512 | 1.15 | 16 | 1.442 (w4-cube-1000000, κD 100, 1e-5) | 1.041 | 1.045 | 0.769 | 0.721–1.151 |
| avx512 | 1.2 | 12 | 2.489 (w3-1000000, κD 100, 1e-4) | 1.103 | 1.150 | 0.846 | 0.721–1.013 |
| avx512 | 1.2 | 14 | 1.867 (w3-1000000, κD 1, 1e-6) | 1.048 | 1.070 | 0.788 | 0.721–1.018 |
| avx512 | 1.2 | 16 | 1.442 (w4-cube-1000000, κD 100, 1e-5) | 1.041 | 1.045 | 0.769 | 0.721–1.151 |
| avx512 | 1.45 | 12 | 2.489 (w3-1000000, κD 100, 1e-4) | 1.111 | 1.155 | 0.850 | 0.721–1.013 |
| avx512 | 1.45 | 14 | 1.867 (w3-1000000, κD 1, 1e-6) | 1.055 | 1.073 | 0.790 | 0.721–1.013 |
| avx2 | 1.15 | 12 | 1.808 (w3-1000000, κD 100, 1e-4) | 1.053 | 1.057 | 0.876 | 0.838–1.003 |
| avx2 | 1.15 | 14 | 1.267 (w1-1000000, κD 10, 1e-4) | 1.027 | 1.016 | 0.842 | 0.838–1.002 |
| avx2 | 1.15 | 16 | 1.267 (w1-1000000, κD 10, 1e-4) | 1.027 | 1.016 | 0.842 | 0.838–1.002 |
| avx2 | 1.2 | 12 | 1.808 (w3-1000000, κD 100, 1e-4) | 1.053 | 1.057 | 0.876 | 0.838–1.003 |
| avx2 | 1.2 | 14 | 1.267 (w1-1000000, κD 10, 1e-4) | 1.027 | 1.016 | 0.842 | 0.838–1.002 |
| avx2 | 1.2 | 16 | 1.267 (w1-1000000, κD 10, 1e-4) | 1.027 | 1.016 | 0.842 | 0.838–1.002 |
| avx2 | 1.45 | 12 | 1.808 (w3-1000000, κD 100, 1e-4) | 1.055 | 1.059 | 0.877 | 0.837–1.003 |
| avx2 | 1.45 | 14 | 1.415 (w1-1000000, κD 100, 1e-3) | 1.043 | 1.046 | 0.867 | 0.837–1.002 |
| neon | 1.15 | 12 | 1.316 (w1-100000, κD 100, 1e-3) | 1.019 | 1.011 | 0.906 | 0.706–1.050 |
| neon | 1.15 | 14 | 1.316 (w1-100000, κD 100, 1e-3) | 1.017 | 1.008 | 0.904 | 0.706–1.050 |
| neon | 1.15 | 16 | 1.316 (w1-100000, κD 100, 1e-3) | 1.017 | 1.008 | 0.904 | 0.706–1.050 |
| neon | 1.2 | 12 | 1.225 (w1-100000, κD 100, 1e-3) | 1.020 | 1.012 | 0.907 | 0.706–1.036 |
| neon | 1.2 | 14 | 1.225 (w1-100000, κD 100, 1e-3) | 1.020 | 1.012 | 0.907 | 0.706–1.036 |
| neon | 1.2 | 16 | 1.225 (w1-100000, κD 100, 1e-3) | 1.020 | 1.012 | 0.907 | 0.706–1.036 |
| neon | 1.45 | 12 | 1.184 (w1-100000, κD 10, 1e-3) | 1.017 | 1.010 | 0.905 | 0.706–1.020 |
| neon | 1.45 | 14 | 1.184 (w1-100000, κD 10, 1e-3) | 1.017 | 1.010 | 0.905 | 0.706–1.020 |

Chosen (b825c757):

| class | margin μ | crossover d_b | m* for p = 0, …, d_b |
| --- | ---: | ---: | --- |
| AVX-512 | 1.2 | 14 | 0.3 0.3 0.3 0.3 0.5 0.7 0.8 0.9 1.2 1.5 2.1 2.9 3.7 4.6 7.9 |
| AVX2 | 1.2 | 14 | 0.2 0.2 0.2 0.2 0.4 0.6 0.8 1.0 1.1 1.5 2.6 8.0 11.5 13.4 26.5 |
| NEON (and the scalar kernel's table) | 1.45 | 12 | 0.3 0.3 0.3 0.3 0.5 0.7 1.1 1.3 2.4 3.0 4.4 7.0 21.7 |
| scalar | – | 10 | NEON's |

m* is the pair fit's at μ, rounded up to 0.1, never falling with p, p < 3 at p = 3's value; 64 beyond the
table. The scalar kernel is unmeasured and kept below every measured crossover.

- **x86: CH4.0's one-plane margin, crossover 14.** μ 1.15 and 1.2 choose alike on every level measured.
  Crossover 16 takes p = 15 at m̂ ≥ 10.7 and with it the mid-size levels of §3.1: one case's evaluation
  1.151× Rotation's (W3 at 10⁵, κD = 1, 10⁻⁶: level 3 at p = 15, m̂ 21.1, 0.71×). At 14: total M2L 0.788× Rotation's on
  AVX-512 and 0.842× on AVX2, every evaluation within 1.018× of Rotation's (0.72–1.02).
- **NEON: margin 1.45, above CH4.0's 1.15, crossover 12.** At 1.15 the few-box levels of W1 at 10⁵,
  κD = 100 (p 9–10, m̂ 2.9–4.9: 0.71–0.82×) run Batched, and that case's evaluation is 1.050× Rotation's;
  at 1.45 the largest is 1.020× with the same total (0.905× Rotation's M2L). The pair fit has m* = 21.7
  at p = 12 and ∞ beyond, so the crossover is the pairs' own.
- **The cost of reading no thread count.** On one thread (§3.2) the rule leaves the AVX-512 cube's p = 15
  and 18 levels to Rotation (rule ÷ best 1.80 and 1.26 on those two cases; every other one-thread case
  within 1.003); NEON's one-thread cases within 1.004 but W1 at κD = 100 (1.169: two p = 10 levels
  below m*(10) = 3.0 that Batched runs 1.11× and 1.25× faster).
- **The largest misses against the per-level best at full threads** (the `sweep` stage's 1.10 bound,
  §5): AVX-512 1.867 (W3 at 10⁶, κD = 1, 10⁻⁶: level 4 at p = 15, m̂ 28.9, 2.07× by Batched, left to
  Rotation by the crossover); AVX2 1.267 (W1 at 10⁶, κD = 10, 10⁻⁴: levels 4–6 at p = 11, m̂ 2.9–3.0,
  1.19–1.29× by Batched, below m*(11) = 8.0; level 2 at p = 10, m̂ 7.9, taken at 0.43×); NEON 1.184 (W1 at
  10⁵, κD = 10, 10⁻³, p = 8: levels 2–3, m̂ 7.9 and 4.9, taken at 0.31× and 0.75×, the few-box kind of
  §3.1). Each is the rule's shape, a crossover and a column threshold per degree, against a level
  time that also follows the box count and the threads.

## 5. The sweep: Auto at its constants

`sweep` (Kathleen 687088: 10⁵ and, `sweep-large`, 10⁶ at ε 10⁻³–10⁻⁶ with AVX-512 and AVX2; locust batch
5: the same at 10⁵ and 10⁶ with NEON): `--m2l auto` and `--m2l sweep` (Auto with no crossover), each in
launches of its own, forward and reversed; `ch2-1d3a-tables.py sweep` against the `levels` outputs of
the same cases.

- **Auto runs the rule.** On every level with V pairs of the 216 cases (84 AVX-512: 36 at 10⁵ and 48 at
  10⁶; 48 AVX2, the 10⁶ grid only, `--p2p avx2` having run no 10⁵ sweep; 84 NEON)
  the M2L Auto ran is the tables script's mirror of the constants (p ≤ d_b and m̂ ≥ m*(p)); level 2 at
  κD = 100 is pruned (no call) and left out.
- **Against the per-level best of other launches.** Auto's M2L sum over the per-level best of Rotation
  and Batched in the `levels` launches: above 1.10 on 27 of 84 cases (AVX-512), 15 of 48 (AVX2) and 6 of
  84 (NEON); largest 1.838 (AVX-512, W3 at 10⁶, κD = 1, 10⁻⁶: §4's p = 15 level), 1.278 (NEON, W1 at 10⁵,
  κD = 10, 10⁻³: §4's few-box levels). This comparison crosses launches: where Auto ran only Rotation,
  the same method in the two launches differs by 0.82–1.15× on Kathleen and 0.93–1.08× on locust, so the
  1.10 bound of CH3.2d and CH4.0 is inside the noise here. The bound's reading on the same launches is
  §4's (worst 1.867, 1.267 and 1.184, each named there), the time in launches of one job §7's.
- **The leaf level.** On the cases where the finest level's m̂ falls below m* (W4's cube at 10⁶, κD = 1,
  10⁻⁵: m̂ 3.48 at p = 12, m* 3.7), the V rule prices the level's pairs at Batched's cost
  (`v_crossover` of the cheapest M2L Auto may run there, as for real k) and keeps them (116,074 pairs)
  where Rotation's own rule converts all but 120 to near pairs; Auto then runs them on Rotation, 31 ms,
  against Rotation's 0.3 ms M2L and 54 ms more P2P. The evaluation is Auto's 0.65 s, Batched's 0.72 s,
  Rotation's 0.82 s: the level comparison of §4 does not see the near field, the evaluation does.
- **Auto with no crossover** (`sweep`) over Auto: geometric mean 1.43 (0.84–3.77) on Kathleen, 1.27
  (0.87–2.88) on locust, the levels of p 15–21 that Batched loses at full threads.
- Auto's evaluation over Rotation's (other launches): geometric mean 0.940 (0.694–1.093) on Kathleen,
  0.933 (0.708–1.071) on locust.

## 6. Accuracy

### 6.1 CH2.1b's 114 cases

`accuracy` (Kathleen 687088): W1, W3, W4's four distributions at 10⁵, κD 10⁻²–10³, ε 10⁻³, 10⁻⁶, 10⁻⁸
(108) and W3 at 10⁶ at 10⁻⁶ (6), `--m2l rotation,auto` in one launch, 1 × 40.

- Within ε on all 114 (Auto's largest 0.267 ε).
- Auto runs Batched on some level in 36; on the other 78 its checksum is Rotation's bit for bit.
- Auto's error over Rotation's (the larger of φ's and ∇φ's): 0.998–1.205; the largest at errors far
  below ε (W4's Plummer sphere at κD = 1000, 10⁻³: Auto's error below 10⁻³ ε), every case above 1.03 at
  ≤ 0.02 ε. Batched is Dense to rounding (CH2.1d1), so the errors move by the rounding at the level of
  the pairs that run there.

On the other classes, from the timing launches (§5, §7): NEON's 114 cases (locust `time`) within ε, at
most 0.274 ε, Auto's error 1.000–1.244× Rotation's; at 10⁶ NEON at most 0.247 ε (1.000–1.068×) and
AVX2 at most 0.212 ε (1.000–1.121×).

### 6.2 The worst cases

`worst` (Kathleen 687089): `helmholtz_boxes --m2l defaults` on CH2.3d2's trees (W1 at 10⁵ with 16 points
per leaf; W2 at n = 10⁵ with the cap at 10× and 100×), κD = 3, 30, 100, 300, 1000, the constant
density, D1's six ε (90 cases), against CH2.1d2b's `defaults` rows of the same files (Auto = Rotation
on Yukawa then).

- Within ε on all 90 (§9.1); the largest worst box 70.51 ε, as before (70.5 ε; CH2.3d2's 86.5 ε bound).
- §9.1's error moved by more than 1 % on 9 of 90, by 1.010–1.061, all at 10⁻³ and 10⁻⁴ where Batched
  runs the W2 trees' coarse levels; the worst box moved on two, by 0.01 and 0.04 ε (0.98 → 0.99 ε,
  4.09 → 4.13 ε).

### 6.3 Real and complex k

`helmholtz_accuracy` built at `main` (c6b8a7f4) and at the branch (859b9805) on the M6, 1 × 2: W4's cube
and clusters at 20,000 points, kD = 10 (real k), 10 + 1i (complex k), 30 with complex charges,
ε = 10⁻³ and 10⁻⁶, `--m2l auto,rotation` with the cost-model near rules: the 24 runs' checksums equal
(6 of them with Batched levels under Auto). The real and complex paths read the same functions as
before (`auto_batched_max_degree`, `auto_batched_min_columns`); only k's kind dispatches to Yukawa's.

## 7. Time

Auto against Rotation in launches of one job, one setting per launch, forward then reversed, the mean
of the four evaluations per setting (`ch2-1d3a-tables.py time`).

### 7.1 CH2.1b's 114 cases (10⁵ points, and W3 at 10⁶ at 10⁻⁶)

`time` (Kathleen 687089, node-c11b-003, AVX-512, 1 × 40; locust batch 5, 1 × 72):

| machine | cases | Auto ÷ Rotation: geometric mean (range) | 10⁻³ | 10⁻⁶ | 10⁻⁸ | above 1.05 |
| --- | ---: | --- | --- | --- | --- | ---: |
| Kathleen, AVX-512 | 114 | 0.983 (0.855–1.102) | 0.960 (0.855–1.059) | 0.995 (0.875–1.102) | 0.991 (0.911–1.096) | 10 |
| locust, NEON | 114 | 0.972 (0.741–1.075) | 0.918 (0.741–1.075) | 0.997 (0.972–1.009) | 1.000 (0.979–1.055) | 5 |

At 10⁻⁶ and 10⁻⁸ the term's degrees (15–32) are above every crossover, so Auto is Rotation on nearly
every case; on Kathleen the 78 cases where Auto runs only Rotation spread 0.875–1.102 (geometric mean
0.993), the noise of these 0.04–0.5 s evaluations there, and nine of its ten cases above 1.05 are of
them; the tenth, W1 at κD = 100, 10⁻³ (Batched on levels 3–4), is 1.059. On locust the five are four
Batched cases at 10⁻³ of 22–67 ms (W1 and W4's sphere at κD = 10, 1.050 and 1.054; W4's Plummer sphere
at κD = 100 and 1000, 1.061 and 1.075: their few-box levels at 72 threads, §3.1) and one Rotation case
at 10⁻⁸ (1.055).

### 7.2 At 10⁶ points, where Batched runs

`sweep` with `SWEEP_METHODS="auto rotation"` (Kathleen 687098, node-c11a-053: AVX-512 and `--p2p avx2`;
locust batch 6): W1, W3, W4's cube and clusters at 10⁶, κD = 1, 10, 100, ε = 10⁻³, 10⁻⁴, 10⁻⁵.

| machine | cases | Auto ÷ Rotation: geometric mean (range) | 10⁻³ | 10⁻⁴ | 10⁻⁵ | above 1.05 | largest spread |
| --- | ---: | --- | --- | --- | --- | ---: | ---: |
| Kathleen, AVX-512 | 36 | 0.869 (0.696–1.048) | 0.851 (0.709–0.958) | 0.837 (0.696–1.023) | 0.922 (0.712–1.048) | 0 | 1.12 |
| Kathleen, AVX2 | 36 | 0.945 (0.819–1.059) | 0.926 (0.819–1.019) | 0.936 (0.829–1.059) | 0.975 (0.874–1.039) | 1 | 1.16 |
| locust, NEON | 36 | 0.885 (0.710–1.018) | 0.826 (0.725–0.999) | 0.879 (0.710–1.018) | 0.954 (0.770–1.004) | 0 | 1.02 |

- The one above 1.05: AVX2, W1 at κD = 10, 10⁻⁴ (1.059): Auto runs Batched on level 2 only (64 boxes,
  p = 10, m̂ 7.9, where Batched runs 0.43× Rotation, §4), the few-box level that m̂ does not separate.
- Auto is slower than Rotation (above 1.0) on 4 of 36 cases (AVX-512), 9 (AVX2) and 7 (NEON), at most
  1.048, 1.059, 1.018; 14 of these 20 run Rotation on every level under Auto. Their difference is the V
  rule's: under Auto it prices a level whose p is within the crossover at Batched's cost (the cheapest
  M2L Auto may run there, as for real k since CH4.0) and keeps those pairs, and where the level's m̂
  after the plan falls below m*, Auto runs them on Rotation (§5, the leaf level). The near rules' costs
  on Yukawa are CH2.1d3c's.

## 8. Questions for sign-off

Signed off by the user on 2026-12-03, "Q1-3 as recommended" (PR #291).

1. **Adopt Auto's Batched rule on Yukawa with these constants** (§4): crossover 14 (AVX-512, AVX2) at
   m* from the pairs at μ = 1.2, 12 (NEON) at μ = 1.45, 10 (scalar, NEON's table); no waves under Auto
   on Yukawa until CH2.1d3b. Recommended: yes. It departs from CH4.0's method in two places, both from
   the full-thread level evidence: the crossover below the pairs' (where 40 and 72 threads lose levels
   that one thread wins), and NEON's margin 1.45 in place of 1.15. The alternatives: the pairs'
   crossovers (16–18 x86, 13 NEON; one case's evaluation 1.15× Rotation's on AVX-512), or CH4.0's NEON
   margin 1.15 (one case 1.05× Rotation's, the same total).
2. **The sweep's 1.10 bound** (§5): the misses against the per-level best are named in §4 (the same
   launches) and §5 (across launches, inside their 0.82–1.15× noise on Kathleen). Recommended: accept
   them as named; the time against Rotation (§7) is the measure the rule answers to.
3. **The V rule under Auto** (§7.2): on levels within the crossover it prices pairs at Batched's cost
   even where Auto then runs Rotation (m̂ below m*), up to 1.048× Rotation's evaluation on cases where
   Auto runs only Rotation. Recommended: leave it to CH2.1d3c (the near rules' costs on Yukawa), as an
   Also there; the same holds for real k since CH4.0.
