# Helmholtz CH2.1d2: the exponential M2L for k = iκ

Task: docs/helmholtz/tasks/CH2.1d2.md (roadmap CH2.1d2, the second part of CH2.1d; item 15 of the
priority list, Yukawa on the host; proposal §10 CH2.1, §5.3, §5.5). The code is
`tetraleaf_tables::helmholtz::plane_wave::pair` (its module docs, "Yukawa") and `tetraleaf-exec`'s
plane-wave level call on Yukawa's charge columns. Raw outputs are in
`~/projects/fmm-archive/kathleen/runs/ch2-1d2/` (`accuracy`, `worst`); the tables come from
`tools/helmholtz/tasks/ch2-1d2-tables.py`, the launches from `tools/helmholtz/tasks/ch2-1d2-runs.sh`.

## 0. Summary

- **The path.** With k = iκ, κ_l = 2k̂_l = iκ̂ w_l lies on the imaginary axis, in the first column of
  FMM3D's domains (19 per precision, Im κ to 12π), and every quadrature node is real (type 1:
  λ = √(x² + |κ|²), t = x; type 2 with Re κ = 0: λ = 100x + |κ|, t = √(λ² − |κ|²); real weights). Yukawa's
  real form (CONVENTIONS §3.15) stores M̂^Y = i⁻ⁿ M̂ and L̂^Y = iⁿ L̂ of the same field, so the level
  folds iⁿ into both factor tables (cancelling Pₖ's i⁻ⁿ exactly: no rounding added) and keeps the real
  part of the local. One real multipole plane in per charge column, one real local plane out; the
  waves, shifts and sums stay complex (not halved by their conjugate symmetry; question 3). No
  convention, table format or Laplace path changes; real and complex k's tables hash as `main`'s.
- **Pair evidence: within the stated error on every domain.** Against Yukawa's RCR on every V
  offset and every direction merge and shift gives it, at the resolving degrees, all 19
  imaginary-axis domains at iprec 1–3 (near both corners and at the centre): at most 0.90, 0.75 and
  0.98 of the stated error (bound 3). On 24 of the 171 points (the domains from Im κ = 7π at iprec
  1's and 2's degrees) RCR itself lies farther than the stated error from the direct sum (at κ = 22i,
  p = 40: RCR 1.3·10⁻⁹, the stated error 1.1·10⁻¹⁰, the waves 3.2·10⁻¹¹); there the waves are held to
  the direct sum, as CH4.2a holds the diagonal form to RCR's own error at E's floor (§2).
- **FMM evidence: within ε everywhere; within 1.1× Rotation's errors on 87 of 102.** On CH2.1b's 114
  cases (Kathleen, the library's degrees and pruning) PlaneWave takes waves on 102 (the other 12 have
  every level beyond the tables) and errs at most 0.23 ε (W4's clusters at κD = 1, 10⁻⁶, ∇φ; Rotation's
  largest 0.27 ε); its errors are 0.37× Rotation's by geometric mean (at 10⁻⁸ 0.01–0.04× in the
  near-Laplace range). Not like for like: under PlaneWave the levels with waves run raised degrees
  below 10⁻⁶ (max(p_l, 32) at 10⁻⁸, against Rotation's p_l) and the V rule prices their pairs at the
  waves' cost, so the two settings run different degrees and plans; much of the gain at 10⁻⁸ is the
  degree. Above PLANE_WAVE_RATIO = 1.1 on 15 cases (§3):
  - 1.107–1.156 at 10⁻⁶ for κD ≤ 1 on W1 and W4's clusters, the existing rule's own (iprec 2 at the
    level's degree): real k at kD = 0.01 on the same tree gives 1.047/1.130, Yukawa at κD = 0.01
    1.046/1.130 (the M6);
  - up to 16.1× under damping (κD ≥ 10 on the clustered and Plummer trees; W1 at κD = 10, 10⁻⁶, and
    κD = 100, 10⁻³), where PlaneWave errs at most 0.034 ε and Rotation less still: the damped levels' V
    field is a vanishing part of the output (§3.2).
- **The worst cases.** The constant density on W1 with 16-point leaves and on W2 with its cap at 10×
  and 100× (CH2.3d2's), κD 3–1000, 10⁻⁶ and 10⁻⁸: PlaneWave within ε on all 30 (at most 0.12 ε) and
  within §9.1's box bound (its worst box 6.2 ε, the defaults' 70.5 ε); at 10⁻⁸ 0.002–0.79× the
  defaults' errors but for two, at 10⁻⁶ from 0.004× to 461× (both far below ε) (§4).
- **The main cause.** The rule picks each level's precision from ε (iprec 2 at 10⁻⁶) while Yukawa's degree
  term raises the degrees to the tighter ε_l = ε min(1, e^{c₂ κ a}/max(1, c κ a₀)) (CH2.3d1). Rotation
  then converges to about ε_l and the waves stop at iprec 2's quadrature error. Named iprec 3 at the
  same degrees (the M6): the constant density at κD = 3 and 30, 41.8× and 35.3× → 1.000× and 0.99×;
  W4's Plummer sphere at κD = 10, 100, 1000, 1.78×, 3.75×, 2.54× → 0.96/1.05×, 0.86/1.04×, 0.37/0.83×;
  the clusters at κD = 100, 4.05× → 0.98/1.08×; at κD = 1000 7.46/1.54× → 0.84/1.88× (∇φ worse, at
  10⁻³ ε) (§3.3). The near-Laplace misses are not of this cause (the term does not tighten there), and
  §3.3 ran on the M6's trees (NEON's 128-point leaves), the 114 cases on Kathleen's (256). Question 2 proposes the precision (and the resolving degree) from ε_l on Yukawa as a task of
  its own.

## 1. Setup

- **Pair evidence.** The M6, `cargo test -p tetraleaf-tables --release --test helmholtz
  plane_wave_yukawa -- --include-ignored` (`yukawa_against_rcr_on_every_domain`, 40 s).
- **FMM evidence.** Kathleen, one exclusive node (2 × 20 Cascade Lake cores), `singlenode`, slow nodes
  excluded: job 686893 on node-c11a-083, 2026-12-02 08:52–08:56 (the release build of
  `helmholtz_accuracy` and `helmholtz_boxes` at 39a4e17, then `accuracy`: 37 launches, all exit 0).
  One rank × 40 threads, BLAS threads 1, real charges, gradients, §9.1's samples, Yukawa as `--kd 0
  --kim κ` with D = 1, the library's degrees (the Yukawa term) and pruning (`--pruning default`), the
  V and W/X rules of the cost model; `--m2l rotation,planewave` in one launch (accuracy only, no
  time read).
- **The Laplace-limit comparison.** The M6, `helmholtz_accuracy` on W1 at 10⁵, 10⁻⁶, the same
  settings, `--kd 0.01 --kim 0` and `--kd 0 --kim 0.01` (6 threads; NEON's leaf size, 128).

## 2. Pair evidence

`tetraleaf-tables`' `tests/helmholtz/plane_wave_yukawa.rs`: level 2 of a Yukawa tree with κ₂ = iκ,
the multipole of 13 real point charges (the source box's corners, its centre, four seeded points;
Σ|q| = 1) by `p2m_yukawa`, translated along every V offset and direction by the waves and by RCR,
both locals evaluated by `l2p_yukawa` at the 27 points {−½, 0, ½}³ of the target box; the largest
|Δ| in box widths, twice the level units' r_l φ̃. Degrees `resolved` (base 20, 36, 60 for iprec 1–3,
plus ⌈0.9 |κ|⌉). The worst ratio to the domain's stated error over three points per domain (near
both corners, the centre) and the debug test's five; † where RCR lies above the stated error from
the direct sum and the waves are held to the direct sum instead:

| domain | Im κ | iprec 1: worst, stated | iprec 2 | iprec 3 |
| ---: | --- | --- | --- | --- |
| 1 | [0, 0.02) | 0.69 of 7.7e-05 | 0.29 of 6.7e-08 | 0.53 of 3.3e-11 |
| 24 | [0.02, 0.04) | 0.68 of 7.0e-05 | 0.32 of 6.6e-08 | 0.23 of 7.8e-11 |
| 47 | [0.04, 0.1) | 0.55 of 9.3e-05 | 0.38 of 6.9e-08 | 0.27 of 6.7e-11 |
| 70 | [0.1, 0.2) | 0.57 of 9.1e-05 | 0.47 of 7.2e-08 | 0.46 of 3.6e-11 |
| 93 | [0.2, 0.4) | 0.73 of 4.6e-05 | 0.52 of 9.5e-08 | 0.22 of 7.7e-11 |
| 116 | [0.4, 1) | 0.50 of 3.5e-05 | 0.54 of 8.7e-08 | 0.98 of 1.7e-11 |
| 139 | [1, π/2) | 0.23 of 8.5e-05 | 0.35 of 9.2e-08 | 0.73 of 2.2e-11 |
| 162 | [π/2, π) | 0.34 of 7.5e-05 | 0.33 of 8.3e-08 | 0.21 of 5.7e-11 |
| 185 | [π, 2π) | 0.18 of 6.9e-05 | 0.18 of 6.7e-08 | 0.21 of 7.6e-11 |
| 208 | [2π, 3π) | 0.37 of 7.8e-05 | 0.12 of 9.7e-08 | 0.15 of 5.3e-11 |
| 231 | [3π, 4π) | 0.33 of 3.7e-05 | 0.11 of 7.6e-08 | 0.19 of 7.2e-11 |
| 254 | [4π, 5π) | 0.29 of 1.7e-06 | 0.31 of 9.0e-08 | 0.19 of 6.0e-11 |
| 277 | [5π, 6π) | 0.34 of 6.0e-08 | 0.30 of 6.0e-08 | 0.12 of 6.3e-11 |
| 300 | [6π, 7π) | 0.90 of 5.0e-09 | 0.07 of 5.0e-09 | 0.32 of 9.2e-11 |
| 323 | [7π, 8π) | 0.29† of 1.1e-10 | 0.29 of 1.1e-10 | 0.31 of 9.8e-11 |
| 346 | [8π, 9π) | 0.29† of 4.8e-12 | 0.75 of 4.8e-12 | 0.29 of 4.8e-12 |
| 369 | [9π, 10π) | 0.16† of 2.1e-13 | 0.16† of 2.1e-13 | 0.16 of 2.1e-13 |
| 392 | [10π, 11π) | 0.16† of 9.0e-15 | 0.16† of 9.0e-15 | 0.16 of 9.0e-15 |
| 415 | [11π, 12π) | 0.18† of 3.8e-16 | 0.18† of 3.8e-16 | 0.32 of 3.8e-16 |

The stated errors fall with Im κ from 5π because FMM3D states them in the region's absolute norm,
where the kernel is e^{−|κ| u}/u. RCR's own error there at iprec 1's degree (p = 40 at κ = 22i): 1.3·10⁻⁹,
6·10⁻¹² at p = 60, 1·10⁻¹⁵ at p = 90; the waves' 3.2·10⁻¹¹ at every p from 40 (a diagnostic run, not
kept as a test). At the FMM's own low degrees under strong damping both chains are truncation-bound
and the waves are the closer to the direct sum (κ = 37.5i, iprec 2, p = 18: waves 1.3·10⁻¹⁰, RCR
6.7·10⁻⁹; p = 24: 2.8·10⁻¹³ and 3.0·10⁻⁹).

The waves of a Yukawa multipole represent its field above and below the box within 3× the stated
error against `m2p_yukawa` (`yukawa_waves_represent_the_multipole`).

## 3. FMM evidence: CH2.1b's 114 cases

### 3.1 By κD and ε

PlaneWave's errors over Rotation's (the larger of φ and ∇φ), over the cases with waves:

| κD | ε | cases with waves | ÷ Rotation: geometric mean | largest |
| --- | --- | ---: | ---: | ---: |
| 0.01 | 1e-3 | 6 | 1.004 | 1.025 |
| 0.01 | 1e-6 | 7 | 1.034 | 1.156 |
| 0.01 | 1e-8 | 6 | 0.011 | 0.353 |
| 0.1 | 1e-3 | 6 | 1.004 | 1.025 |
| 0.1 | 1e-6 | 7 | 1.034 | 1.156 |
| 0.1 | 1e-8 | 6 | 0.012 | 0.353 |
| 1 | 1e-3 | 6 | 1.004 | 1.023 |
| 1 | 1e-6 | 7 | 1.057 | 1.156 |
| 1 | 1e-8 | 6 | 0.011 | 0.353 |
| 10 | 1e-3 | 6 | 1.007 | 1.029 |
| 10 | 1e-6 | 7 | 1.107 | 1.739 |
| 10 | 1e-8 | 6 | 0.045 | 0.793 |
| 100 | 1e-3 | 6 | 1.015 | 1.133 |
| 100 | 1e-6 | 7 | 0.778 | 3.510 |
| 100 | 1e-8 | 6 | 0.423 | 1.000 |
| 1000 | 1e-3 | 2 | 1.245 | 1.489 |
| 1000 | 1e-6 | 3 | 3.448 | 16.133 |
| 1000 | 1e-8 | 2 | 1.087 | 2.161 |

Every case of the 114 is within ε under PlaneWave (at most 0.23 ε: W4's clusters at κD = 1, 10⁻⁶,
∇φ; Rotation's largest 0.27 ε, W4's Plummer sphere at κD = 1, 10⁻⁸).

### 3.2 The cases above 1.1

| launch | κD | ε | levels with waves | Rotation φ, ∇φ | PlaneWave φ, ∇φ | ÷ Rotation |
| --- | --- | --- | --- | --- | --- | --- |
| acc-w1-0.01 | 0.01 | 1e-6 | 2:i2,3:i2,4:i2 | 4.02e-08, 8.04e-08 | 4.16e-08, 8.93e-08 | 1.035/**1.111** |
| acc-w1-0.1 | 0.1 | 1e-6 | 2:i2,3:i2,4:i2 | 4.06e-08, 8.04e-08 | 4.21e-08, 8.93e-08 | 1.037/**1.111** |
| acc-w1-1 | 1 | 1e-6 | 2:i2,3:i2,4:i2 | 4.42e-08, 8.04e-08 | 4.79e-08, 8.90e-08 | 1.084/**1.107** |
| acc-w1-10 | 10 | 1e-6 | 2:i2,3:i2,4:i2 | 7.10e-09, 1.26e-08 | 8.76e-09, 1.20e-08 | **1.234**/0.952 |
| acc-w1-100 | 100 | 1e-3 | 2:i2,3:i2,4:i2 | 5.25e-07, 6.25e-07 | 5.73e-07, 7.08e-07 | 1.091/**1.133** |
| acc-w4-clusters-0.01 | 0.01 | 1e-6 | 2–7:i2 | 8.46e-08, 1.99e-07 | 9.55e-08, 2.30e-07 | **1.129**/**1.156** |
| acc-w4-clusters-0.1 | 0.1 | 1e-6 | 2–7:i2 | 8.48e-08, 1.99e-07 | 9.56e-08, 2.30e-07 | **1.127**/**1.156** |
| acc-w4-clusters-1 | 1 | 1e-6 | 2–7:i2 | 8.60e-08, 1.99e-07 | 9.72e-08, 2.30e-07 | **1.130**/**1.156** |
| acc-w4-clusters-100 | 100 | 1e-6 | 2–7:i2 | 2.41e-09, 3.32e-09 | 8.46e-09, 2.81e-09 | **3.510**/0.846 |
| acc-w4-clusters-1000 | 1000 | 1e-6 | 5:i2,6:i2,7:i2 | 1.81e-10, 1.23e-10 | 2.92e-09, 9.28e-10 | **16.133**/**7.545** |
| acc-w4-clusters-1000 | 1000 | 1e-8 | 5:i3,6:i3,7:i3 | 1.93e-12, 1.39e-12 | 4.17e-12, 2.18e-12 | **2.161**/**1.568** |
| acc-w4-plummer-10 | 10 | 1e-6 | 2–7:i2 | 1.38e-08, 4.56e-08 | 2.40e-08, 3.42e-08 | **1.739**/0.750 |
| acc-w4-plummer-100 | 100 | 1e-6 | 2–7:i2 | 3.57e-09, 6.25e-09 | 9.79e-09, 3.14e-09 | **2.742**/0.502 |
| acc-w4-plummer-1000 | 1000 | 1e-3 | 5:i2,6:i2,7:i2 | 7.22e-08, 6.28e-08 | 9.62e-08, 9.35e-08 | **1.332**/**1.489** |
| acc-w4-plummer-1000 | 1000 | 1e-6 | 5:i2,6:i2,7:i2 | 6.61e-10, 5.27e-10 | 1.68e-09, 4.96e-10 | **2.542**/0.941 |

Two kinds:

- **Near Laplace (κD ≤ 1, 10⁻⁶), 1.107–1.156.** The rule's iprec 2 at the level's degree (CH6.1e) on
  these trees. Real k gives the same on W1 (the one tree compared): W1 at 10⁵, 10⁻⁶ on the M6, real k
  at kD = 0.01 1.047/1.130, Yukawa at κD = 0.01 1.046/1.130, Rotation's errors the same digits for
  both. CH6.1e measured the rule within 1.070× on CH3.1c's cases; W1 at 10⁵ with the library's leaf
  size lies above that on either path (W4's clusters on real k not run). Not Yukawa's (question 4).
- **Under damping (κD ≥ 10 on the clustered and Plummer trees; W1 at κD = 10 and 100), 1.13–16.1.**
  Both errors are far below ε (PlaneWave at most 0.034 ε, Rotation less still), and Yukawa's levels
  there are resolved for a field the damping shrinks: the degree rule keeps ε against the constant
  density's field, which damping shrinks by about κ a₀ (CH2.3d1), so on random charges the far
  field's errors are 10–10⁴ below ε. The ratio compares two errors at that floor. The test's cube at
  κD = 300 (`tetraleaf-exec`'s `tests/helmholtz_fmm.rs`, the M6) shows the extreme: its one level with
  waves is the leaf level at κ₃ = 37.5i (domain 415), whose V field is about e⁻⁷⁵ of the near field;
  PlaneWave 9.1·10⁻¹² against Rotation's 9.4·10⁻¹³ at 10⁻⁶ (9.7×; 9.1× at 10⁻³), 0.003× at 10⁻⁸ (the
  level raised). Other damped cubes there: κD = 30, 60, 100, 150 at 10⁻⁶ give 0.89, 0.73, 0.79, 0.33×.

### 3.3 The precision against the term's tolerance

On the M6 (W4 at 10⁵, 6 threads, NEON's leaf size; the 114 cases ran x86's), the same cases under
Rotation, PlaneWave (the rule: iprec 2 at 10⁻⁶) and iprec 3 named on every level with a quadrature
(`--m2l rotation,planewave,planewave:3`), at the same degrees, 10⁻⁶; PlaneWave's errors over
Rotation's, φ/∇φ:

| case | the rule (iprec 2) | iprec 3 |
| --- | --- | --- |
| W1 at 10⁵, 16-point leaves, constant density, κD = 3 | 41.842/1.314 | 1.000/1.016 |
| the same, κD = 30 | 35.311/2.487 | 0.989/1.000 |
| W4's Plummer sphere, κD = 10 | 1.78/0.88 | 0.96/1.05 |
| W4's Plummer sphere, κD = 100 | 3.748/0.647 | 0.864/1.043 |
| W4's Plummer sphere, κD = 1000 | 2.543/0.925 | 0.368/0.827 |
| W4's clusters, κD = 100 | 4.049/0.548 | 0.979/1.084 |
| W4's clusters, κD = 1000 | 7.459/1.538 | 0.844/1.875 |

The near-Laplace 1.107–1.156 (§3.2) is the real path's too and the term's (c κ a₀ ≤ 1 there) is not
its cause; iprec 3 is not tried there.

## 4. The worst cases

Kathleen job 686894 (node-c11a-083, 2026-12-02 08:56–09:11, 15 launches, all exit 0):
`helmholtz_boxes --m2l defaults,planewave` on the constant density, the full reference (N ≤ 200,000),
the library's degrees and pruning; §9.1's errors at the samples, the worst box of the deepest level
over ε (bound 100), PlaneWave's §9.1 errors over the defaults' (on Yukawa the defaults run Rotation on
every level):

| launch | ε | defaults: §9.1 φ, ∇φ | worst box / ε | PlaneWave: §9.1 φ, ∇φ | worst box / ε | ÷ defaults |
| --- | --- | --- | --- | --- | --- | --- |
| worst-w1-100000-n16-3 | 1e-6 | 9.18e-10, 8.53e-08 | 8.9 | 3.84e-08, 1.12e-07 | 4.6 | **41.830**/**1.313** |
| worst-w1-100000-n16-3 | 1e-8 | 1.39e-12, 2.45e-10 | 21.9 | 2.01e-13, 3.79e-12 | 0.1 | 0.145/0.015 |
| worst-w1-100000-n16-30 | 1e-6 | 3.53e-10, 4.91e-08 | 13.6 | 1.25e-08, 1.22e-07 | 3.3 | **35.411**/**2.485** |
| worst-w1-100000-n16-30 | 1e-8 | 1.27e-12, 2.53e-10 | 28.9 | 1.39e-13, 2.30e-11 | 1.6 | 0.109/0.091 |
| worst-w1-100000-n16-100 | 1e-6 | 1.23e-10, 3.63e-08 | 24.0 | 1.31e-10, 2.53e-08 | 4.1 | 1.065/0.697 |
| worst-w1-100000-n16-100 | 1e-8 | 8.97e-13, 1.72e-10 | 34.3 | 3.37e-13, 9.62e-11 | 3.1 | 0.376/0.559 |
| worst-w1-100000-n16-300 | 1e-6 | 6.61e-11, 2.08e-08 | 37.7 | 4.24e-10, 4.06e-08 | 1.5 | **6.415**/**1.952** |
| worst-w1-100000-n16-300 | 1e-8 | 2.02e-13, 8.15e-11 | 70.5 | 3.01e-13, 1.04e-10 | 6.2 | **1.490**/**1.276** |
| worst-w1-100000-n16-1000 | 1e-6 | 9.21e-12, 9.81e-10 | 6.8 | 3.86e-14, 6.52e-12 | 0.0 | 0.004/0.007 |
| worst-w1-100000-n16-1000 | 1e-8 | 2.71e-13, 3.91e-11 | 59.0 | 2.72e-14, 3.00e-12 | 0.0 | 0.100/0.077 |
| worst-w2-100000x10-3 | 1e-6 | 1.08e-09, 6.55e-08 | 7.5 | 2.35e-08, 7.74e-08 | 3.9 | **21.759**/**1.182** |
| worst-w2-100000x10-3 | 1e-8 | 2.64e-12, 5.34e-10 | 11.1 | 1.77e-13, 1.19e-12 | 0.0 | 0.067/0.002 |
| worst-w2-100000x10-30 | 1e-6 | 3.52e-10, 1.98e-08 | 2.4 | 5.52e-09, 2.78e-08 | 1.0 | **15.682**/**1.404** |
| worst-w2-100000x10-30 | 1e-8 | 1.23e-12, 1.32e-10 | 4.1 | 7.45e-14, 3.85e-12 | 0.2 | 0.061/0.029 |
| worst-w2-100000x10-100 | 1e-6 | 9.68e-11, 6.13e-09 | 1.9 | 1.13e-09, 6.71e-09 | 0.3 | **11.674**/1.095 |
| worst-w2-100000x10-100 | 1e-8 | 6.07e-13, 5.17e-11 | 2.1 | 1.18e-13, 6.72e-12 | 0.3 | 0.194/0.130 |
| worst-w2-100000x10-300 | 1e-6 | 1.07e-10, 5.32e-09 | 1.2 | 1.88e-10, 2.62e-09 | 0.1 | **1.757**/0.492 |
| worst-w2-100000x10-300 | 1e-8 | 8.33e-13, 5.75e-11 | 2.1 | 1.23e-13, 8.08e-12 | 0.3 | 0.148/0.141 |
| worst-w2-100000x10-1000 | 1e-6 | 1.80e-12, 5.11e-11 | 0.0 | 8.30e-10, 1.41e-08 | 0.2 | **461.111**/**275.930** |
| worst-w2-100000x10-1000 | 1e-8 | 3.30e-14, 2.00e-12 | 0.3 | 2.59e-14, 1.02e-12 | 0.0 | 0.785/0.510 |
| worst-w2-100000x100-3 | 1e-6 | 8.04e-10, 9.78e-08 | 6.9 | 1.59e-08, 8.45e-08 | 5.6 | **19.776**/0.864 |
| worst-w2-100000x100-3 | 1e-8 | 3.02e-12, 1.15e-09 | 9.6 | 2.08e-13, 2.55e-12 | 0.0 | 0.069/0.002 |
| worst-w2-100000x100-30 | 1e-6 | 3.73e-10, 2.92e-08 | 2.6 | 1.14e-08, 6.20e-08 | 0.7 | **30.563**/**2.123** |
| worst-w2-100000x100-30 | 1e-8 | 1.27e-12, 3.21e-10 | 2.4 | 7.48e-14, 1.15e-11 | 0.1 | 0.059/0.036 |
| worst-w2-100000x100-100 | 1e-6 | 2.06e-10, 1.45e-08 | 1.2 | 6.18e-09, 3.60e-08 | 0.6 | **30.000**/**2.483** |
| worst-w2-100000x100-100 | 1e-8 | 7.73e-13, 1.47e-10 | 1.0 | 1.13e-13, 3.13e-11 | 0.2 | 0.146/0.213 |
| worst-w2-100000x100-300 | 1e-6 | 9.80e-11, 5.57e-09 | 1.4 | 1.58e-10, 2.03e-09 | 0.2 | **1.612**/0.364 |
| worst-w2-100000x100-300 | 1e-8 | 4.13e-13, 7.28e-11 | 0.8 | 2.42e-13, 1.43e-11 | 0.1 | 0.586/0.196 |
| worst-w2-100000x100-1000 | 1e-6 | 2.05e-11, 1.33e-09 | 0.2 | 1.16e-09, 1.98e-08 | 0.4 | **56.585**/**14.887** |
| worst-w2-100000x100-1000 | 1e-8 | 3.14e-14, 1.20e-11 | 0.2 | 1.38e-13, 6.84e-12 | 0.0 | **4.395**/0.570 |

PlaneWave is within ε on every case (at most 1.22·10⁻⁷ at 10⁻⁶: W1@16 at κD = 30, ∇φ) and within the
box bound everywhere (at most 6.2 ε: W1@16 at κD = 300, 10⁻⁸, where the defaults' worst box is
70.5 ε). At 10⁻⁸, where the rule takes iprec 3 at the raised degree, its errors are 0.002–0.79× the
defaults' but for W1@16 at κD = 300 (1.49/1.28) and W2 at 100× at κD = 1000 (4.40/0.57, at
3·10⁻⁶ ε). At 10⁻⁶ the constant density's φ error is 1.6–461× the defaults' on 13 of the 15 cases
(W1@16 at κD = 100 1.07×, at κD = 1000 0.004×; W2 at 10× at κD = 1000 461×), the cause of §3.3: the
term tightens ε_l by up to c κ a₀ (about 430× at κD = 1000), and the defaults' φ error falls with it.
The same caveat as §0's: the two settings run different degrees and plans below 10⁻⁶.

## 5. Questions for sign-off

Signed off 2026-12-02: "Q1-4 as recommended".

1. **Adopt Yukawa's exponential M2L as built**, a named setting (`HelmholtzM2l::PlaneWave`), Auto on
   Yukawa still Rotation (recommended): the pairs within the stated error on every domain the levels
   reach, the FMM within ε on all 114 cases and the 30 worst cases, within the box bound. Or leave it
   out (the roadmap's alternative), Yukawa's PlaneWave refused again.
2. **The ratio on Yukawa: the precision by the term's tolerance, a task of its own.** The acceptance asks
   for PlaneWave within 1.1× Rotation's error; 15 of 102 cases are above (§3.2) and most of the
   constant density's at 10⁻⁶ (§4), all within ε and the box bound. Their main cause is the precision
   chosen from ε under degrees raised to ε_l (§3.3). Recommended: a new task CH2.1d2b, on the list
   before CH2.1d3: on Yukawa each level's precision and resolving degree from ε_l (`YukawaTerm::tolerance`,
   kept at 10⁻⁸ or above, so iprec 3 at max(p_l, 32) below), its pair and FMM evidence on this report's
   cases with the ratio held there, and Auto's rule (CH2.1d3) after it. Alternatives: extend this PR
   with the rule (it changes the raise's single tolerance into one per level, through the builder's and
   the operator's `wave_levels`); or accept the ratio as measured and leave it to CH2.1d3.
3. **The waves stay complex**, twice a real path's wave arithmetic (their conjugate symmetry could
   halve them where Nₖ is even, as §3.14 halves Laplace's): recommended to leave to CH2.1d3, which
   builds it only if Auto would take the waves on Yukawa.
4. **The rule's 1.107–1.156 near Laplace at 10⁻⁶** is real k's too on these trees (§3.2), above
   CH6.1e's 1.070 on CH3.1c's cases. Recommended: a finding recorded in the roadmap's CH2.1d2b line
   (its runs include the real path's ratio on the same trees), no task of its own.
