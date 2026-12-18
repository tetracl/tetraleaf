# Helmholtz CH2.1d2b: Yukawa's precision by the term's tolerance

Task: docs/helmholtz/tasks/CH2.1d2b.md (roadmap CH2.1d2b, added at CH2.1d2, its question 2; item 15 of
the priority list, Yukawa on the host; proposal §10 CH2.1, §3.5, §5.5, §5.3). The code is
`tetraleaf_exec::helmholtz::operator`'s `wave_tolerance` (module docs, "Yukawa"). Raw outputs are in
`~/projects/fmm-archive/kathleen/runs/ch2-1d2b/` (`accuracy`, `worst`, `real`), CH2.1d2's beside them
in `…/ch2-1d2/`; the launches are `tools/helmholtz/tasks/ch2-1d2-runs.sh`'s (CH2.1d2's script, with the
stage `real` added), the tables `tools/helmholtz/tasks/ch2-1d2-tables.py` (`summary`, `accuracy`, `worst`,
and `compare`, added).

## 0. Summary

- **The rule.** Yukawa's degree on level l is the plateau at the term's ε_l = ε min(1, e^{c₂ κ a}/max(1,
  c κ a₀)) (CH2.3d1, CH2.3d2: c = 0.5, c₂ = 0.10). CH2.1d2 chose the waves' precision and resolving
  degree from ε, so where the term tightens (c κ a₀ > 1) Rotation at the same degrees converged to ε_l
  while the waves stopped at iprec 2's error. Each Yukawa level with waves now reads
  ε_l^w = max(ε_l, min(ε, 10⁻⁸)) for its precision (`precision_for_tolerance`), its resolving degree
  (`plane_wave_degree`) and its raise form (`PlaneWaveRaise::resolved`), in the builder's and the
  operator's `wave_levels` alike (one function, `wave_tolerance`, through `WaveSettings::yukawa`).
  Real and complex k, named degrees and rules without a term read ε as before (tests); PlaneWave
  stays a named setting on Yukawa (Auto is Rotation until CH2.1d3).
- **Pair evidence.** Every (κ_l, degree, precision) that the default rule gives a Yukawa level with
  waves on the unit cube, κD 10⁻²–10³, D1's six ε, levels 2–10 (462 levels, 487 distinct chains):
  the waves within RCR's own error from the direct sum at the same degree plus at most 0.03× the
  stated error (bound 3×). The term moves 133 of the 462 levels (to iprec 3 at 28 or 32), at κD ≥ 3
  and 10⁻⁷ ≤ ε ≤ 10⁻⁴, their waves' pair error 0.037× the choice by ε's by geometric mean (§2).
- **FMM evidence, CH2.1b's 114 cases** (Kathleen 686999): within ε on all (at most 0.23 ε, as
  before); PlaneWave over Rotation 0.21× by geometric mean (CH2.1d2: 0.37×), largest 2.16× (16.1×);
  above 1.1× on 9 of 102 (15). Every case of CH2.1d2's damped kind is mended (16.1× → 0.021×,
  3.51× → 0.001×, 2.74× → 0.002×, 1.74× → 0.60×, …). The nine left, each named (§3.2):
  - six near Laplace (κD ≤ 1 at 10⁻⁶, 1.107–1.156), where ε_l = ε: the rule's own, the same on the
    real path on the same trees (§3.3, Kathleen 687001: 1.109–1.156);
  - two at 10⁻³ (W1 at κD = 100, 1.133; W4's Plummer sphere at κD = 1000, 1.489), where the term's
    ε_l stays ≥ 10⁻⁶ and the rule's precision there is iprec 2, at errors 6·10⁻⁴ ε and 10⁻⁴ ε;
  - W4's clusters at κD = 1000, 10⁻⁸ (2.16×, at 4·10⁻⁴ ε): ε_l falls below 10⁻⁸, the tables' floor, and
    the clamp keeps iprec 3 at 32.
- **The worst cases** (Kathleen 687000; the constant density on CH2.3d2's trees, κD 3–1000, now at
  D1's six ε): within ε (at most 0.31 ε) and the box bound (worst box 10.2 ε, the defaults' 70.5 ε) on
  all 90; at 10⁻⁶, where CH2.1d2 had 13 of 15 cases at 1.6–461× the defaults' φ error, all at or below
  0.495×. Above 1.1 on 12 of 90: two at 10⁻⁸ (CH2.1d2's, the clamp) and ten at 10⁻³–10⁻⁵ whose levels
  with ε_l ≥ 10⁻⁶ keep iprec 2 (every level in nine, level 5 of six in the tenth), at 10⁻²–10⁻⁴ ε (§4).

## 1. Setup

- **Pair evidence.** The M6, `cargo test -p tetraleaf-tables --release --test helmholtz --
  --ignored yukawa_pairs_at_the_fmms_degrees` (34 s). The default rule's term and plateau restated
  in the test (this crate cannot depend on tetraleaf-exec; tetraleaf-exec's tests hold the operator to
  the same formula).
- **FMM evidence.** Kathleen, one exclusive node (2 × 20 Cascade Lake cores), `singlenode`, the slow
  nodes excluded: jobs 686999 (`accuracy`), 687000 (`worst`) and 687001 (`real`), 2026-12-02, the
  release build of `helmholtz_accuracy` and `helmholtz_boxes` at a36a4856. One rank × 40 threads, BLAS
  threads 1, real charges, gradients, §9.1's samples, Yukawa as `--kd 0 --kim κ` with D = 1, the
  library's degrees (the Yukawa term) and pruning, the V and W/X rules of the cost model;
  `--m2l rotation,planewave` (`accuracy`, `real`) and `--m2l defaults,planewave` (`worst`) in one
  launch, accuracy only (no time read). CH2.1d2's launches (jobs 686893, 686894) are the "before".
- **The tests' cases** (the M6, opt-level 1): `check_yukawa_term_waves` in tetraleaf-exec's
  `tests/helmholtz_fmm.rs` and `check_yukawa_plane_wave` in tetraleaf-validate's
  `tests/helmholtz_accuracy.rs` (§3.4).

## 2. Pair evidence

The measure of CH2.1d2 §2 (`tetraleaf-tables`' `plane_wave_yukawa.rs`: 13 real charges in the source
box, Σ|q| = 1, every V offset and every direction merge and shift gives it, both locals by
`l2p_yukawa` at the 27 points of the target box, the largest |Δ| in box widths), here against the
direct sum for both chains at the level's degree as the FMM runs it. Per κD and ε: the levels with
waves, those whose precision or degree the term moves (to which), the worst ratio of the waves' error
to RCR's at the degree run, and the worst ratio of the waves' error under the term to under ε:

| κD | ε | levels with waves | moved | precision, p_w (the term's) | waves ÷ RCR at p_w, worst | waves' error, term's ÷ by ε's, largest |
| ---: | --- | ---: | ---: | --- | ---: | ---: |
| 0.01 | 1e-3 | 9 | 0 | – | 1.00 | 1.000 |
| 0.01 | 1e-4 | 9 | 0 | – | 1.00 | 1.000 |
| 0.01 | 1e-5 | 9 | 0 | – | 0.91 | 1.000 |
| 0.01 | 1e-6 | 9 | 0 | – | 0.63 | 1.000 |
| 0.01 | 1e-7 | 9 | 0 | – | 0.27 | 1.000 |
| 0.01 | 1e-8 | 9 | 0 | – | 0.05 | 1.000 |
| 0.1 | 1e-3 | 9 | 0 | – | 1.00 | 1.000 |
| 0.1 | 1e-4 | 9 | 0 | – | 1.00 | 1.000 |
| 0.1 | 1e-5 | 9 | 0 | – | 0.91 | 1.000 |
| 0.1 | 1e-6 | 9 | 0 | – | 0.63 | 1.000 |
| 0.1 | 1e-7 | 9 | 0 | – | 0.27 | 1.000 |
| 0.1 | 1e-8 | 9 | 0 | – | 0.05 | 1.000 |
| 1 | 1e-3 | 9 | 0 | – | 1.00 | 1.000 |
| 1 | 1e-4 | 9 | 0 | – | 1.00 | 1.000 |
| 1 | 1e-5 | 9 | 0 | – | 0.92 | 1.000 |
| 1 | 1e-6 | 9 | 0 | – | 0.66 | 1.000 |
| 1 | 1e-7 | 9 | 0 | – | 0.30 | 1.000 |
| 1 | 1e-8 | 9 | 0 | – | 0.06 | 1.000 |
| 3 | 1e-3 | 9 | 0 | – | 1.00 | 1.000 |
| 3 | 1e-4 | 9 | 0 | – | 1.00 | 1.000 |
| 3 | 1e-5 | 9 | 0 | – | 0.98 | 1.000 |
| 3 | 1e-6 | 9 | 9 | i3 28 | 0.45 | 0.033 |
| 3 | 1e-7 | 9 | 9 | i3 32 | 0.13 | 0.035 |
| 3 | 1e-8 | 9 | 0 | – | 0.13 | 1.000 |
| 10 | 1e-3 | 9 | 0 | – | 1.00 | 1.000 |
| 10 | 1e-4 | 9 | 0 | – | 1.00 | 1.000 |
| 10 | 1e-5 | 9 | 0 | – | 0.95 | 1.000 |
| 10 | 1e-6 | 9 | 9 | i3 28 | 0.51 | 0.048 |
| 10 | 1e-7 | 9 | 9 | i3 32 | 0.15 | 0.035 |
| 10 | 1e-8 | 9 | 0 | – | 0.15 | 1.000 |
| 30 | 1e-3 | 9 | 0 | – | 1.00 | 1.000 |
| 30 | 1e-4 | 9 | 0 | – | 1.00 | 1.000 |
| 30 | 1e-5 | 9 | 7 | i3 28 | 0.94 | 1.000 |
| 30 | 1e-6 | 9 | 9 | i3 28, i3 32 | 0.70 | 0.171 |
| 30 | 1e-7 | 9 | 9 | i3 32 | 0.27 | 0.049 |
| 30 | 1e-8 | 9 | 0 | – | 0.27 | 1.000 |
| 100 | 1e-3 | 9 | 0 | – | 1.00 | 1.000 |
| 100 | 1e-4 | 9 | 0 | – | 0.99 | 1.000 |
| 100 | 1e-5 | 9 | 8 | i3 28 | 0.70 | 1.000 |
| 100 | 1e-6 | 9 | 9 | i3 28, i3 32 | 0.27 | 0.204 |
| 100 | 1e-7 | 9 | 9 | i3 32 | 0.27 | 1.007 |
| 100 | 1e-8 | 9 | 0 | – | 0.27 | 1.000 |
| 300 | 1e-3 | 8 | 0 | – | 1.00 | 1.000 |
| 300 | 1e-4 | 8 | 4 | i3 28 | 0.94 | 1.000 |
| 300 | 1e-5 | 8 | 7 | i3 28, i3 32 | 0.70 | 1.000 |
| 300 | 1e-6 | 8 | 8 | i3 28, i3 32 | 0.27 | 0.556 |
| 300 | 1e-7 | 8 | 8 | i3 32 | 0.27 | 0.194 |
| 300 | 1e-8 | 8 | 0 | – | 0.08 | 1.000 |
| 1000 | 1e-3 | 6 | 0 | – | 0.95 | 1.000 |
| 1000 | 1e-4 | 6 | 5 | i3 28 | 0.70 | 1.000 |
| 1000 | 1e-5 | 6 | 6 | i3 28, i3 32 | 0.27 | 0.062 |
| 1000 | 1e-6 | 6 | 6 | i3 32 | 0.27 | 10.508 |
| 1000 | 1e-7 | 6 | 2 | i3 32 | 0.27 | 1.000 |
| 1000 | 1e-8 | 6 | 0 | – | 0.01 | 1.000 |

The waves add at most 0.03× the stated error to RCR's own error (asserted: 3×), and lie within RCR's
error from the direct sum on every level (÷ RCR ≤ 1.00). The pair measure is the worst corner of a box
in absolute units, so both chains' errors here are truncation-bound and rarely below ε_l; the FMM's
ratio (§3) is the measure that decides. On the 133 levels the term moves, the waves' pair error is
0.037× the choice by ε's by geometric mean (from 3.5·10⁻⁵× to 10.5×), with the raised degree; on a few strongly damped levels (κD =
1000 at 10⁻⁶, level 7, κ = 7.8i) the waves at iprec 2 and p_l happened to lie closer to the direct sum
than at iprec 3 and 32 (7.9·10⁻¹⁰ against 8.3·10⁻⁹), both within RCR's 1.7·10⁻⁷ and 3.3·10⁻⁸ there.

## 3. FMM evidence: CH2.1b's 114 cases

### 3.1 Summary

`ch2-1d2-tables.py summary`: 114 cases, 102 with waves, all within ε (at most 0.23 ε, W4's clusters at
κD = 1, 10⁻⁶, ∇φ, as before); PlaneWave over Rotation largest 2.161, geometric mean 0.206, 9 above 1.1
(CH2.1d2: 16.133, 0.374, 15).

### 3.2 The cases above 1.1, before and after

`ch2-1d2-tables.py compare` (CH2.1d2's launches against this task's): every case above 1.1 in either.
CH2.1d2's runs listed W1's level 2 at κD = 100 as a level with waves; it is pruned (CH2.1d2's
self-review left pruned levels without waves after those runs), so its M2L never ran and the outputs
agree bit for bit.

| launch | ε | before: levels with waves | ÷ Rotation | after: levels with waves | ÷ Rotation |
| --- | --- | --- | --- | --- | --- |
| acc-w1-0.01 | 1e-6 | 2:i2,3:i2,4:i2 | 1.035/**1.111** | 2:i2,3:i2,4:i2 | 1.035/**1.111** |
| acc-w1-0.1 | 1e-6 | 2:i2,3:i2,4:i2 | 1.037/**1.111** | 2:i2,3:i2,4:i2 | 1.037/**1.111** |
| acc-w1-1 | 1e-6 | 2:i2,3:i2,4:i2 | 1.084/**1.107** | 2:i2,3:i2,4:i2 | 1.084/**1.107** |
| acc-w1-10 | 1e-6 | 2:i2,3:i2,4:i2 | **1.234**/0.952 | 2:i3,3:i3,4:i3 | 0.070/0.092 |
| acc-w1-100 | 1e-3 | 2:i2,3:i2,4:i2 | 1.091/**1.133** | 3:i2,4:i2 | 1.091/**1.133** |
| acc-w4-clusters-0.01 | 1e-6 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2 | **1.129**/**1.156** | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2 | **1.129**/**1.156** |
| acc-w4-clusters-0.1 | 1e-6 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2 | **1.127**/**1.156** | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2 | **1.127**/**1.156** |
| acc-w4-clusters-1 | 1e-6 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2 | **1.130**/**1.156** | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2 | **1.130**/**1.156** |
| acc-w4-clusters-100 | 1e-6 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2 | **3.510**/0.846 | 2:i3,3:i3,4:i3,5:i3,6:i3,7:i3 | 0.001/0.001 |
| acc-w4-clusters-1000 | 1e-6 | 5:i2,6:i2,7:i2 | **16.133**/**7.545** | 5:i3,6:i3,7:i3 | 0.021/0.013 |
| acc-w4-clusters-1000 | 1e-8 | 5:i3,6:i3,7:i3 | **2.161**/**1.568** | 5:i3,6:i3,7:i3 | **2.161**/**1.568** |
| acc-w4-plummer-10 | 1e-6 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2 | **1.739**/0.750 | 2:i3,3:i3,4:i3,5:i3,6:i3,7:i3 | 0.599/0.757 |
| acc-w4-plummer-100 | 1e-6 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2 | **2.742**/0.502 | 2:i3,3:i3,4:i3,5:i3,6:i3,7:i3 | 0.002/0.002 |
| acc-w4-plummer-1000 | 1e-3 | 5:i2,6:i2,7:i2 | **1.332**/**1.489** | 5:i2,6:i2,7:i2 | **1.332**/**1.489** |
| acc-w4-plummer-1000 | 1e-6 | 5:i2,6:i2,7:i2 | **2.542**/0.941 | 5:i3,6:i3,7:i3 | 0.002/0.001 |

The causes of the nine left:

- **Near Laplace, 1.107–1.156** (W1 and W4's clusters at κD ≤ 1, 10⁻⁶): c κ a₀ ≤ 1, so ε_l = ε and
  nothing moves (the same bits). The rule's iprec 2 at the level's degree (CH6.1e); the real path
  gives the same ratios on the same trees (§3.3).
- **At 10⁻³, 1.133 and 1.489** (W1 at κD = 100; W4's Plummer sphere at κD = 1000): the term tightens
  ε_l to about 10⁻⁴ (W1, levels 3 and 4: 6.8·10⁻⁵ and 4.0·10⁻⁵), still ≥ 10⁻⁶, where the rule's precision is iprec 2 at the
  level's degree; Rotation at the raised plateau converges further. Both errors lie at 5.7·10⁻⁴ ε and
  9.6·10⁻⁵ ε.
- **W4's clusters at κD = 1000, 10⁻⁸, 2.161/1.568**: the term's ε_l lies below 10⁻⁸ on levels 5–7, the
  tables' floor; the clamp keeps iprec 3 at max(p_l, 32) (the same as CH2.1d2's), while Rotation's
  degrees follow ε_l. PlaneWave errs 4.2·10⁻¹² (4·10⁻⁴ ε).

### 3.3 The real path near Laplace (the roadmap's Also)

Kathleen 687001, real k on the same trees at 10⁻⁶ (`ch2-1d2-tables.py accuracy`):

| launch | workload | κD | ε | levels with waves | Rotation φ, ∇φ | PlaneWave φ, ∇φ | ÷ Rotation |
| --- | --- | --- | --- | --- | --- | --- | --- |
| acc-real-w1-100000-0.01 | W1 (N = 100000) | 0.01 | 1e-6 | 2:i2,3:i2,4:i2 | 4.01e-08, 8.04e-08 | 4.16e-08, 8.93e-08 | 1.037/**1.111** |
| acc-real-w1-100000-0.1 | W1 (N = 100000) | 0.1 | 1e-6 | 2:i2,3:i2,4:i2 | 4.01e-08, 8.04e-08 | 4.31e-08, 8.92e-08 | 1.075/**1.109** |
| acc-real-w1-100000-1 | W1 (N = 100000) | 1 | 1e-6 | 2:i2,3:i2,4:i2 | 3.99e-08, 8.04e-08 | 4.12e-08, 8.98e-08 | 1.033/**1.117** |
| acc-real-w4-clusters-100000-0.01 | W4 clusters (N = 100000) | 0.01 | 1e-6 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2 | 8.46e-08, 1.99e-07 | 9.54e-08, 2.30e-07 | **1.128**/**1.156** |
| acc-real-w4-clusters-100000-0.1 | W4 clusters (N = 100000) | 0.1 | 1e-6 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2 | 8.46e-08, 1.99e-07 | 9.54e-08, 2.30e-07 | **1.128**/**1.156** |
| acc-real-w4-clusters-100000-1 | W4 clusters (N = 100000) | 1 | 1e-6 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2 | 8.49e-08, 1.99e-07 | 9.59e-08, 2.30e-07 | **1.130**/**1.156** |

Real k at kD 0.01–1 errs 1.109–1.156× Rotation's on W1 at 10⁵ and W4's clusters at 10⁵, the same as
Yukawa's (1.107–1.156): the rule's iprec 2 at the level's degree at 10⁻⁶, above CH6.1e's 1.070 on
CH3.1c's cases, on both paths. It is CH6.1e's rule, not Yukawa's (question 3).

### 3.4 The tests' cases

On the M6 (NEON's leaves; ε's precision named at the degrees given stands in for CH2.1d2's rule):

| case | PlaneWave ÷ Rotation, φ/∇φ | ε's precision |
| --- | --- | --- |
| W1 at 3,000 points, κD = 30, 10⁻⁶ (`check_yukawa_plane_wave`) | 0.73/0.90 | 0.96/0.95 |
| W1 at 3,000 points, 16-point leaves, constant density, κD = 3, 10⁻⁶ | 0.55/0.94 | **16.8**/1.10 |
| the clusters, κD = 30, 10⁻⁶, complex charges (`check_yukawa_term_waves`) | 0.25/– | 0.67/– |
| the sphere, κD = 30, 10⁻⁶, 2,000 points | 1.03/1.04 | 0.96/0.86 |

On the sphere the term's waves (iprec 3 at 28 on levels 2–3) err 1.03/1.04× Rotation's, above ε's
precision at the degrees given (0.96/0.86×), both within 1.1×; not diagnosed (a small tree, 2,000
points; Rotation runs the degrees given, the waves the raised ones).
| the cube, κD = 1, 10⁻³ (ε_l = ε) | 1.000/1.000 | – |

## 4. The worst cases

Kathleen job 687000 (2026-12-02 18:01–18:18, 15 launches, all exit 0): `helmholtz_boxes --m2l
defaults,planewave` on the constant density, W1 at 10⁵ with 16-point leaves and W2 at n = 10⁵ with its
cap at 10× and 100× (CH2.3d2's trees), κD 3–1000, at D1's six ε (CH2.1d2 ran 10⁻⁶ and 10⁻⁸; the
waves' tolerance per level moves levels at every ε, so the wider set), the library's degrees and
pruning; §9.1's errors at the samples, the worst box of the deepest level over ε (bound 100),
PlaneWave's §9.1 errors over the defaults' (on Yukawa the defaults run Rotation on every level). Per ε:

| ε | cases | ÷ defaults, geometric mean (larger of φ, ∇φ) | largest | above 1.1 | worst box / ε: defaults | PlaneWave | PlaneWave's largest error / ε |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1e-3 | 15 | 0.987 | 1.356 | 3 | 6.1 | 6.1 | 0.237 |
| 1e-4 | 15 | 0.787 | 1.492 | 4 | 10.2 | 10.2 | 0.312 |
| 1e-5 | 15 | 0.163 | 1.942 | 3 | 17.3 | 10.0 | 0.220 |
| 1e-6 | 15 | 0.012 | 0.495 | 0 | 37.7 | 5.3 | 0.037 |
| 1e-7 | 15 | 0.016 | 0.189 | 0 | 62.5 | 3.2 | 0.003 |
| 1e-8 | 15 | 0.230 | 4.395 | 2 | 70.5 | 6.2 | 0.010 |

PlaneWave lies within ε on all 90 (at most 0.31 ε: W1@16 at κD = 3, 10⁻⁴, ∇φ, with the defaults' the
same) and within the box bound (its worst box 10.2 ε; the defaults' 70.5 ε). At 10⁻⁶, where CH2.1d2
found 13 of 15 cases at 1.6–461× the defaults' φ error, every case now lies at or below 0.495×: the
levels take iprec 3 at 28 or 32, so below 10⁻⁶ PlaneWave runs higher degrees than the defaults' and errs
far less (not like for like; CH2.1d3 weighs the cost). At 10⁻⁸ the two cases above 1.1 are CH2.1d2's,
unchanged (the clamp: W1@16 at κD = 300, 1.49/1.28; W2 at 100× at κD = 1000, 4.40/0.57, PlaneWave's φ
1.38·10⁻¹³, 1.4·10⁻⁵ ε).
The ten at 10⁻³–10⁻⁵ (1.10–1.94) have levels whose ε_l stays ≥ 10⁻⁶, so the rule keeps iprec 2 at the
level's degree, on the constant density's errors of 10⁻²–10⁻⁴ ε. Each case's levels with waves (not
pruned), from the term's ε_l (κ a₀ = √3 κ/2; the plateau at ε_l reproduces every degree the launch
printed, so the formula and the domain are the FMM's), as `level:precision@degree (ε_l^w)`:

| launch | ε | ÷ defaults | levels with waves |
| --- | --- | --- | --- |
| worst-w1-100000-n16-3 | 1e-5 | 1.942/1.020 | 2–6: i2@12 (8.2·10⁻⁶ to 7.7·10⁻⁶) |
| worst-w1-100000-n16-1000 | 1e-4 | 1.300/1.240 | 5: i2@13 (3.5·10⁻⁶); 6: i3@28 (8.9·10⁻⁷) |
| worst-w2-100000x10-3 | 1e-4 | 0.993/1.124 | 2–6: i2@9 (8.2·10⁻⁵ to 7.7·10⁻⁵) |
| worst-w2-100000x10-3 | 1e-5 | 1.446/1.062 | 2–6: i2@12 (8.2·10⁻⁶ to 7.7·10⁻⁶) |
| worst-w2-100000x10-30 | 1e-3 | 1.008/1.190 | 2: i2@8; 3–6: i2@9 (1.5·10⁻⁴ to 8.0·10⁻⁵) |
| worst-w2-100000x10-100 | 1e-3 | 1.082/1.102 | 3: i2@9; 4, 5: i2@10; 6: i2@11 (6.8·10⁻⁵ to 2.6·10⁻⁵) |
| worst-w2-100000x10-100 | 1e-4 | 1.051/1.492 | 2: i2@11; 3: i2@12; 4: i2@13; 5, 6: i2@14 (2.0·10⁻⁵ to 2.6·10⁻⁶) |
| worst-w2-100000x10-300 | 1e-3 | 1.152/1.356 | 3: i2@8; 4: i2@10; 5: i2@11; 6: i2@12 (2.0·10⁻⁴ to 1.2·10⁻⁵) |
| worst-w2-100000x10-300 | 1e-4 | 0.980/1.323 | 3: i2@11; 4: i2@13; 5: i2@14; 6: i2@15 (2.0·10⁻⁵ to 1.2·10⁻⁶) |
| worst-w2-100000x100-3 | 1e-5 | 1.433/1.005 | 2–7: i2@12 (8.2·10⁻⁶ to 7.7·10⁻⁶) |

Nine have every level with waves at iprec 2; W1@16 at κD = 1000, 10⁻⁴ has its level 5 there (ε_l =
3.5·10⁻⁶, κ₅ = 31.25i) beside level 6 at iprec 3, raised. The φ errors lie at 10⁻²–10⁻⁴ ε (W1@16 at κD =
3, 10⁻⁵: 5.65·10⁻⁸ against the defaults' 2.91·10⁻⁸, 5.7·10⁻³ ε): iprec 2's own error showing where the
constant density's field meets it, the same kind as §3.2's two at 10⁻³ (whose levels: W1 at κD = 100,
levels 3 and 4 at ε_l 6.8·10⁻⁵ and 4.0·10⁻⁵; W4's Plummer sphere at κD = 1000, levels 5–7 at iprec 2,
`ch2-1d2-tables.py` reads them from the launch's M2L cell).

Every launch, φ/∇φ (`ch2-1d2-tables.py worst`):

| launch | ε | defaults: §9.1 φ, ∇φ | worst box / ε | PlaneWave: §9.1 φ, ∇φ | worst box / ε | ÷ defaults |
| --- | --- | --- | --- | --- | --- | --- |
| worst-w1-100000-n16-100 | 1e-3 | 4.96e-07, 1.20e-04 | 6.0 | 5.21e-07, 1.26e-04 | 5.8 | 1.050/1.050 |
| worst-w1-100000-n16-100 | 1e-4 | 3.26e-08, 6.67e-06 | 5.2 | 3.27e-08, 6.86e-06 | 5.0 | 1.003/1.028 |
| worst-w1-100000-n16-100 | 1e-5 | 2.59e-09, 7.05e-07 | 17.3 | 1.87e-09, 5.13e-07 | 8.0 | 0.722/0.728 |
| worst-w1-100000-n16-100 | 1e-6 | 1.23e-10, 3.63e-08 | 24.0 | 3.45e-13, 1.06e-10 | 0.1 | 0.003/0.003 |
| worst-w1-100000-n16-100 | 1e-7 | 1.13e-11, 2.88e-09 | 34.4 | 3.45e-13, 1.06e-10 | 0.6 | 0.031/0.037 |
| worst-w1-100000-n16-100 | 1e-8 | 8.97e-13, 1.72e-10 | 34.3 | 3.37e-13, 9.62e-11 | 3.1 | 0.376/0.559 |
| worst-w1-100000-n16-1000 | 1e-3 | 4.91e-10, 4.00e-08 | 0.0 | 2.48e-10, 2.79e-08 | 0.0 | 0.505/0.697 |
| worst-w1-100000-n16-1000 | 1e-4 | 2.20e-10, 1.96e-08 | 0.3 | 2.86e-10, 2.43e-08 | 0.0 | **1.300**/**1.240** |
| worst-w1-100000-n16-1000 | 1e-5 | 2.99e-11, 2.97e-09 | 1.7 | 2.44e-13, 6.55e-11 | 0.0 | 0.008/0.022 |
| worst-w1-100000-n16-1000 | 1e-6 | 9.21e-12, 9.81e-10 | 6.8 | 2.72e-14, 3.00e-12 | 0.0 | 0.003/0.003 |
| worst-w1-100000-n16-1000 | 1e-7 | 2.08e-12, 2.43e-10 | 21.6 | 2.72e-14, 3.00e-12 | 0.0 | 0.013/0.012 |
| worst-w1-100000-n16-1000 | 1e-8 | 2.71e-13, 3.91e-11 | 59.0 | 2.72e-14, 3.00e-12 | 0.0 | 0.100/0.077 |
| worst-w1-100000-n16-3 | 1e-3 | 4.02e-06, 2.19e-04 | 2.6 | 4.00e-06, 2.23e-04 | 2.6 | 0.995/1.018 |
| worst-w1-100000-n16-3 | 1e-4 | 3.37e-07, 3.06e-05 | 6.7 | 3.38e-07, 3.12e-05 | 7.1 | 1.003/1.020 |
| worst-w1-100000-n16-3 | 1e-5 | 2.91e-08, 2.04e-06 | 9.2 | 5.65e-08, 2.08e-06 | 9.0 | **1.942**/1.020 |
| worst-w1-100000-n16-3 | 1e-6 | 9.18e-10, 8.53e-08 | 8.9 | 8.11e-11, 3.73e-08 | 5.3 | 0.088/0.437 |
| worst-w1-100000-n16-3 | 1e-7 | 3.87e-11, 4.88e-09 | 14.8 | 2.01e-13, 3.77e-12 | 0.0 | 0.005/0.001 |
| worst-w1-100000-n16-3 | 1e-8 | 1.39e-12, 2.45e-10 | 21.9 | 2.01e-13, 3.79e-12 | 0.1 | 0.145/0.015 |
| worst-w1-100000-n16-30 | 1e-3 | 1.46e-06, 1.85e-04 | 5.8 | 1.47e-06, 1.91e-04 | 6.1 | 1.007/1.032 |
| worst-w1-100000-n16-30 | 1e-4 | 9.94e-08, 1.38e-05 | 8.1 | 1.05e-07, 1.42e-05 | 7.8 | 1.056/1.029 |
| worst-w1-100000-n16-30 | 1e-5 | 6.10e-09, 7.67e-07 | 8.3 | 5.78e-09, 5.88e-07 | 4.6 | 0.948/0.767 |
| worst-w1-100000-n16-30 | 1e-6 | 3.53e-10, 4.91e-08 | 13.6 | 1.36e-12, 2.56e-10 | 0.0 | 0.004/0.005 |
| worst-w1-100000-n16-30 | 1e-7 | 1.97e-11, 2.92e-09 | 19.9 | 1.39e-13, 2.30e-11 | 0.2 | 0.007/0.008 |
| worst-w1-100000-n16-30 | 1e-8 | 1.27e-12, 2.53e-10 | 28.9 | 1.39e-13, 2.30e-11 | 1.6 | 0.109/0.091 |
| worst-w1-100000-n16-300 | 1e-3 | 7.98e-08, 1.47e-05 | 1.9 | 8.06e-08, 1.49e-05 | 1.8 | 1.010/1.014 |
| worst-w1-100000-n16-300 | 1e-4 | 1.43e-08, 2.75e-06 | 7.9 | 1.47e-08, 2.87e-06 | 6.0 | 1.028/1.044 |
| worst-w1-100000-n16-300 | 1e-5 | 6.34e-10, 1.66e-07 | 15.2 | 3.38e-10, 1.01e-07 | 4.7 | 0.533/0.608 |
| worst-w1-100000-n16-300 | 1e-6 | 6.61e-11, 2.08e-08 | 37.7 | 6.88e-13, 3.37e-10 | 0.3 | 0.010/0.016 |
| worst-w1-100000-n16-300 | 1e-7 | 4.94e-12, 1.79e-09 | 62.5 | 6.89e-13, 3.38e-10 | 3.2 | 0.139/0.189 |
| worst-w1-100000-n16-300 | 1e-8 | 2.02e-13, 8.15e-11 | 70.5 | 3.01e-13, 1.04e-10 | 6.2 | **1.490**/**1.276** |
| worst-w2-100000x10-100 | 1e-3 | 3.68e-07, 2.06e-05 | 0.5 | 3.98e-07, 2.27e-05 | 0.6 | 1.082/**1.102** |
| worst-w2-100000x10-100 | 1e-4 | 2.94e-08, 1.18e-06 | 1.3 | 3.09e-08, 1.76e-06 | 1.1 | 1.051/**1.492** |
| worst-w2-100000x10-100 | 1e-5 | 1.68e-09, 1.02e-07 | 1.4 | 7.28e-10, 7.00e-08 | 0.3 | 0.433/0.686 |
| worst-w2-100000x10-100 | 1e-6 | 9.68e-11, 6.13e-09 | 1.9 | 1.21e-13, 6.52e-12 | 0.0 | 0.001/0.001 |
| worst-w2-100000x10-100 | 1e-7 | 9.34e-12, 5.21e-10 | 2.3 | 1.21e-13, 6.53e-12 | 0.0 | 0.013/0.013 |
| worst-w2-100000x10-100 | 1e-8 | 6.07e-13, 5.17e-11 | 2.1 | 1.18e-13, 6.72e-12 | 0.3 | 0.194/0.130 |
| worst-w2-100000x10-1000 | 1e-3 | 3.14e-09, 1.07e-07 | 0.0 | 1.84e-09, 5.43e-08 | 0.0 | 0.586/0.507 |
| worst-w2-100000x10-1000 | 1e-4 | 6.37e-10, 2.25e-08 | 0.1 | 9.47e-12, 2.07e-10 | 0.0 | 0.015/0.009 |
| worst-w2-100000x10-1000 | 1e-5 | 9.49e-12, 2.24e-10 | 0.0 | 4.74e-14, 1.45e-12 | 0.0 | 0.005/0.006 |
| worst-w2-100000x10-1000 | 1e-6 | 1.80e-12, 5.11e-11 | 0.0 | 1.39e-14, 7.55e-13 | 0.0 | 0.008/0.015 |
| worst-w2-100000x10-1000 | 1e-7 | 2.53e-13, 9.59e-12 | 0.1 | 1.39e-14, 7.55e-13 | 0.0 | 0.055/0.079 |
| worst-w2-100000x10-1000 | 1e-8 | 3.30e-14, 2.00e-12 | 0.3 | 2.59e-14, 1.02e-12 | 0.0 | 0.785/0.510 |
| worst-w2-100000x10-3 | 1e-3 | 4.09e-06, 2.10e-04 | 3.6 | 4.09e-06, 2.15e-04 | 3.6 | 1.000/1.024 |
| worst-w2-100000x10-3 | 1e-4 | 4.27e-07, 2.50e-05 | 4.1 | 4.24e-07, 2.81e-05 | 4.1 | 0.993/**1.124** |
| worst-w2-100000x10-3 | 1e-5 | 2.94e-08, 1.95e-06 | 4.3 | 4.25e-08, 2.07e-06 | 4.2 | **1.446**/1.062 |
| worst-w2-100000x10-3 | 1e-6 | 1.08e-09, 6.55e-08 | 7.5 | 1.22e-10, 3.24e-08 | 1.9 | 0.113/0.495 |
| worst-w2-100000x10-3 | 1e-7 | 6.43e-11, 7.25e-09 | 8.8 | 1.77e-13, 1.18e-12 | 0.0 | 0.003/0.000 |
| worst-w2-100000x10-3 | 1e-8 | 2.64e-12, 5.34e-10 | 11.1 | 1.77e-13, 1.19e-12 | 0.0 | 0.067/0.002 |
| worst-w2-100000x10-30 | 1e-3 | 1.24e-06, 5.04e-05 | 1.0 | 1.25e-06, 6.00e-05 | 1.0 | 1.008/**1.190** |
| worst-w2-100000x10-30 | 1e-4 | 7.49e-08, 4.10e-06 | 0.9 | 7.74e-08, 4.46e-06 | 0.9 | 1.033/1.088 |
| worst-w2-100000x10-30 | 1e-5 | 4.58e-09, 1.73e-07 | 2.0 | 4.34e-09, 1.26e-07 | 0.5 | 0.948/0.728 |
| worst-w2-100000x10-30 | 1e-6 | 3.52e-10, 1.98e-08 | 2.4 | 1.88e-11, 7.53e-10 | 0.0 | 0.053/0.038 |
| worst-w2-100000x10-30 | 1e-7 | 1.77e-11, 1.44e-09 | 2.9 | 7.45e-14, 3.85e-12 | 0.0 | 0.004/0.003 |
| worst-w2-100000x10-30 | 1e-8 | 1.23e-12, 1.32e-10 | 4.1 | 7.45e-14, 3.85e-12 | 0.2 | 0.061/0.029 |
| worst-w2-100000x10-300 | 1e-3 | 6.93e-08, 3.09e-06 | 0.2 | 7.98e-08, 4.19e-06 | 0.2 | **1.152**/**1.356** |
| worst-w2-100000x10-300 | 1e-4 | 1.98e-08, 6.31e-07 | 0.9 | 1.94e-08, 8.35e-07 | 0.8 | 0.980/**1.323** |
| worst-w2-100000x10-300 | 1e-5 | 1.24e-09, 4.83e-08 | 0.6 | 1.57e-10, 6.00e-09 | 0.0 | 0.127/0.124 |
| worst-w2-100000x10-300 | 1e-6 | 1.07e-10, 5.32e-09 | 1.2 | 1.67e-13, 1.31e-11 | 0.0 | 0.002/0.002 |
| worst-w2-100000x10-300 | 1e-7 | 8.95e-12, 5.60e-10 | 1.7 | 1.67e-13, 1.31e-11 | 0.1 | 0.019/0.023 |
| worst-w2-100000x10-300 | 1e-8 | 8.33e-13, 5.75e-11 | 2.1 | 1.23e-13, 8.08e-12 | 0.3 | 0.148/0.141 |
| worst-w2-100000x100-100 | 1e-3 | 3.58e-07, 2.15e-05 | 1.1 | 3.58e-07, 2.15e-05 | 1.1 | 1.000/1.000 |
| worst-w2-100000x100-100 | 1e-4 | 3.35e-08, 1.41e-06 | 1.0 | 3.39e-08, 1.43e-06 | 1.2 | 1.012/1.014 |
| worst-w2-100000x100-100 | 1e-5 | 2.65e-09, 1.10e-07 | 1.2 | 1.78e-10, 3.24e-08 | 0.6 | 0.067/0.295 |
| worst-w2-100000x100-100 | 1e-6 | 2.06e-10, 1.45e-08 | 1.2 | 1.07e-13, 3.00e-11 | 0.0 | 0.001/0.002 |
| worst-w2-100000x100-100 | 1e-7 | 1.44e-11, 1.67e-09 | 1.2 | 1.08e-13, 3.04e-11 | 0.0 | 0.007/0.018 |
| worst-w2-100000x100-100 | 1e-8 | 7.73e-13, 1.47e-10 | 1.0 | 1.13e-13, 3.13e-11 | 0.2 | 0.146/0.213 |
| worst-w2-100000x100-1000 | 1e-3 | 1.43e-08, 9.24e-07 | 0.1 | 1.33e-08, 9.05e-07 | 0.1 | 0.930/0.979 |
| worst-w2-100000x100-1000 | 1e-4 | 1.02e-09, 7.20e-08 | 0.1 | 4.37e-10, 4.51e-08 | 0.1 | 0.428/0.626 |
| worst-w2-100000x100-1000 | 1e-5 | 2.31e-10, 1.35e-08 | 0.2 | 1.06e-13, 4.14e-12 | 0.0 | 0.000/0.000 |
| worst-w2-100000x100-1000 | 1e-6 | 2.05e-11, 1.33e-09 | 0.2 | 1.06e-13, 4.14e-12 | 0.0 | 0.005/0.003 |
| worst-w2-100000x100-1000 | 1e-7 | 3.41e-12, 2.06e-10 | 0.3 | 1.80e-13, 2.09e-11 | 0.1 | 0.053/0.101 |
| worst-w2-100000x100-1000 | 1e-8 | 3.14e-14, 1.20e-11 | 0.2 | 1.38e-13, 6.84e-12 | 0.0 | **4.395**/0.570 |
| worst-w2-100000x100-3 | 1e-3 | 3.35e-06, 2.37e-04 | 6.1 | 3.34e-06, 2.37e-04 | 6.1 | 0.997/1.000 |
| worst-w2-100000x100-3 | 1e-4 | 4.41e-07, 3.04e-05 | 10.2 | 4.37e-07, 3.04e-05 | 10.2 | 0.991/1.000 |
| worst-w2-100000x100-3 | 1e-5 | 2.03e-08, 2.19e-06 | 10.0 | 2.91e-08, 2.20e-06 | 10.0 | **1.433**/1.005 |
| worst-w2-100000x100-3 | 1e-6 | 8.04e-10, 9.78e-08 | 6.9 | 6.82e-11, 3.24e-08 | 4.2 | 0.085/0.331 |
| worst-w2-100000x100-3 | 1e-7 | 6.07e-11, 1.21e-08 | 10.6 | 2.08e-13, 2.39e-12 | 0.0 | 0.003/0.000 |
| worst-w2-100000x100-3 | 1e-8 | 3.02e-12, 1.15e-09 | 9.6 | 2.08e-13, 2.55e-12 | 0.0 | 0.069/0.002 |
| worst-w2-100000x100-30 | 1e-3 | 1.11e-06, 6.14e-05 | 2.4 | 1.11e-06, 6.14e-05 | 2.4 | 1.000/1.000 |
| worst-w2-100000x100-30 | 1e-4 | 6.71e-08, 4.45e-06 | 2.4 | 7.08e-08, 4.46e-06 | 2.4 | 1.055/1.002 |
| worst-w2-100000x100-30 | 1e-5 | 5.75e-09, 2.38e-07 | 1.8 | 4.83e-09, 1.22e-07 | 1.0 | 0.840/0.513 |
| worst-w2-100000x100-30 | 1e-6 | 3.73e-10, 2.92e-08 | 2.6 | 2.08e-12, 9.40e-11 | 0.0 | 0.006/0.003 |
| worst-w2-100000x100-30 | 1e-7 | 1.68e-11, 2.70e-09 | 2.4 | 7.48e-14, 1.15e-11 | 0.0 | 0.004/0.004 |
| worst-w2-100000x100-30 | 1e-8 | 1.27e-12, 3.21e-10 | 2.4 | 7.48e-14, 1.15e-11 | 0.1 | 0.059/0.036 |
| worst-w2-100000x100-300 | 1e-3 | 7.20e-08, 5.23e-06 | 0.3 | 7.15e-08, 5.29e-06 | 0.6 | 0.993/1.011 |
| worst-w2-100000x100-300 | 1e-4 | 1.03e-08, 6.34e-07 | 0.9 | 7.71e-09, 4.49e-07 | 0.6 | 0.749/0.708 |
| worst-w2-100000x100-300 | 1e-5 | 8.66e-10, 4.93e-08 | 1.1 | 1.57e-10, 1.64e-08 | 0.7 | 0.181/0.333 |
| worst-w2-100000x100-300 | 1e-6 | 9.80e-11, 5.57e-09 | 1.4 | 3.21e-13, 2.35e-11 | 0.0 | 0.003/0.004 |
| worst-w2-100000x100-300 | 1e-7 | 8.97e-12, 6.78e-10 | 1.2 | 3.21e-13, 2.35e-11 | 0.1 | 0.036/0.035 |
| worst-w2-100000x100-300 | 1e-8 | 4.13e-13, 7.28e-11 | 0.8 | 2.42e-13, 1.43e-11 | 0.1 | 0.586/0.196 |

## 5. Questions for sign-off

Signed off 2026-12-02: "Q1-3 as recommended".

1. **Adopt the waves' tolerance by the term on Yukawa as built** (recommended): each Yukawa level's
   precision, resolving degree and raise form from ε_l^w = max(ε_l, min(ε, 10⁻⁸)); the 114 cases'
   misses 15 → 9 (largest 16.1× → 2.16×), the constant density at 10⁻⁶ from up to 461× to at most
   0.495× the defaults', within ε and the box bound everywhere. PlaneWave stays a named setting on
   Yukawa; the raised degrees' cost (iprec 3 at 28 and 32 from ε = 10⁻⁴ on damped trees) is CH2.1d3's
   to weigh (an Also there). Or keep ε (CH2.1d2's choice).
2. **The ratio's remaining misses, accepted as named** (recommended): on the 114 cases the six
   near-Laplace ones (question 3), two at 10⁻³ and the clamp at 10⁻⁸; on the constant density ten at
   10⁻³–10⁻⁵ and the two at 10⁻⁸. All lie within ε, at 10⁻²–10⁻⁴ ε, and within the box bound. The ones
   at ε_l ≥ 10⁻⁶ are iprec 2's own error (the rule's precision above 10⁻⁶, CH6.1e), the clamp the
   tables' floor. Alternatives: a task that takes iprec 3 where ε_l lies well below ε above 10⁻⁶ (a
   change to CH6.1e's precision map on Yukawa, with its pair and FMM evidence); or hold the
   acceptance's ratio and leave PlaneWave out of Auto on Yukawa where it misses (CH2.1d3).
3. **The near-Laplace 1.107–1.156 at 10⁻⁶ is the real path's too** (§3.3: real k 1.109–1.156 on the
   same trees), above CH6.1e's 1.070, and Auto on real k takes these waves by default (D8).
   Recommended: a task off the priority list, CH6.1i, to re-check CH6.1e's iprec 2 at 10⁻⁶ near
   Laplace on W1 and W4's clusters at 10⁵ (the pair and FMM evidence of the H6 gate's rule), for its
   own sign-off. Alternative: a finding recorded, no task.
