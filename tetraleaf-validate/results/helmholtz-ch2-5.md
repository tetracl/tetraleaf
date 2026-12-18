# Helmholtz CH2.5: Yukawa against FMM3D

Helmholtz task CH2.5 ([docs/helmholtz/tasks/CH2.5.md](../../docs/helmholtz/tasks/CH2.5.md)); proposal
[docs/design/helmholtz-fmm-proposal.md](../../docs/design/helmholtz-fmm-proposal.md) §10 CH2.5, §9.1, §9.2
(the H2 row) and §8 R12. Measured on 2026-12-03 on Kathleen from branch `tbetcke/h-ch2-5` (commit 7778e3d9).
Each job had one exclusive node (2 × 20 Cascade Lake cores, Xeon Gold 6248, `singlenode`; the slow nodes
c11b-004 and c11b-013 excluded):

| job | node | stage | cases | seconds |
| --- | --- | --- | --- | ---: |
| 687283 | node-c11a-041 | `gate-w1` | W1's sphere at 10⁶ points, κD = 0.1, 1, 3, 10, 30, 100, 300, 1000 | 456 |
| 687284 | node-c11a-042 | `gate-w3` | W3's cube at 10⁶ points, the same κD | 413 |
| 687286 | node-c11a-042 | `worst`, `controls` | W1 at 10⁵ with 16 points per leaf and the constant density, κD = 30, 100, 300, 500, 1000; W1 at 10⁶ with complex charges, κD = 10, 100 | 45 + 104 |

Every job ran `tools/helmholtz/tasks/ch2-5-runs.sh` (through `run.sbatch`), that is `tools/fmm3d/run.sh helmholtz`
with k = iκ (`<workload>@i<κD>`), a release build, rustc 1.99.0 and BLAS threads 1. FMM3D v2.1.0 (commit
`70455e0`, T9's pin) was built with gcc 12.3.0 and `-O3 -march=native` in two variants, `default`
(FAST_KER=OFF) and `fastker` (FAST_KER=ON); its driver is the one of CH4.5. Ours ran on 4 ranks × 10 threads
(CH3.6's split) under the library's defaults (`--settings defaults`: Yukawa's degree rule with CH2.3d2's
term, pruning at θ_D = 0.01, Auto's Yukawa M2L, the V, W and X rules of the cost model), FMM3D on 40
OpenMP threads. Charges are real (Yukawa's real path, §9.1) but in `controls`, which has §9.1's complex
charges. Raw outputs: `fmm-archive/kathleen/ch2-5/` beside the repository (never in it); the M6's smoke run and
`helmholtz_boxes` runs in `fmm-archive/m6/ch2-5/`.

## Summary

- **Our FMM meets ε at every point of the gate.** W1 and W3 at 10⁶ points, eight κD from 0.1 to 1000,
  ε = 10⁻³, 10⁻⁶ and 10⁻⁸: 48 of 48 case × ε points within ε at the 1,000 sampled targets, the largest
  0.123 ε (∇φ, W3 at κD = 1, 10⁻⁶). With the worst-case and control stages, 69 of 69, the largest 0.191 ε
  (W1's constant density at κD = 30, 10⁻³). The all-target errors (the crosscheck) lie within ε wherever
  FMM3D's reference can measure them, the largest 0.115 ε on the gate and 0.198 ε on the constant density. That meets the acceptance: "both codes against
  the same sampled direct sum over κ D on W1 and W3, and the full-target crosscheck".
- **FMM3D in R12's region.** CH1.4's sign-off limits the comparison to κD ≤ 30 at every eps and eps ≥ 10⁻⁶
  beyond. There FMM3D meets 2× its eps at all 84 gate points (random charges), the largest 1.17× (W3 at
  κD = 100, 10⁻⁶), as R12 found (1.68× at most). Outside it, at 10⁻⁸, it misses its eps seven times: at
  κD = 100 and 300 as R12 predicted (up to 15.6×, W3 at κD = 100), and at κD = 1000 on W1 (default, 1.56 eps,
  its worst box 530 eps against an accurate reference), where R12 found every eps met (random complex
  charges at 10⁻⁹ and 10⁻¹²): new, outside the compared region (question 1).
- **New: FMM3D misses inside R12's region on the constant density.** On W1's constant density at 10⁵ points
  (CH2.3d2's worst-box case), FMM3D's ∇φ misses its eps at κD = 30 (4.75× default, 3.07× fastker at 10⁻³)
  and at κD = 100 (5.07× and 4.20× at 10⁻³, 29.1× and 32.7× at 10⁻⁶); its φ stays within eps (at most
  0.80 eps). R12 was measured on random charges only. On this density ∇φ cancels on the sphere, so its norm is
  small; ours meets ε in the same norm (at most 0.191 ε). Question 1.
- **The crosscheck reproduces our own box measure.** Where FMM3D's 10⁻¹² reference is accurate (its own
  error at the samples below ε/100), our worst box is at most 15 ε on the gate's random charges (W1 at
  κD ≤ 1, ∇φ; FMM3D at most 2.3 eps there) and 36.05 ε on the constant density (κD = 300, 10⁻⁶): CH2.1d3c2's own box
  measure against our direct sum at every point gave the same 0.13 / 36.05 ε on that case (Kathleen job
  687210). Both are within §9.1's bound of 100 ε. At κD ≥ 100 with 10⁻⁸ the reference's error (up to
  5.5·10⁻⁹, R12) limits the crosscheck, and it is read as the reference's.
- **CH2.3d2's worst box is not reproduced under today's defaults.** CH2.3d2 recorded 86.5 ε on W1@16's
  constant density at κD = 500, 10⁻⁸. Today's defaults give 0.22 ε there, in the crosscheck on Kathleen
  and in our own box measure on the M6 (the same degrees on both). CH2.1d3b's report already records the
  worst box on these trees falling from 70.51 ε to 36.05 ε when Auto took waves on Yukawa; CH2.3d2's
  "at most 86.5 ε" is superseded under today's defaults (§4).
- **Times, at the same requested ε** (not matched accuracy; §9.2 asks that only of CH4.5 and CH7.6): on
  the gate's 10⁶ points ours (build plus one evaluation) takes 0.60–2.13 s, 0.11–0.72× FMM3D default's call
  and 0.27–0.78× fastker's. On the worst-box case's 10⁵ points our build (0.23–0.38 s) dominates, and ours
  is up to 4.2× default's and 5.5× fastker's.

## 1. Method

As CH3.6 ([helmholtz-ch3-6.md](helmholtz-ch3-6.md) §1), at k = iκ:

- **The problems.** `helmholtz_fmm3d problem` writes each case's points, its one charge vector and its
  1,000 sampled targets. W1 and W3 have no wavelength under Yukawa, so they run at a fixed N: W1's sphere
  at 10⁶ points (`w1:1000000`, CH2.1b's `Workload::W1n`) and W3's cube at 10⁶ (`w3:1000000`). The
  worst-box stage is CH2.3d2's W1@16: W1 at 10⁵ points with 16 points per leaf (`H_LEAF_SIZE=16`, `compare
  --leaf-size 16`) and the constant density.
- **FMM3D.** The driver's `helmholtz` mode with `ZK_RE ZK_IM` = `0 κD`, once per eps under
  `tools/fmm3d/maxrss.py`, at ε = 10⁻³, 10⁻⁶, 10⁻⁸ and, for `default`, at 10⁻¹² (the crosscheck's
  reference, with its full output). The driver checks FMM3D's conventions on two points first (CH1.4).
- **Ours and the measures.** `helmholtz_fmm3d compare --kd 0 --kim κD` runs our FMM at each ε and measures
  both codes against the same f64 direct sum at the samples (`tetraleaf_ref::helmholtz::p2p::direct_sum` at
  k = iκ, × 1/(4π)) with §9.1's relative ℓ2 norms of φ and ∇φ. Each output is then compared with FMM3D's
  10⁻¹² output at every point: the relative ℓ2 errors over all N targets and the worst box of our FMM's
  deepest level (§9.1's box measure, the reference's RMS over all targets).
- **Gated:** ours within ε at the samples. **Compared:** FMM3D in R12's region (CH1.4 report §5, question 2,
  signed off 2026-10-28), within 2× its eps. **Reported:** FMM3D outside the region, both codes' times.
- **The reference's limit.** At κD 50–300, FMM3D's 10⁻¹² is about 10⁻⁸ (R12). The tables mark a case × ε
  "ref-limited" where the reference's own error at the samples exceeds ε/100: a worst box stands up to
  about 200× above the ℓ2 error here (ours 195× on W1@16 at κD = 300, 10⁻⁶), so such a reference can put
  ε or more into a box. Where the mark is set, two runs more accurate than the reference show the
  reference itself: on W1@16 at κD = 300, ours at 10⁻⁸ and FMM3D fastker at 10⁻⁶ and 10⁻⁸ have the same
  all-target ∇φ (1.14·10⁻⁸) and worst box (44.10 and 44.11 ε at 10⁻⁸), and our own measure gives 6.20 ε
  there. Where it is not set, the same case at 10⁻⁶ gives our own measure's 36.05 ε to the digit; that
  case passes the threshold by 1.26× only (the reference's ∇φ error 7.9·10⁻⁹ against 10⁻⁸).

## 2. Within ε: the gate

Each cell is the larger of φ's and ∇φ's relative ℓ2 error at the samples over ε (`ch2-5-tables.py gate`);
bold marks ours above ε, FMM3D above 2 eps in R12's region or above eps outside it.

| workload | κD | ε | ours / ε | FMM3D default / eps | FMM3D fastker / eps | R12 region |
| --- | ---: | --- | ---: | ---: | ---: | --- |
| W1 1e6 | 0.1 | 1e-3 | 0.0469 | 0.169 | 0.0884 | yes |
| W1 1e6 | 0.1 | 1e-6 | 0.0813 | 0.0671 | 0.0632 | yes |
| W1 1e6 | 0.1 | 1e-8 | 0.0319 | 0.00223 | 0.00225 | yes |
| W1 1e6 | 1 | 1e-3 | 0.0469 | 0.17 | 0.0884 | yes |
| W1 1e6 | 1 | 1e-6 | 0.0812 | 0.0695 | 0.0384 | yes |
| W1 1e6 | 1 | 1e-8 | 0.0319 | 0.00197 | 0.00201 | yes |
| W1 1e6 | 3 | 1e-3 | 0.0468 | 0.161 | 0.0828 | yes |
| W1 1e6 | 3 | 1e-6 | 0.0441 | 0.0771 | 0.0385 | yes |
| W1 1e6 | 3 | 1e-8 | 0.0229 | 0.00269 | 0.00267 | yes |
| W1 1e6 | 10 | 1e-3 | 0.0194 | 0.142 | 0.0919 | yes |
| W1 1e6 | 10 | 1e-6 | 0.0107 | 0.0486 | 0.0271 | yes |
| W1 1e6 | 10 | 1e-8 | 0.000235 | 0.00248 | 0.00242 | yes |
| W1 1e6 | 30 | 1e-3 | 0.00769 | 0.144 | 0.0985 | yes |
| W1 1e6 | 30 | 1e-6 | 0.00302 | 0.0652 | 0.0566 | yes |
| W1 1e6 | 30 | 1e-8 | 0.00046 | 0.028 | 0.028 | yes |
| W1 1e6 | 100 | 1e-3 | 0.00212 | 0.149 | 0.0923 | yes |
| W1 1e6 | 100 | 1e-6 | 0.000863 | 0.349 | 0.348 | yes |
| W1 1e6 | 100 | 1e-8 | 0.00023 | **2.01** | **2.01** | no (reported) |
| W1 1e6 | 300 | 1e-3 | 0.000294 | 0.105 | 0.027 | yes |
| W1 1e6 | 300 | 1e-6 | 0.000198 | 0.0542 | 0.0519 | yes |
| W1 1e6 | 300 | 1e-8 | 0.000116 | 0.511 | 0.571 | no (reported) |
| W1 1e6 | 1000 | 1e-3 | 2.08e-06 | 0.0929 | 8.12e-06 | yes |
| W1 1e6 | 1000 | 1e-6 | 9.37e-08 | 0.185 | 6.8e-08 | yes |
| W1 1e6 | 1000 | 1e-8 | 9.37e-06 | **1.56** | 6.8e-06 | no (reported) |
| W3 1e6 | 0.1 | 1e-3 | 0.0623 | 0.192 | 0.179 | yes |
| W3 1e6 | 0.1 | 1e-6 | 0.123 | 0.151 | 0.142 | yes |
| W3 1e6 | 0.1 | 1e-8 | 0.0326 | 0.00334 | 0.00334 | yes |
| W3 1e6 | 1 | 1e-3 | 0.0641 | 0.161 | 0.143 | yes |
| W3 1e6 | 1 | 1e-6 | 0.123 | 0.0787 | 0.0676 | yes |
| W3 1e6 | 1 | 1e-8 | 0.0335 | 0.00353 | 0.00353 | yes |
| W3 1e6 | 3 | 1e-3 | 0.0703 | 0.186 | 0.176 | yes |
| W3 1e6 | 3 | 1e-6 | 0.0777 | 0.0925 | 0.0854 | yes |
| W3 1e6 | 3 | 1e-8 | 0.0205 | 0.003 | 0.003 | yes |
| W3 1e6 | 10 | 1e-3 | 0.0347 | 0.262 | 0.246 | yes |
| W3 1e6 | 10 | 1e-6 | 0.0254 | 0.0876 | 0.0752 | yes |
| W3 1e6 | 10 | 1e-8 | 0.000648 | 0.00561 | 0.00561 | yes |
| W3 1e6 | 30 | 1e-3 | 0.0137 | 0.343 | 0.292 | yes |
| W3 1e6 | 30 | 1e-6 | 0.0124 | 0.205 | 0.199 | yes |
| W3 1e6 | 30 | 1e-8 | 0.00124 | 0.128 | 0.128 | yes |
| W3 1e6 | 100 | 1e-3 | 0.00235 | 0.181 | 0.161 | yes |
| W3 1e6 | 100 | 1e-6 | 1.4e-05 | 1.17 | 1.17 | yes |
| W3 1e6 | 100 | 1e-8 | 0.0014 | **15.6** | **15.6** | no (reported) |
| W3 1e6 | 300 | 1e-3 | 4.52e-05 | 0.0253 | 3.38e-07 | yes |
| W3 1e6 | 300 | 1e-6 | 4.79e-07 | 0.156 | 0.000338 | yes |
| W3 1e6 | 300 | 1e-8 | 4.79e-05 | **2.52** | **2.52** | no (reported) |
| W3 1e6 | 1000 | 1e-3 | 2.59e-09 | 1.06e-10 | 1.06e-10 | yes |
| W3 1e6 | 1000 | 1e-6 | 1.14e-07 | 1.06e-07 | 1.06e-07 | yes |
| W3 1e6 | 1000 | 1e-8 | 1.14e-05 | 1.06e-05 | 1.06e-05 | no (reported) |

Ours within ε: 48 of 48 (largest 0.123 ε). FMM3D in R12's region within 2× eps: 84 of 84 (largest 1.17× eps); outside it the largest 15.6× eps, above eps: 7 (W1 1e6 κD 100 1e-8 default 2.01×; W1 1e6 κD 100 1e-8 fastker 2.01×; W1 1e6 κD 1000 1e-8 default 1.56×; W3 1e6 κD 100 1e-8 default 15.6×; W3 1e6 κD 100 1e-8 fastker 15.6×; W3 1e6 κD 300 1e-8 default 2.52×; W3 1e6 κD 300 1e-8 fastker 2.52×).

## 3. The full-target crosscheck

Per case and ε: the reference's own errors at the samples (φ, ∇φ), the all-target ℓ2 errors over ε and the
worst box over ε, ours and FMM3D default's (fastker's lie in the case files) (`ch2-5-tables.py cross`).

| workload | κD | ε | reference φ, ∇φ | ours all φ, ∇φ / ε | ours worst box φ, ∇φ / ε | FMM3D default all φ, ∇φ / eps | FMM3D default worst box / eps | read |
| --- | ---: | --- | --- | --- | --- | --- | --- | --- |
| W1 1e6 | 0.1 | 1e-3 | 1.21e-14, 4.66e-14 | 0.0352, 0.0482 | 0.89, 1.25 | 0.0949, 0.171 | 1.09, 2.27 | run |
| W1 1e6 | 0.1 | 1e-6 | 1.21e-14, 4.66e-14 | 0.0597, 0.115 | 3.49, 15.04 | 0.0681, 0.0477 | 0.59, 0.91 | run |
| W1 1e6 | 0.1 | 1e-8 | 1.21e-14, 4.66e-14 | 0.0212, 0.073 | 3.55, 14.93 | 0.00142, 0.00246 | 0.05, 0.12 | run |
| W1 1e6 | 1 | 1e-3 | 1.14e-14, 4.77e-14 | 0.0356, 0.0482 | 0.9, 1.25 | 0.0913, 0.172 | 1.03, 2.28 | run |
| W1 1e6 | 1 | 1e-6 | 1.14e-14, 4.77e-14 | 0.0614, 0.115 | 3.52, 15.03 | 0.0594, 0.0698 | 0.68, 1.1 | run |
| W1 1e6 | 1 | 1e-8 | 1.14e-14, 4.77e-14 | 0.0214, 0.073 | 3.59, 14.93 | 0.00167, 0.00234 | 0.07, 0.14 | run |
| W1 1e6 | 3 | 1e-3 | 1.35e-14, 4.80e-14 | 0.0368, 0.0482 | 0.93, 1.25 | 0.0905, 0.165 | 0.89, 2.15 | run |
| W1 1e6 | 3 | 1e-6 | 1.35e-14, 4.80e-14 | 0.0339, 0.0628 | 2.38, 9 | 0.0434, 0.0786 | 0.67, 2.18 | run |
| W1 1e6 | 3 | 1e-8 | 1.35e-14, 4.80e-14 | 0.0134, 0.0474 | 2.54, 9.29 | 0.00272, 0.00262 | 0.06, 0.09 | run |
| W1 1e6 | 10 | 1e-3 | 1.26e-14, 4.59e-14 | 0.0156, 0.0208 | 0.52, 0.6 | 0.0991, 0.142 | 0.92, 1.6 | run |
| W1 1e6 | 10 | 1e-6 | 1.26e-14, 4.59e-14 | 0.00861, 0.0157 | 0.76, 1.5 | 0.0357, 0.051 | 0.54, 1.39 | run |
| W1 1e6 | 10 | 1e-8 | 1.26e-14, 4.59e-14 | 0.000145, 0.000295 | 0.01, 0.04 | 0.00307, 0.0028 | 0.25, 0.13 | run |
| W1 1e6 | 30 | 1e-3 | 2.14e-13, 1.64e-13 | 0.00585, 0.00895 | 0.14, 0.27 | 0.111, 0.143 | 1.1, 1.78 | run |
| W1 1e6 | 30 | 1e-6 | 2.14e-13, 1.64e-13 | 0.0029, 0.00483 | 0.29, 0.63 | 0.0585, 0.066 | 2.08, 1.64 | run |
| W1 1e6 | 30 | 1e-8 | 2.14e-13, 1.64e-13 | 0.000183, 0.000405 | 0.03, 0.09 | 0.0331, 0.0134 | 2.37, 0.76 | run |
| W1 1e6 | 100 | 1e-3 | 3.51e-11, 7.34e-12 | 0.00162, 0.00213 | 0.06, 0.08 | 0.124, 0.151 | 2.15, 2.05 | run |
| W1 1e6 | 100 | 1e-6 | 3.51e-11, 7.34e-12 | 0.00101, 0.00177 | 0.19, 0.33 | 0.253, 0.0741 | 7.79, 1.98 | run |
| W1 1e6 | 100 | 1e-8 | 3.51e-11, 7.34e-12 | 0.00302, 0.000882 | 0.13, 0.1 | 1.64, 0.621 | 151.64, 40.75 | run |
| W1 1e6 | 300 | 1e-3 | 6.41e-10, 4.16e-10 | 0.000257, 0.000414 | 0.02, 0.03 | 0.0824, 0.109 | 1.3, 1.62 | run |
| W1 1e6 | 300 | 1e-6 | 6.41e-10, 4.16e-10 | 0.00112, 0.000878 | 0.16, 0.13 | 0.06, 0.0606 | 5.21, 4.01 | run |
| W1 1e6 | 300 | 1e-8 | 6.41e-10, 4.16e-10 | 0.108, 0.0681 | 17.72, 9.52 | 0.554, 0.247 | 24.34, 22.39 | ref-limited |
| W1 1e6 | 1000 | 1e-3 | 5.17e-14, 6.80e-14 | 3.56e-06, 3.61e-06 | 0, 0 | 0.0937, 0.0683 | 2, 1.25 | run |
| W1 1e6 | 1000 | 1e-6 | 5.17e-14, 6.80e-14 | 9.15e-08, 1.13e-07 | 0, 0 | 0.242, 0.162 | 20.48, 12.79 | run |
| W1 1e6 | 1000 | 1e-8 | 5.17e-14, 6.80e-14 | 9.15e-06, 1.13e-05 | 0, 0 | 3.01, 2.2 | 529.63, 331.9 | run |
| W3 1e6 | 0.1 | 1e-3 | 1.73e-14, 9.73e-14 | 0.0627, 0.00945 | 1.06, 0.2 | 0.192, 0.026 | 2.87, 0.27 | run |
| W3 1e6 | 0.1 | 1e-6 | 1.73e-14, 9.73e-14 | 0.104, 0.026 | 4.54, 1.04 | 0.151, 0.0149 | 1.67, 0.27 | run |
| W3 1e6 | 0.1 | 1e-8 | 1.73e-14, 9.73e-14 | 0.0351, 0.00738 | 3.89, 0.58 | 0.00331, 0.000752 | 0.1, 0.02 | run |
| W3 1e6 | 1 | 1e-3 | 1.52e-14, 9.65e-14 | 0.0645, 0.00944 | 1.1, 0.2 | 0.164, 0.0246 | 1.82, 0.26 | run |
| W3 1e6 | 1 | 1e-6 | 1.52e-14, 9.65e-14 | 0.11, 0.026 | 4.67, 1.06 | 0.0755, 0.0209 | 1.29, 0.56 | run |
| W3 1e6 | 1 | 1e-8 | 1.52e-14, 9.65e-14 | 0.0362, 0.00738 | 4.01, 0.58 | 0.00333, 0.000653 | 0.1, 0.02 | run |
| W3 1e6 | 3 | 1e-3 | 2.01e-14, 9.30e-14 | 0.0709, 0.00938 | 1.22, 0.2 | 0.186, 0.0213 | 2.15, 0.21 | run |
| W3 1e6 | 3 | 1e-6 | 2.01e-14, 9.30e-14 | 0.061, 0.0153 | 3.5, 0.82 | 0.0964, 0.0196 | 1.71, 0.5 | run |
| W3 1e6 | 3 | 1e-8 | 2.01e-14, 9.30e-14 | 0.0266, 0.00495 | 3.46, 0.52 | 0.00279, 0.000712 | 0.11, 0.02 | run |
| W3 1e6 | 10 | 1e-3 | 1.99e-14, 9.69e-14 | 0.0343, 0.00391 | 0.91, 0.08 | 0.268, 0.0219 | 3.24, 0.21 | run |
| W3 1e6 | 10 | 1e-6 | 1.99e-14, 9.69e-14 | 0.0225, 0.00464 | 1.41, 0.34 | 0.0893, 0.0127 | 2.09, 0.32 | run |
| W3 1e6 | 10 | 1e-8 | 1.99e-14, 9.69e-14 | 0.000477, 0.000245 | 0.06, 0.1 | 0.00546, 0.000902 | 0.46, 0.06 | run |
| W3 1e6 | 30 | 1e-3 | 3.36e-13, 2.91e-13 | 0.0136, 0.00137 | 0.38, 0.04 | 0.325, 0.0215 | 3.89, 0.24 | run |
| W3 1e6 | 30 | 1e-6 | 3.36e-13, 2.91e-13 | 0.012, 0.00126 | 1.02, 0.09 | 0.192, 0.0192 | 7.9, 0.48 | run |
| W3 1e6 | 30 | 1e-8 | 3.36e-13, 2.91e-13 | 0.00139, 0.000339 | 0.18, 0.1 | 0.125, 0.00921 | 10.88, 0.64 | run |
| W3 1e6 | 100 | 1e-3 | 3.60e-10, 4.23e-11 | 0.00207, 0.000198 | 0.13, 0.02 | 0.17, 0.00885 | 2.29, 0.15 | run |
| W3 1e6 | 100 | 1e-6 | 3.60e-10, 4.23e-11 | 0.000251, 9.41e-06 | 0.01, 0 | 1.14, 0.0326 | 28.74, 0.87 | run |
| W3 1e6 | 100 | 1e-8 | 3.60e-10, 4.23e-11 | 0.0251, 0.000941 | 1.11, 0.1 | 12.3, 0.562 | 733.03, 26.86 | ref-limited |
| W3 1e6 | 300 | 1e-3 | 5.50e-09, 1.44e-09 | 6.7e-05, 7.32e-06 | 0.01, 0 | 0.0215, 0.00107 | 0.41, 0.02 | run |
| W3 1e6 | 300 | 1e-6 | 5.50e-09, 1.44e-09 | 0.00431, 0.000326 | 0.69, 0.04 | 0.185, 0.0211 | 14.12, 1.3 | run |
| W3 1e6 | 300 | 1e-8 | 5.50e-09, 1.44e-09 | 0.431, 0.0326 | 69.04, 4.26 | 2.91, 0.137 | 170.48, 7.27 | ref-limited |
| W3 1e6 | 1000 | 1e-3 | 8.00e-14, 1.06e-13 | 1.19e-08, 2.4e-09 | 0, 0 | 6.58e-13, 1.43e-13 | 0, 0 | run |
| W3 1e6 | 1000 | 1e-6 | 8.00e-14, 1.06e-13 | 5.28e-07, 1.9e-06 | 0, 0 | 6.58e-10, 1.43e-10 | 0, 0 | run |
| W3 1e6 | 1000 | 1e-8 | 8.00e-14, 1.06e-13 | 5.28e-05, 0.00019 | 0.03, 0.1 | 0, 0 | 0, 0 | run |

Where the reference is not limiting, the worst box: ours at most 15 ε, FMM3D default at most 530 eps.

Our worst boxes on random charges stand highest at κD ≤ 3 (W1: 9–15 ε in ∇φ at 10⁻⁶ and 10⁻⁸; W3: 3.5–4.7 ε
in φ), the near-Laplace trees on the plateau degrees, where FMM3D's stand at 0.05–2.9 eps: ours are more
concentrated, as CH3.6 found on real k, and within the bound. Where FMM3D misses its eps outside R12's
region, its worst boxes reach 152 eps (W1 at κD = 100, 10⁻⁸) and 530 eps (W1 at κD = 1000, 10⁻⁸, where its
sampled error is 1.56 eps).

## 4. The worst case and the controls

**W1@16 with the constant density** (CH2.3d2's worst box, `worst`) and **W1 at 10⁶ with complex charges**
(`controls`). The gate's table:

| workload | κD | ε | ours / ε | FMM3D default / eps | FMM3D fastker / eps | R12 region |
| --- | ---: | --- | ---: | ---: | ---: | --- |
| W1 1e6 (complex q) | 10 | 1e-3 | 0.0198 | 0.143 | 0.0893 | yes |
| W1 1e6 (complex q) | 10 | 1e-6 | 0.0116 | 0.0481 | 0.0266 | yes |
| W1 1e6 (complex q) | 10 | 1e-8 | 0.000239 | 0.00254 | 0.00251 | yes |
| W1 1e6 (complex q) | 100 | 1e-3 | 0.00198 | 0.149 | 0.0925 | yes |
| W1 1e6 (complex q) | 100 | 1e-6 | 0.00113 | 0.296 | 0.294 | yes |
| W1 1e6 (complex q) | 100 | 1e-8 | 0.000224 | **1.77** | **1.77** | no (reported) |
| W1 1e5 (constant, 16/leaf) | 30 | 1e-3 | 0.191 | **4.75** | **3.07** | yes |
| W1 1e5 (constant, 16/leaf) | 30 | 1e-6 | 0.049 | 1.42 | 0.699 | yes |
| W1 1e5 (constant, 16/leaf) | 30 | 1e-8 | 0.0023 | 1.1 | 1.1 | yes |
| W1 1e5 (constant, 16/leaf) | 100 | 1e-3 | 0.126 | **5.07** | **4.2** | yes |
| W1 1e5 (constant, 16/leaf) | 100 | 1e-6 | 0.0366 | **29.1** | **32.7** | yes |
| W1 1e5 (constant, 16/leaf) | 100 | 1e-8 | 0.00962 | **93.8** | **104** | no (reported) |
| W1 1e5 (constant, 16/leaf) | 300 | 1e-3 | 0.015 | 1.96 | 2.81e-05 | yes |
| W1 1e5 (constant, 16/leaf) | 300 | 1e-6 | 0.0213 | 0.0291 | 1.19e-06 | yes |
| W1 1e5 (constant, 16/leaf) | 300 | 1e-8 | 0.0104 | **169** | 0.000119 | no (reported) |
| W1 1e5 (constant, 16/leaf) | 500 | 1e-3 | 0.000995 | 0.0022 | 1.77e-09 | yes |
| W1 1e5 (constant, 16/leaf) | 500 | 1e-6 | 0.00016 | 1.78e-06 | 1.77e-06 | yes |
| W1 1e5 (constant, 16/leaf) | 500 | 1e-8 | 0.0159 | 0.000178 | 0.000177 | no (reported) |
| W1 1e5 (constant, 16/leaf) | 1000 | 1e-3 | 2.79e-05 | 2.74e-09 | 2.36e-09 | yes |
| W1 1e5 (constant, 16/leaf) | 1000 | 1e-6 | 3e-06 | 2.36e-06 | 2.36e-06 | yes |
| W1 1e5 (constant, 16/leaf) | 1000 | 1e-8 | 0.0003 | 0.000236 | 0.000236 | no (reported) |

Ours within ε: 21 of 21 (largest 0.191 ε). FMM3D in R12's region within 2× eps: 26 of 32 (largest 32.7× eps); outside it the largest 169× eps, above eps: 5 (W1 1e6 (complex q) κD 100 1e-8 default 1.77×; W1 1e6 (complex q) κD 100 1e-8 fastker 1.77×; W1 1e5 (constant, 16/leaf) κD 100 1e-8 default 93.8×; W1 1e5 (constant, 16/leaf) κD 100 1e-8 fastker 104×; W1 1e5 (constant, 16/leaf) κD 300 1e-8 default 169×).

The crosscheck:

| workload | κD | ε | reference φ, ∇φ | ours all φ, ∇φ / ε | ours worst box φ, ∇φ / ε | FMM3D default all φ, ∇φ / eps | FMM3D default worst box / eps | read |
| --- | ---: | --- | --- | --- | --- | --- | --- | --- |
| W1 1e6 (complex q) | 10 | 1e-3 | 1.28e-14, 4.51e-14 | 0.0156, 0.0207 | 0.42, 0.49 | 0.0992, 0.142 | 0.79, 1.44 | run |
| W1 1e6 (complex q) | 10 | 1e-6 | 1.28e-14, 4.51e-14 | 0.00883, 0.0156 | 0.6, 1.22 | 0.0356, 0.0507 | 0.4, 1.13 | run |
| W1 1e6 (complex q) | 10 | 1e-8 | 1.28e-14, 4.51e-14 | 0.00015, 0.000302 | 0.02, 0.03 | 0.00299, 0.00278 | 0.23, 0.13 | run |
| W1 1e6 (complex q) | 100 | 1e-3 | 4.06e-11, 8.88e-12 | 0.00162, 0.00211 | 0.05, 0.07 | 0.124, 0.151 | 1.62, 1.64 | run |
| W1 1e6 (complex q) | 100 | 1e-6 | 4.06e-11, 8.88e-12 | 0.00101, 0.00178 | 0.17, 0.26 | 0.247, 0.0728 | 6.94, 1.66 | run |
| W1 1e6 (complex q) | 100 | 1e-8 | 4.06e-11, 8.88e-12 | 0.0038, 0.00115 | 0.23, 0.17 | 1.62, 0.615 | 108.31, 31.58 | run |
| W1 1e5 (constant, 16/leaf) | 30 | 1e-3 | 4.73e-14, 5.88e-12 | 0.00172, 0.232 | 0.03, 6.07 | 0.0845, 5.14 | 0.64, 37.86 | run |
| W1 1e5 (constant, 16/leaf) | 30 | 1e-6 | 4.73e-14, 5.88e-12 | 0.000472, 0.109 | 0.04, 13.64 | 0.0223, 1.65 | 0.36, 24.6 | run |
| W1 1e5 (constant, 16/leaf) | 30 | 1e-8 | 4.73e-14, 5.88e-12 | 2.17e-05, 0.00906 | 0, 1.57 | 0.0194, 1.42 | 1.3, 70.25 | run |
| W1 1e5 (constant, 16/leaf) | 100 | 1e-3 | 3.65e-11, 1.63e-09 | 0.00073, 0.174 | 0.03, 5.82 | 0.0873, 5.42 | 0.97, 123.18 | run |
| W1 1e5 (constant, 16/leaf) | 100 | 1e-6 | 3.65e-11, 1.63e-09 | 0.000417, 0.148 | 0.07, 24.28 | 0.785, 32.3 | 12.32, 601.8 | run |
| W1 1e5 (constant, 16/leaf) | 100 | 1e-8 | 3.65e-11, 1.63e-09 | 0.0059, 0.416 | 0.24, 37.47 | 1.19, 109 | 37.65, 3170.47 | ref-limited |
| W1 1e5 (constant, 16/leaf) | 300 | 1e-3 | 3.95e-11, 7.91e-09 | 0.000129, 0.0259 | 0.01, 1.85 | 0.0231, 2.19 | 0.46, 39.66 | run |
| W1 1e5 (constant, 16/leaf) | 300 | 1e-6 | 3.95e-11, 7.91e-09 | 0.000646, 0.198 | 0.13, 36.05 | 0.000371, 0.0331 | 0, 0.48 | run |
| W1 1e5 (constant, 16/leaf) | 300 | 1e-8 | 3.95e-11, 7.91e-09 | 0.00731, 1.14 | 0.27, 44.1 | 3.44, 289 | 214.48, 17828.5 | ref-limited |
| W1 1e5 (constant, 16/leaf) | 500 | 1e-3 | 6.07e-15, 1.77e-12 | 1.32e-05, 0.00181 | 0, 0.18 | 2.34e-05, 0.0022 | 0, 0.02 | run |
| W1 1e5 (constant, 16/leaf) | 500 | 1e-6 | 6.07e-15, 1.77e-12 | 8.17e-07, 0.000159 | 0, 0 | 1.81e-09, 1.62e-07 | 0, 0 | run |
| W1 1e5 (constant, 16/leaf) | 500 | 1e-8 | 6.07e-15, 1.77e-12 | 8.04e-05, 0.0153 | 0, 0.22 | 1.55e-07, 1.33e-05 | 0, 0 | run |
| W1 1e5 (constant, 16/leaf) | 1000 | 1e-3 | 1.23e-14, 2.36e-12 | 6.09e-07, 5.71e-05 | 0, 0.01 | 1.91e-11, 1.39e-09 | 0, 0 | run |
| W1 1e5 (constant, 16/leaf) | 1000 | 1e-6 | 1.23e-14, 2.36e-12 | 3.16e-08, 3.7e-06 | 0, 0 | 2.13e-10, 6.39e-09 | 0, 0 | run |
| W1 1e5 (constant, 16/leaf) | 1000 | 1e-8 | 1.23e-14, 2.36e-12 | 3.16e-06, 0.00037 | 0, 0 | 1.82e-08, 5.33e-07 | 0, 0 | run |

Where the reference is not limiting, the worst box: ours at most 36 ε, FMM3D default at most 602 eps.

- **Complex charges** behave as the gate's real ones: ours at most 0.020 ε, FMM3D's at 10⁻⁸, κD = 100 outside
  R12's region at 1.77 eps (real charges: 2.01).
- **FMM3D on the constant density** misses its eps in ∇φ at κD = 30 and 100 inside R12's region (bold in the
  table; φ within eps), its all-target ∇φ up to 32.3 eps and its worst box up to 602 eps (κD = 100, 10⁻⁶).
  On this density ‖∇φ‖ is small at the targets against ‖φ‖ (FMM3D's own 10⁻¹² output errs 45× more in ∇φ
  than in φ at κD = 100), so §9.1's relative norm divides by a small ‖∇φ‖; the miss grows with κD. Ours
  meets ε in that norm everywhere (at most 0.191 ε). R12's region was found on random charges (CH1.4 §4);
  this density lies outside what it covered. FMM3D did not run this density at real k, so the miss is not
  shown to be particular to imaginary zk.
- **Our worst box against our own direct sum.** On Kathleen, CH2.1d3c2's `worst` stage (job 687210,
  `helmholtz_boxes --m2l defaults`, the direct sum at every point, 1 × 40, the same degrees by level) gave
  0.13 / 36.05 ε at κD = 300, 10⁻⁶; the crosscheck here gives the same 0.13 / 36.05 ε, against an independent
  code. At 10⁻⁸ our own measure gives 6.20 ε, the crosscheck 44.1 ε (the reference's ∇φ error 7.9·10⁻⁹).
- **κD = 500, 10⁻⁸.** CH2.3d2's 86.5 ε (job 686506, the defaults of 2026-12-01) is not reproduced: the
  crosscheck gives 0.22 ε, and so does `helmholtz_boxes` with our direct sum at every point on the M6 under
  today's defaults (1 × 6, degrees 0×2, 24×2, 32, 34, 36, the same as Kathleen's; 10⁻⁶ and 10⁻⁷ 0.00 and
  0.03 ε). CH2.1d3b's report (§0) records the worst box on these trees (κD 3–1000 without 400 and 500)
  falling from 70.51 ε (CH2.1d3a, unchanged from CH2.3d2) to 36.05 ε once Auto took waves on Yukawa; κD = 500
  follows it. CH2.3d2's "at most 86.5 ε" is superseded: under today's defaults the worst box of W1@16 is
  36.05 ε (κD = 300, 10⁻⁶, AVX-512).
- **The machine class moves a level's M2L.** On the M6 (NEON) the same W1@16 case at κD = 300, 10⁻⁶ runs
  level 5 on waves at p_w = 32 (degrees 0×2, 15, 18, 32×2, 24), Kathleen (AVX-512) on RCR at 23: the worst box
  is 0.32 ε on the M6 and 36.05 ε on Kathleen. Auto's Yukawa wave choice reads the machine class's costs
  (CH2.1d3b), so the errors, not only the times, differ by machine; both are within ε and the bound.

## 5. Times

Ours: build and one evaluation, each the slowest rank's, at 4 × 10; FMM3D: its call (its setup included) on
40 threads; at the same requested ε, so not at matched accuracy (ours is below FMM3D's error on most cases;
§9.2 asks for matched accuracy only at CH4.5 and CH7.6). `ch2-5-tables.py time`:

| workload | κD | ε | ours build s | ours run s | ours both s | FMM3D default s | FMM3D fastker s |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| W1 1e6 | 0.1 | 1e-3 | 0.418 | 0.231 | 0.649 | 5.900 | 2.070 |
| W1 1e6 | 0.1 | 1e-6 | 0.308 | 0.532 | 0.840 | 6.840 | 2.670 |
| W1 1e6 | 0.1 | 1e-8 | 0.343 | 1.023 | 1.366 | 9.240 | 4.320 |
| W1 1e6 | 1 | 1e-3 | 0.380 | 0.229 | 0.609 | 5.670 | 1.980 |
| W1 1e6 | 1 | 1e-6 | 0.316 | 0.519 | 0.835 | 6.790 | 2.700 |
| W1 1e6 | 1 | 1e-8 | 0.339 | 1.005 | 1.344 | 9.230 | 4.280 |
| W1 1e6 | 3 | 1e-3 | 0.378 | 0.225 | 0.603 | 5.650 | 1.960 |
| W1 1e6 | 3 | 1e-6 | 0.325 | 0.554 | 0.879 | 6.790 | 2.700 |
| W1 1e6 | 3 | 1e-8 | 0.345 | 1.146 | 1.491 | 9.290 | 4.300 |
| W1 1e6 | 10 | 1e-3 | 0.430 | 0.243 | 0.673 | 5.610 | 1.970 |
| W1 1e6 | 10 | 1e-6 | 0.329 | 0.636 | 0.965 | 6.520 | 2.690 |
| W1 1e6 | 10 | 1e-8 | 0.356 | 1.068 | 1.424 | 9.040 | 4.360 |
| W1 1e6 | 30 | 1e-3 | 0.469 | 0.266 | 0.735 | 5.550 | 1.940 |
| W1 1e6 | 30 | 1e-6 | 0.325 | 0.721 | 1.046 | 6.490 | 2.640 |
| W1 1e6 | 30 | 1e-8 | 0.360 | 1.137 | 1.497 | 8.950 | 4.290 |
| W1 1e6 | 100 | 1e-3 | 0.515 | 0.284 | 0.799 | 4.870 | 1.600 |
| W1 1e6 | 100 | 1e-6 | 0.325 | 0.832 | 1.157 | 5.660 | 2.270 |
| W1 1e6 | 100 | 1e-8 | 0.348 | 1.143 | 1.491 | 8.110 | 3.590 |
| W1 1e6 | 300 | 1e-3 | 0.386 | 0.356 | 0.742 | 3.560 | 1.140 |
| W1 1e6 | 300 | 1e-6 | 0.326 | 0.844 | 1.170 | 3.770 | 1.600 |
| W1 1e6 | 300 | 1e-8 | 0.346 | 0.975 | 1.321 | 6.460 | 2.330 |
| W1 1e6 | 1000 | 1e-3 | 0.308 | 0.289 | 0.597 | 2.470 | 1.860 |
| W1 1e6 | 1000 | 1e-6 | 0.314 | 0.550 | 0.864 | 2.770 | 2.430 |
| W1 1e6 | 1000 | 1e-8 | 0.322 | 0.649 | 0.971 | 5.560 | 2.420 |
| W3 1e6 | 0.1 | 1e-3 | 0.299 | 0.479 | 0.778 | 1.990 | 1.850 |
| W3 1e6 | 0.1 | 1e-6 | 0.230 | 0.674 | 0.904 | 5.200 | 2.300 |
| W3 1e6 | 0.1 | 1e-8 | 0.254 | 1.126 | 1.380 | 7.900 | 3.060 |
| W3 1e6 | 1 | 1e-3 | 0.278 | 0.479 | 0.757 | 2.050 | 1.840 |
| W3 1e6 | 1 | 1e-6 | 0.231 | 0.675 | 0.906 | 4.800 | 2.360 |
| W3 1e6 | 1 | 1e-8 | 0.253 | 1.137 | 1.390 | 7.970 | 3.070 |
| W3 1e6 | 3 | 1e-3 | 0.280 | 0.501 | 0.781 | 2.060 | 1.840 |
| W3 1e6 | 3 | 1e-6 | 0.239 | 0.914 | 1.153 | 4.870 | 2.320 |
| W3 1e6 | 3 | 1e-8 | 0.257 | 1.144 | 1.401 | 7.960 | 3.080 |
| W3 1e6 | 10 | 1e-3 | 0.319 | 0.489 | 0.808 | 2.310 | 1.810 |
| W3 1e6 | 10 | 1e-6 | 0.241 | 1.062 | 1.303 | 4.760 | 2.310 |
| W3 1e6 | 10 | 1e-8 | 0.259 | 1.223 | 1.482 | 7.940 | 3.030 |
| W3 1e6 | 30 | 1e-3 | 0.347 | 0.509 | 0.856 | 1.880 | 1.780 |
| W3 1e6 | 30 | 1e-6 | 0.251 | 1.091 | 1.342 | 4.560 | 2.200 |
| W3 1e6 | 30 | 1e-8 | 0.260 | 1.193 | 1.453 | 7.840 | 2.890 |
| W3 1e6 | 100 | 1e-3 | 0.360 | 0.533 | 0.893 | 1.460 | 1.710 |
| W3 1e6 | 100 | 1e-6 | 0.246 | 1.059 | 1.305 | 3.540 | 1.930 |
| W3 1e6 | 100 | 1e-8 | 0.253 | 1.127 | 1.380 | 7.230 | 2.400 |
| W3 1e6 | 300 | 1e-3 | 0.301 | 0.515 | 0.816 | 1.130 | 1.670 |
| W3 1e6 | 300 | 1e-6 | 0.238 | 0.757 | 0.995 | 1.720 | 1.650 |
| W3 1e6 | 300 | 1e-8 | 0.246 | 0.871 | 1.117 | 6.660 | 1.730 |
| W3 1e6 | 1000 | 1e-3 | 0.228 | 0.521 | 0.749 | 2.200 | 2.730 |
| W3 1e6 | 1000 | 1e-6 | 0.216 | 0.985 | 1.201 | 2.210 | 2.760 |
| W3 1e6 | 1000 | 1e-8 | 0.225 | 1.909 | 2.134 | 7.520 | 2.720 |

| workload | κD | ε | ours build s | ours run s | ours both s | FMM3D default s | FMM3D fastker s |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| W1 1e6 (complex q) | 10 | 1e-3 | 0.425 | 0.439 | 0.864 | 5.600 | 2.000 |
| W1 1e6 (complex q) | 10 | 1e-6 | 0.332 | 1.203 | 1.535 | 6.800 | 2.660 |
| W1 1e6 (complex q) | 10 | 1e-8 | 0.354 | 2.108 | 2.462 | 9.300 | 4.320 |
| W1 1e6 (complex q) | 100 | 1e-3 | 0.521 | 0.511 | 1.032 | 4.920 | 1.670 |
| W1 1e6 (complex q) | 100 | 1e-6 | 0.334 | 1.559 | 1.893 | 5.710 | 2.240 |
| W1 1e6 (complex q) | 100 | 1e-8 | 0.341 | 2.183 | 2.524 | 8.260 | 3.500 |
| W1 1e5 (constant, 16/leaf) | 30 | 1e-3 | 0.367 | 0.052 | 0.419 | 0.300 | 0.120 |
| W1 1e5 (constant, 16/leaf) | 30 | 1e-6 | 0.246 | 0.370 | 0.616 | 0.380 | 0.260 |
| W1 1e5 (constant, 16/leaf) | 30 | 1e-8 | 0.269 | 0.781 | 1.050 | 0.850 | 0.330 |
| W1 1e5 (constant, 16/leaf) | 100 | 1e-3 | 0.375 | 0.062 | 0.437 | 0.190 | 0.080 |
| W1 1e5 (constant, 16/leaf) | 100 | 1e-6 | 0.244 | 0.485 | 0.729 | 0.260 | 0.200 |
| W1 1e5 (constant, 16/leaf) | 100 | 1e-8 | 0.264 | 0.745 | 1.009 | 0.620 | 0.230 |
| W1 1e5 (constant, 16/leaf) | 300 | 1e-3 | 0.238 | 0.085 | 0.323 | 0.100 | 0.070 |
| W1 1e5 (constant, 16/leaf) | 300 | 1e-6 | 0.248 | 0.470 | 0.718 | 0.170 | 0.200 |
| W1 1e5 (constant, 16/leaf) | 300 | 1e-8 | 0.254 | 0.611 | 0.865 | 0.380 | 0.200 |
| W1 1e5 (constant, 16/leaf) | 500 | 1e-3 | 0.232 | 0.053 | 0.285 | 0.660 | 0.640 |
| W1 1e5 (constant, 16/leaf) | 500 | 1e-6 | 0.246 | 0.347 | 0.593 | 0.750 | 0.770 |
| W1 1e5 (constant, 16/leaf) | 500 | 1e-8 | 0.251 | 0.461 | 0.712 | 0.920 | 0.770 |
| W1 1e5 (constant, 16/leaf) | 1000 | 1e-3 | 0.225 | 0.041 | 0.266 | 1.200 | 1.180 |
| W1 1e5 (constant, 16/leaf) | 1000 | 1e-6 | 0.233 | 0.182 | 0.415 | 1.280 | 1.300 |
| W1 1e5 (constant, 16/leaf) | 1000 | 1e-8 | 0.235 | 0.259 | 0.494 | 1.460 | 1.300 |

On the gate's 10⁶ points ours takes 0.11–0.72× FMM3D default's time and 0.27–0.78× fastker's; on the 10⁵
points of W1@16 our build (0.23–0.38 s) dominates and ours takes up to 4.2× and 5.5×. FMM3D default's
reference at 10⁻¹² took 12.31 s on W1 and 9.71 s on W3 at κD = 30, against 12.7 s (sphere) and 10.3 s (cube)
in CH1.4's R12 sweep at the same N (job 614099), so neither node was slow.

## 6. The M6 smoke run

`FMM3D_ROOT=… tools/helmholtz/tasks/ch2-5-runs.sh <out> smoke` on the M6 (1 × 6 ours, FMM3D on 6 threads, the
builds of `projects/fmm3d`), W1 at 10⁴ points, κD = 1, 30, 100: ours within ε at all nine points (at most
0.224 ε), FMM3D's default at κD = 100, 10⁻⁶ at 1.76 eps (R12: 1.28 on the cube at 10⁵ points, M3 Max). One case's table lost a row: Open
MPI 5 on macOS wrote a line of the example's standard error into its standard output (the run's file); on
Kathleen (Open MPI 4.1.6) every table is whole.

## 7. Questions for sign-off

1. **R12 on cancelling fields, and at κD = 1000.** CH1.4 found FMM3D reliable for imaginary zk at κD ≤ 30
   and at eps ≥ 10⁻⁶ beyond, on random charges. On W1's constant density its ∇φ misses inside that region
   by up to 33× (§4); its φ stays within eps. Beyond the region, W1 at κD = 1000 and 10⁻⁸ misses (1.56 eps,
   §2), where CH1.4 found every eps met. Recommendation: amend the proposal's R12 row and §9.2's limits
   ("measured on random charges; on a field whose ∇φ is small at the targets, W1's constant density,
   FMM3D's ∇φ misses inside the region, up to 33× at κD = 100; at κD = 1000 and 10⁻⁸ it misses by 1.56×"),
   and §9.1's sentence "∇φ is the safer measure there" (W1's constant density at real k, where φ cancels)
   with "which of φ and ∇φ is the safer measure depends on the field: under Yukawa it is φ (CH2.5)", with
   the same note for CH5.3's grid. Ours is gated on the direct sum alone, so no rule changes. Alternative:
   leave the proposal and keep the findings in this report.
2. **The acceptance as read** (CH3.6's reading, carried to k = iκ): both codes at the same requested ε,
   ours gated within ε at the samples (48 of 48, and 69 of 69 with the extra stages), FMM3D compared in R12's
   region and reported outside it, the crosscheck read only where the reference is below ε/100, times at
   the same requested ε. Recommendation: accept; CH2.5 is done and H2.G follows.

Signed off 2026-12-03 by the user, "Q1 and 2 as recommended": the proposal's R12 row, §9.1 and §9.2 ("Limits"
and the H5 row) amended at CH2.5; the acceptance as read.

## 8. Reproduce

```sh
tools/kathleen/sync.sh
R=/scratch/scratch/ucahtbe/fmm/runs/ch2-5
tools/kathleen/submit.sh --time=04:00:00 --exclude=node-c11b-004,node-c11b-013 -- run.sbatch \
    "tools/helmholtz/tasks/ch2-5-runs.sh $R/gate-w1 gate-w1"
tools/kathleen/submit.sh --time=04:00:00 --exclude=node-c11b-004,node-c11b-013 -- run.sbatch \
    "tools/helmholtz/tasks/ch2-5-runs.sh $R/gate-w3 gate-w3"
tools/kathleen/submit.sh --time=03:00:00 --exclude=node-c11b-004,node-c11b-013 -- run.sbatch \
    "tools/helmholtz/tasks/ch2-5-runs.sh $R/worst worst" "tools/helmholtz/tasks/ch2-5-runs.sh $R/controls controls"
# the tables, from the fetched directories
tools/helmholtz/tasks/ch2-5-tables.py gate  gate-w1 gate-w3      # §2; then worst controls for §4
tools/helmholtz/tasks/ch2-5-tables.py cross gate-w1 gate-w3      # §3
tools/helmholtz/tasks/ch2-5-tables.py time  gate-w1 gate-w3      # §5
# §4's own box measure on the M6 (one rank, the direct sum at every point)
mpirun -n 1 target/release/examples/helmholtz_boxes --workload w1:100000 --leaf-size 16 --kd 0 \
    --kim 500 --eps 1e-6,1e-7,1e-8 --density constant --charges real --m2l defaults \
    --pruning default --threads 6
```
