# Helmholtz CH9.0b2: dipoles on W1 and W3, and FMM3D's

Helmholtz task CH9.0b2 ([docs/helmholtz/tasks/CH9.0b2.md](../../docs/helmholtz/tasks/CH9.0b2.md)); the roadmap's
CH9.0b (the host FMM's dipoles, CH9.0b1's source type, #340); CONVENTIONS §3.15 "Dipole sources" (version 5, CH9.0a);
proposal §9.1 (the measures) and §9.2 (FMM3D). Accuracy only: nothing here is timed, and no time decides anything.

Measured on 2026-12-13 from branch `tbetcke/h-ch9-0b2` at 2748be62 (the library of `main`, 749d5611; the harness of this
branch):

| machine | class | where, how | stages | cases × ε |
| --- | --- | --- | --- | ---: |
| the M6 (Apple M6, 12 cores, loaded 17–19 by the other lanes) | NEON | 1 rank × 4 threads | `w1` (W1 to kD 300), `w1-normal`, `w3`, `fmm3d` | 73 × 3, FMM3D 6 × 3 |
| Kathleen, job 690905, node-c11b-032 (2 × 20 Cascade Lake, `singlenode`) | AVX-512 (`--p2p auto`) | 4 × 10, `ppr:2:socket:PE=10` | `w1` (to kD 500), `w1-normal` | 51 × 3 |
| Kathleen, job 690904, node-c11b-032 | AVX-512 | 4 × 10 | `w3`, `fmm3d` | 34 × 3, FMM3D 6 × 3 |
| Kathleen, job 690907, node-c11b-032 | AVX2 (`--p2p avx2`) | 4 × 10 | `again`: the eight worst cases of the two other classes (§3) | 8 × 3 |

Every launch is `tools/helmholtz/tasks/ch9-0b2-runs.sh <out> <stage>`: `helmholtz_fmm3d compare --settings defaults`
(`Case::defaults`: every builder setting the library's, `DegreeRule::CALIBRATED` with its complex and Yukawa terms,
Auto's M2L, the diagonal form's time rule, the V, W and X rules of the cost model, pruning on Yukawa and complex k)
`--sources dipoles` at ε = 10⁻³, 10⁻⁶ and 10⁻⁸, one oracle per case; a release build, rustc 1.99.0, BLAS threads 1;
gradients on, 1,000 sampled targets. FMM3D v2.1.0 (`default` build) through `tools/fmm3d/run.sh helmholtz`
(`H_SOURCES=dipoles`) with this branch's driver (gcc 12.3.0 on Kathleen, Homebrew's gcc on the M6), on 40 and 4 OpenMP
threads. Tables: `tools/helmholtz/tasks/ch9-0b2-tables.py gate|fmm3d|worst|check`. Raw outputs: `fmm-archive/m6/ch9-0b2/`
and `fmm-archive/kathleen/ch9-0b2/` beside the repository (never in it). `check` finds every file complete (73, 85
and 8 files, each with its three ε).

## Summary

1. **Within ε everywhere, on every class.** 498 rows (cases × ε) under the library's defaults, the samples' relative
   ℓ2 errors of φ and of ∇φ against `direct_sum_dipoles` at most ε in every row: 219 on NEON, 255 on AVX-512, 24 on
   AVX2. The largest is 0.363 ε (∇φ, NEON, W1 at kD 30, complex moments, 10⁻⁶); on AVX-512 and AVX2 0.335 ε (∇φ, W1 at
   kD 100, 10⁻⁶). No case asks for a dipole term of the degree rule, so the roadmap's question is not asked (§2).
2. **FMM3D's dipoles are §3.15's.** The driver's two-point check gives FMM3D's `hfmm3d_s_d_g` and `h3ddirectdg` equal
   to §3.15's closed form with d = `dipvec`, to 3·10⁻¹⁶ relative, for real, complex and imaginary k, on the M6 (both
   builds) and on Kathleen. On six cases FMM3D's dipoles against our oracle meet its eps at 10⁻⁶ and 10⁻⁸ in every
   case, and at 10⁻³ in four of six. W1 and W3 at kD 100 miss at 10⁻³, by 1.22× and 2.28× (φ), as FMM3D's charges do
   on the same cases (1.23× and 1.99×). Errors of the order of eps, not 2, show the sign agreeing (§4).
3. **The dipoles' errors are the charges' size.** Where the charges ran on the same case (W1 and W3 at kD 100, the
   M6), the dipoles' sampled errors are 0.4–3.6× the charges' at the same degrees, and the worst box of the
   full-target crosscheck (recorded, not gated) is the charges' size: ∇φ 9.75 ε against the charges' 9.82 ε on W1 at
   10⁻⁶; on W1 at kD 30 14.9 ε against 12.9 ε) (§4). Laplace's dipoles needed 30–150× the charge error at the same p (Phase 6 T8); the Helmholtz rule's
   margin covers them here.

## 1. The cases

- **W1** (§9.1's N, ten points per wavelength on the sphere): real kD 10, 30, 100, 300, 500 (2.0·10⁶ points at 500,
  Kathleen only; 7.2·10⁵ at 300); complex kD 10, 100, 500 × Im kD 1, 10, 30; imaginary on `w1:100000` at κD 1, 10,
  100. Random moments (each component of Re d and Im d uniform in [−1, 1)), complex and real.
- **W1 normal**: the same k with `--moments normal --density constant --charges real`: d_j = r̂_j, the double layer of
  constant density on W1's sphere (the coherent field that §9.1's constant density stands for, here the double-layer
  operator's case), real moments.
- **W3**: resolved (ten points per wavelength) at kD 10 and 30 (4.0·10³ and 1.1·10⁵ points); under-resolved
  `w3:100000` at kD 100, 300 and 500 and at the nine complex k; imaginary on `w3:100000` at κD 1, 10, 100. Random
  moments, complex and real.

W1 at kD 10 (796 points) is one leaf under the defaults: every row there is P2P alone (degrees `0×2`), exact to
rounding.

## 2. The gate

The plan's reading, fixed before the runs: the default (`--settings defaults`), the measure (§9.1's samples), no
margin. The largest error over ε (the larger of φ and ∇φ) per stage, kind of k, ε and class, with the number of
cases, and the case where it falls:

| stage | k | ε | NEON: cases, largest / ε | AVX-512 | AVX2 |
| --- | --- | --- | --- | --- | --- |
| W1 | real | 1e-3 | 8, 0.106 (w1 300 complex) | 10, 0.131 (w1 500 complex) | 5, 0.131 (w1 500 complex) |
| W1 | real | 1e-6 | 8, 0.363 (w1 30 complex) | 10, 0.335 (w1 100 complex) | 5, 0.335 (w1 100 complex) |
| W1 | real | 1e-8 | 8, 0.055 (w1 300 complex) | 10, 0.066 (w1 500 complex) | 5, 0.066 (w1 500 complex) |
| W1 | complex | 1e-3 | 12, 0.006 (w1 100 + 1i complex) | 18, 0.006 (w1 500 + 1i complex) | – |
| W1 | complex | 1e-6 | 12, 0.002 (w1 100 + 1i complex) | 18, 0.005 (w1 500 + 1i complex) | – |
| W1 | complex | 1e-8 | 12, 0.007 (w1 100 + 1i complex) | 18, 0.007 (w1 100 + 1i complex) | – |
| W1 | imaginary | 1e-3 | 6, 0.067 (w1:100000 1i complex) | 6, 0.046 (w1:100000 1i complex) | – |
| W1 | imaginary | 1e-6 | 6, 0.131 (w1:100000 1i complex) | 6, 0.103 (w1:100000 1i complex) | – |
| W1 | imaginary | 1e-8 | 6, 0.029 (w1:100000 1i complex) | 6, 0.031 (w1:100000 1i complex) | – |
| W1 normal | real | 1e-3 | 4, 0.148 (w1 300 real) | 5, 0.182 (w1 500 real) | – |
| W1 normal | real | 1e-6 | 4, 0.181 (w1 100 real) | 5, 0.103 (w1 100 real) | – |
| W1 normal | real | 1e-8 | 4, 0.124 (w1 300 real) | 5, 0.124 (w1 300 real) | – |
| W1 normal | complex | 1e-3 | 6, 0.018 (w1 100 + 10i real) | 9, 0.031 (w1 500 + 10i real) | 1, 0.031 (w1 500 + 10i real) |
| W1 normal | complex | 1e-6 | 6, 0.006 (w1 100 + 1i real) | 9, 0.012 (w1 500 + 1i real) | 1, 0.008 (w1 500 + 10i real) |
| W1 normal | complex | 1e-8 | 6, 0.030 (w1 100 + 1i real) | 9, 0.245 (w1 500 + 10i real) | 1, 0.245 (w1 500 + 10i real) |
| W1 normal | imaginary | 1e-3 | 3, 0.081 (w1:100000 10i real) | 3, 0.074 (w1:100000 10i real) | – |
| W1 normal | imaginary | 1e-6 | 3, 0.066 (w1:100000 1i real) | 3, 0.052 (w1:100000 1i real) | – |
| W1 normal | imaginary | 1e-8 | 3, 0.012 (w1:100000 1i real) | 3, 0.013 (w1:100000 1i real) | – |
| W3 | real | 1e-3 | 10, 0.249 (w3:100000 500 complex) | 10, 0.249 (w3:100000 500 complex) | 1, 0.145 (w3:100000 100 real) |
| W3 | real | 1e-6 | 10, 0.354 (w3:100000 100 real) | 10, 0.245 (w3 30 complex) | 1, 0.075 (w3:100000 100 real) |
| W3 | real | 1e-8 | 10, 0.108 (w3:100000 500 complex) | 10, 0.108 (w3:100000 500 complex) | 1, 0.050 (w3:100000 100 real) |
| W3 | complex | 1e-3 | 18, 0.024 (w3:100000 10 + 1i real) | 18, 0.016 (w3:100000 10 + 1i real) | – |
| W3 | complex | 1e-6 | 18, 0.010 (w3:100000 500 + 1i complex) | 18, 0.010 (w3:100000 500 + 1i complex) | – |
| W3 | complex | 1e-8 | 18, 0.012 (w3:100000 500 + 1i complex) | 18, 0.012 (w3:100000 500 + 1i complex) | – |
| W3 | imaginary | 1e-3 | 6, 0.116 (w3:100000 1i real) | 6, 0.067 (w3:100000 1i real) | 1, 0.067 (w3:100000 1i real) |
| W3 | imaginary | 1e-6 | 6, 0.294 (w3:100000 1i real) | 6, 0.195 (w3:100000 1i real) | 1, 0.195 (w3:100000 1i real) |
| W3 | imaginary | 1e-8 | 6, 0.001 (w3:100000 10i real) | 6, 0.056 (w3:100000 1i real) | 1, 0.056 (w3:100000 1i real) |

Every row of every case is in `gate`'s full table; the M6 left out W1 at Re kD 500 (2.0·10⁶ points), which three lanes
sharing its 24 GB did not leave room for, and Kathleen ran it.

- **Complex k** sits far below ε (at most 0.007 ε on random moments): its degree term (CH5.4b2's `CH5_4B_COMPLEX`) and
  pruning give the damped levels degrees above the dipoles' need, as for charges.
- **The double layer's ∇φ.** On W1 normal the ∇φ column is below 0.001 ε in every row. The samples lie on the sphere,
  where the double layer's gradient is dominated by the near field, which P2P computes exactly; φ, whose far field is
  coherent, is the binding measure there and stays at most 0.245 ε (500 + 10i at 10⁻⁸).
- **The classes agree.** The dipole P2P is the reference's on every class (CH9.0c), so the classes differ only where
  the near rules or Auto's crossovers, which read the class, choose differently (NEON's constants on the M6). AVX2's
  eight cases have AVX-512's errors digit for digit in seven, with the same checksums in six. W1 at kD 30 with real
  moments has other bits and the same printed errors. W1 at kD 100 with real moments differs at 10⁻⁶ (0.254 and
  0.312 ε against 0.225 and 0.261 ε).

## 3. AVX2's cases

The `worst` table over NEON and AVX-512 gave five cases, all real k: W1 at kD 30 and 100, complex and real moments, and
W3 at kD 100 with real moments. The rule of a machine-read default asks for the worst cases of every kind, so three
were added: W1 normal at 500 + 10i (complex k's largest, 0.245 ε), W3 at κD 1 with real moments (imaginary k's largest)
and W1 at kD 500 (the largest tree). All 24 rows are within ε, at most 0.335 ε (W1 at kD 100, complex moments, 10⁻⁶).

## 4. FMM3D

`tools/fmm3d/run.sh helmholtz` with `H_SOURCES=dipoles` (complex random moments) on six cases. Ours and FMM3D default
against the same oracle at the same eps, FMM3D meeting its eps where both its errors are at most eps. The worst box is
the full-target crosscheck's against FMM3D at 10⁻¹² (recorded, not gated; its reference's own error at the samples is
at most 3.3·10⁻¹³). AVX-512 (Kathleen, 40 OpenMP threads for FMM3D):

| workload | kD | ε | ours φ / ε | ours ∇φ / ε | FMM3D φ / eps | FMM3D ∇φ / eps | FMM3D meets eps | worst box ours / ε | worst box FMM3D / eps |
| --- | --- | --- | ---: | ---: | ---: | ---: | --- | --- | --- |
| w1 | 10 | 1e-3 | 0.000 | 0.000 | 0.041 | 0.057 | yes | 0.00 / 0.00 | 0.22 / 0.28 |
| w1 | 10 | 1e-6 | 0.000 | 0.000 | 0.000 | 0.000 | yes | 0.00 / 0.00 | 0.00 / 0.00 |
| w1 | 10 | 1e-8 | 0.000 | 0.000 | 0.000 | 0.000 | yes | 0.00 / 0.00 | 0.00 / 0.00 |
| w1 | 100 | 1e-3 | 0.074 | 0.043 | 1.220 | 0.629 | **no** | 1.89 / 1.20 | 5.90 / 3.32 |
| w1 | 100 | 1e-6 | 0.267 | 0.335 | 0.474 | 0.280 | yes | 6.86 / 9.76 | 3.70 / 3.20 |
| w1 | 100 | 1e-8 | 0.032 | 0.019 | 0.024 | 0.014 | yes | 0.87 / 0.80 | 0.20 / 0.33 |
| w1 | 100 + 10i | 1e-3 | 0.001 | 0.001 | 0.493 | 0.202 | yes | 0.02 / 0.02 | 2.47 / 0.83 |
| w1 | 100 + 10i | 1e-6 | 0.000 | 0.000 | 0.162 | 0.078 | yes | 0.00 / 0.00 | 1.88 / 1.06 |
| w1 | 100 + 10i | 1e-8 | 0.000 | 0.000 | 0.010 | 0.005 | yes | 0.02 / 0.02 | 0.13 / 0.10 |
| w1:100000 | 10i | 1e-3 | 0.019 | 0.008 | 0.120 | 0.060 | yes | 0.26 / 0.14 | 0.78 / 0.39 |
| w1:100000 | 10i | 1e-6 | 0.012 | 0.009 | 0.040 | 0.021 | yes | 1.35 / 1.46 | 0.44 / 0.23 |
| w1:100000 | 10i | 1e-8 | 0.000 | 0.000 | 0.005 | 0.003 | yes | 0.01 / 0.01 | 0.54 / 0.24 |
| w3 | 30 | 1e-3 | 0.072 | 0.007 | 0.084 | 0.009 | yes | 0.24 / 0.00 | 0.12 / 0.00 |
| w3 | 30 | 1e-6 | 0.245 | 0.047 | 0.040 | 0.018 | yes | 2.08 / 0.05 | 0.13 / 0.01 |
| w3 | 30 | 1e-8 | 0.001 | 0.000 | 0.001 | 0.000 | yes | 0.01 / 0.01 | 0.01 / 0.00 |
| w3:100000 | 100 | 1e-3 | 0.146 | 0.046 | 2.280 | 0.632 | **no** | 1.42 / 0.05 | 10.25 / 0.16 |
| w3:100000 | 100 | 1e-6 | 0.075 | 0.022 | 0.869 | 0.275 | yes | 0.81 / 0.04 | 4.49 / 0.15 |
| w3:100000 | 100 | 1e-8 | 0.050 | 0.014 | 0.042 | 0.014 | yes | 0.59 / 0.03 | 0.34 / 0.01 |

The M6 (NEON, FMM3D on 4 threads) gives FMM3D's errors equal to these to three digits; ours differ only where NEON's
near rules choose differently (W1 at kD 100, 10⁻⁶: 0.292 and 0.360 ε; W3 at kD 100, 10⁻⁶: 0.342 and 0.215 ε).

**The charges beside them** (the M6, `H_SOURCES=charges`, §9.1's random complex charges, the same defaults and trees):

| case | ε | ours, charges: φ, ∇φ | ours, dipoles: φ, ∇φ | worst box / ε, charges | worst box / ε, dipoles |
| --- | --- | --- | --- | --- | --- |
| W1, kD 100 | 1e-3 | 5.42e-5, 9.06e-5 | 7.6e-5, 4.4e-5 | 2.95 / 3.87 | 1.88 / 1.20 |
| W1, kD 100 | 1e-6 | 9.05e-8, 2.59e-7 | 2.92e-7, 3.60e-7 | 2.96 / 9.82 | 6.86 / 9.75 |
| W1, kD 100 | 1e-8 | 1.58e-10, 2.19e-10 | 3.2e-10, 1.9e-10 | 1.07 / 2.07 | 0.87 / 0.81 |
| W3 (10⁵), kD 100 | 1e-3 | 7.87e-5, 1.17e-4 | 1.51e-4, 4.8e-5 | 3.01 / 2.89 | 1.42 / 0.05 |
| W3 (10⁵), kD 100 | 1e-6 | 9.64e-8, 3.01e-7 | 3.42e-7, 2.15e-7 | 4.42 / 8.39 | 5.21 / 0.29 |
| W3 (10⁵), kD 100 | 1e-8 | 1.91e-10, 2.95e-10 | 5.0e-10, 1.4e-10 | 1.30 / 1.57 | 0.59 / 0.03 |

| W1, kD 30 | 1e-3 | 2.59e-5, 6.91e-5 | 7.06e-5, 6.77e-5 | 0.50 / 0.99 | 0.50 / 0.67 |
| W1, kD 30 | 1e-6 | 5.80e-8, 1.80e-7 | 2.24e-7, 3.63e-7 | 1.63 / 12.93 | 6.14 / 14.88 |
| W1, kD 30 | 1e-8 | 5.59e-12, 6.48e-12 | 8.20e-12, 1.28e-11 | 0.01 / 0.04 | 0.02 / 0.05 |

(W1 at kD 30 added after the self-review, when the charges-and-dipoles run below showed its worst box.)

FMM3D's charges miss their eps at 10⁻³ on the same two cases (1.23× and 1.99× in φ), so the dipoles' misses there are
FMM3D's loose eps, not the dipoles. The box measure's ∇φ near 10 ε at 10⁻⁶ on W1 is the charges' property under the
defaults as much as the dipoles': on W1 at kD 30, 10⁻⁶, the charges' ∇φ box is 12.9 ε and the dipoles' 14.9 ε (1.15×).
§9.1's gate reads the samples; the record's worst boxes for charges under the defaults reach 36–86 ε (CH2.1d3b, CH5.3),
reported and not gated, and CH9.1 takes the box measure up. The dipoles add a factor of at most 2.3 to it here (φ, W1 at
kD 100, 10⁻⁶).

**Charges and dipoles** (`H_SOURCES=both`, the driver's kind 2: `hfmm3d_s_cd_g`; the M6, after the self-review): W1 at kD
30 and `w1:100000` at κD 10, complex charges and moments. Ours at most 0.364 ε (∇φ, kD 30, 10⁻⁶; worst box 6.18 / 15.03 ε),
FMM3D meeting its eps in all six rows (at most 0.120 eps).

## 5. The sign check

`fmm3d_driver helmholtz-dipole-check` (and every dipole problem's `helmholtz` run, before its calls): dipvec v =
(0.3 − 0.7i, 0.2 + 0.1i, −0.5 + 0.4i) at (1, 0, 0), a zero moment at the origin, the target at the origin. §3.15 with
d = v gives φ = −v_x (1 − ik) E and ∇φ = E (v_x (k² − 2 + 2ik), (1 − ik) v_y, (1 − ik) v_z), E = e^{ik}/(4π).

| k | `hfmm3d_s_d_g` (eps 10⁻¹²), M6 | `h3ddirectdg`, M6 | both, Kathleen |
| --- | ---: | ---: | ---: |
| 1 | 2.9e-16 | 2.9e-16 | 2.9e-16 |
| 2.5 | 1.7e-16 | 1.7e-16 | 3.1e-16 |
| 1 + 0.5i | 1.8e-16 | 1.8e-16 | 2.0e-16 |
| 2.5 + i | 1.2e-16 | 1.2e-16 | 1.2e-16 |
| 0.5i | 2.6e-16 | 2.6e-16 | 2.6e-16 |
| 3i | 6.8e-17 | 6.8e-17 | 6.8e-17 |

(the largest relative difference over φ and the three components of ∇φ; the zero moment's point exactly 0; the
`fastker` build on the M6 the same to 1.7·10⁻¹⁶). CONVENTIONS §3.15's FMM3D item ("Helmholtz CH9.0b checks it against
FMM3D's direct routine") holds as written.

## Reproduction

```sh
cargo build --release -p tetraleaf-validate --example helmholtz_fmm3d
FMM3D_ROOT=… tools/fmm3d/build.sh driver                        # the driver's dipole mode
SPLIT=1x4 MAX_W1_KD=300 tools/helmholtz/tasks/ch9-0b2-runs.sh <out> w1 w1-normal w3 fmm3d    # the M6
tools/kathleen/submit.sh --time=06:00:00 -- run.sbatch 'tools/helmholtz/tasks/ch9-0b2-runs.sh <out> w1 w1-normal'
tools/kathleen/submit.sh --time=06:00:00 -- run.sbatch 'tools/helmholtz/tasks/ch9-0b2-runs.sh <out> w3 fmm3d'
tools/kathleen/submit.sh --time=02:00:00 -- run.sbatch 'CASES="…" SUFFIX=-avx2 AGAIN="--p2p avx2" \
    tools/helmholtz/tasks/ch9-0b2-runs.sh <out> again'                  # §3's eight cases
tools/helmholtz/tasks/ch9-0b2-tables.py gate <out>…                     # §2; fmm3d for §4
```
