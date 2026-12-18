# Helmholtz CH7.7: Helmholtz in f32, on the host and on the device (CUDA, Metal)

Record: `docs/helmholtz/tasks/CH7.7.md`. Branch `tbetcke/h-ch7-7`, 2026-12-18. Accuracy only, no timing: the M6 ran the
host runs and Metal's checks (correctness runs, allowed there), dps31 CUDA's (correctness only). The measure throughout:
relative L2 of φ and of ∇φ against the f64 direct sum (`tetraleaf_ref::helmholtz::p2p::direct_sum`), at the harness's
1,000 samples (§1–§3) or at every target (§4, the exec tests). Reproduction: `tools/helmholtz/tasks/ch7-7-runs.sh
probe|floor|forms|refusal <out>` (W1 at 3·10⁴ points, one rank, one thread, `--settings defaults`), tables by
`tools/helmholtz/tasks/ch7-7-tables.py`; raw outputs in `~/projects/fmm-archive/m6/ch7-7/`.

## 0. The result

- **The host f32 FMM** (never run end to end before) meets ε at 10⁻³ and 10⁻⁴ on every regime of the plan's grid: real k
  at kD 10, 100 and 500, complex k at 100 + i and 100 + 10i, Yukawa at κD 1 and 30, the constant density at kD 500 and
  100 + 10i (§1). Its floor is **10⁻⁴** (`F32_MIN_TOLERANCE`, refused below in step 1): at 10⁻⁵ the constant density
  under complex k misses (∇φ 1.43·10⁻⁵), at 10⁻⁶ Yukawa at κD = 30 returned NaN (§2).
- **f32's range** (items 1 and 2): RCR's M2L coefficients as stored in f32 overflow from q = 18 at s < 1 (CH2.3b's probe,
  exactly: k̂₂ = 10⁻⁶i, 0.01i, 0.3) and from 32 at k̂₂ = 3 + 0.5i; `range::check_for` refuses them before the build (the
  NaN above becomes "level 4's M2L tables leave f32's range at degree 20"). M2M's and L2L's f32 limit is f64's. The
  double factorial's underflow (M9) is not refused: on an M2L level of s < 1 the range keeps q ≤ 17, so 1/(2q + 1)!!
  ≥ 4.5·10⁻²⁰ stays normal, and elsewhere a flushed term is below (√3/4)²⁸ ≈ 6·10⁻¹¹ of the sum.
- **The M2L forms in f32** (§3): the diagonal form within 1.007× Rotation's (form off); a named `PlaneWave` within
  1.063×; Auto takes no waves in f32 (as before). Complex k's levels, whose ε_l lies below 10⁻⁴ (M34), take no f32
  diagonal level: RCR, within ε.
- **The P2P phase bound** (A7, M17): (32 + 12|k̂|r) u ≈ 1.3·10⁻⁴ per term at Re(k̂) r = 176 is a bound per term, not the
  FMM's error: at kD = 500 with V pairs as near pairs (the defaults) the f32 FMM measures 4.7·10⁻⁶ at 10⁻⁴ (f64 4.5·10⁻⁶).
  f32's contract is the FMM's at ε ≥ 10⁻⁴; no refusal by the phase.
- **The device in f32** (§4): every Helmholtz kernel generic and enabled in f32 (their f64 scalar arguments, which put
  `double` into Metal's MSL, now the working type rounded once on the host; the leaf kernels' τ and rescale f32's); the
  device operator generic over the scalar. Metal: every kind on the device, the device f32 FMM's errors within 1.02× the
  host f32 FMM's, device − host ≤ 6.5·10⁻⁷, at 1, 2 and 4 ranks (P ranks bit for bit); CUDA the same, within 1.04× (§4.2).
- **D3 read again**: f32 at ε ≥ 10⁻⁴ on every measured regime, host and device, the high-frequency levels by the form's
  f32 bound or RCR; below 10⁻⁴ refused. Proposal §1.3, §3.6, §6.5, §8 (R7, R9), §12 (D3) amended; CONVENTIONS §3.15
  "Range (f32)", `CONVENTION_VERSION` 6.

## 1. The host f32 FMM against f64 (probe)

W1 at N = 3·10⁴, the library's defaults; "within ε" both errors ≤ ε (the plan's reading, no margin).

| case | kD | ε | f32 φ | f32 ∇φ | f64 φ | f64 ∇φ | f32 ÷ f64 (worse) | f32 within ε |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- |
| real | 10 | 1e-3 | 3.79e-05 | 7.61e-05 | 3.79e-05 | 7.61e-05 | 1.00 | yes |
| real | 10 | 1e-4 | 6.19e-06 | 1.41e-05 | 6.15e-06 | 1.41e-05 | 1.01 | yes |
| real | 100 | 1e-3 | 5.10e-05 | 8.62e-05 | 5.15e-05 | 8.67e-05 | 0.99 | yes |
| real | 100 | 1e-4 | 3.01e-06 | 5.46e-06 | 2.91e-06 | 5.61e-06 | 1.03 | yes |
| real | 500 | 1e-3 | 9.06e-05 | 1.16e-04 | 9.06e-05 | 1.16e-04 | 1.00 | yes |
| real | 500 | 1e-4 | 4.74e-06 | 5.53e-06 | 4.51e-06 | 5.29e-06 | 1.05 | yes |
| complex | 100 + 1i | 1e-3 | 2.61e-06 | 4.77e-06 | 2.55e-06 | 5.01e-06 | 1.02 | yes |
| complex | 100 + 1i | 1e-4 | 8.51e-07 | 9.53e-07 | 2.89e-07 | 5.76e-07 | 2.94 | yes |
| complex | 100 + 10i | 1e-3 | 7.04e-07 | 8.52e-07 | 2.90e-07 | 6.58e-07 | 2.43 | yes |
| complex | 100 + 10i | 1e-4 | 6.76e-07 | 6.80e-07 | 1.03e-07 | 2.87e-07 | 6.56 | yes |
| yukawa | 0 + 1i | 1e-3 | 3.34e-05 | 6.84e-05 | 3.34e-05 | 6.85e-05 | 1.00 | yes |
| yukawa | 0 + 1i | 1e-4 | 6.15e-06 | 1.30e-05 | 6.11e-06 | 1.30e-05 | 1.01 | yes |
| yukawa | 0 + 30i | 1e-3 | 5.28e-06 | 9.42e-06 | 5.23e-06 | 9.40e-06 | 1.01 | yes |
| yukawa | 0 + 30i | 1e-4 | 8.19e-07 | 1.14e-06 | 5.98e-07 | 1.05e-06 | 1.37 | yes |
| constant | 500 | 1e-3 | 1.55e-04 | 3.79e-04 | 1.55e-04 | 3.79e-04 | 1.00 | yes |
| constant | 500 | 1e-4 | 9.44e-06 | 2.21e-05 | 9.12e-06 | 2.14e-05 | 1.04 | yes |
| constant-complex | 100 + 10i | 1e-3 | 6.18e-07 | 2.38e-05 | 1.68e-07 | 2.19e-05 | 3.68 | yes |
| constant-complex | 100 + 10i | 1e-4 | 6.10e-07 | 1.52e-05 | 5.15e-08 | 8.21e-06 | 11.84 | yes |

The largest f32 ÷ f64 ratios sit where f64 is far below ε (complex k): f32's own floor there, about 6·10⁻⁷ in φ and
1.5·10⁻⁵ in ∇φ at the constant density.

## 2. The floor

The same grid at 10⁻⁵ and 10⁻⁶ in f32 (the reading: the floor is the smallest decade every regime meets).

| case | kD | ε | degrees | f32 φ | f32 ∇φ | within ε |
| --- | --- | --- | --- | ---: | ---: | --- |
| complex-1e-5 | 100 + 1i | 1e-5 | 0×2, 35, 22, 15 | 8.31e-07 | 8.27e-07 | yes |
| complex-1e-5 | 100 + 10i | 1e-5 | 0×2, 37, 24, 19 | 7.19e-07 | 6.83e-07 | yes |
| complex-1e-6 | 100 + 1i | 1e-6 | 0×2, 37, 24, 20 | 9.54e-07 | 9.00e-07 | yes |
| complex-1e-6 | 100 + 10i | 1e-6 | 0×2, 39, 25, 24 | 7.89e-07 | 7.56e-07 | yes |
| constant-1e-5 | 500 | 1e-5 | 0×2, 125, 68, 39, 24 | 3.31e-06 | 7.27e-06 | yes |
| constant-1e-6 | 500 | 1e-6 | 0×2, 129, 71, 41, 26 | 3.18e-06 | 7.06e-06 | **no** |
| constant-complex-1e-5 | 100 + 10i | 1e-5 | 0×2, 37, 24, 19 | 6.59e-07 | 1.43e-05 | **no** |
| constant-complex-1e-6 | 100 + 10i | 1e-6 | 0×2, 39, 25, 24 | 7.19e-07 | 1.48e-05 | **no** |
| real-1e-5 | 10 | 1e-5 | 0×2, 12×3 | 8.54e-07 | 1.55e-06 | yes |
| real-1e-5 | 100 | 1e-5 | 0×2, 33, 20, 14 | 9.69e-07 | 1.16e-06 | yes |
| real-1e-5 | 500 | 1e-5 | 0×2, 125, 68, 39, 24 | 1.98e-06 | 2.02e-06 | yes |
| real-1e-6 | 10 | 1e-6 | 0×2, 15×3 | 6.85e-07 | 6.64e-07 | yes |
| real-1e-6 | 100 | 1e-6 | 0×2, 35, 22, 15 | 9.11e-07 | 9.14e-07 | yes |
| real-1e-6 | 500 | 1e-6 | 0×2, 129, 71, 41, 26 | 1.96e-06 | 1.97e-06 | **no** |
| yukawa-1e-5 | 0 + 1i | 1e-5 | 0×2, 12×3 | 8.73e-07 | 1.48e-06 | yes |
| yukawa-1e-5 | 0 + 30i | 1e-5 | 0×2, 15×2, 16 | 6.03e-07 | 6.46e-07 | yes |
| yukawa-1e-6 | 0 + 1i | 1e-6 | 0×2, 15×3 | 6.76e-07 | 6.57e-07 | yes |
| yukawa-1e-6 | 0 + 30i | 1e-6 | 0×2, 19×2, 20 | NaN | NaN | **no** |

10⁻⁵ fails on the constant density under complex k, so the floor is D3's 10⁻⁴. The NaN at 10⁻⁶ (Yukawa, κD = 30, degrees
19–20 on levels of s < 1) is the silent overflow of item 2; with the range check the build refuses it (`ch7-7-runs.sh
refusal`).

## 3. The M2L forms in f32

The ratio to Rotation with the diagonal form off (`--m2l rotation --diagonal off`), the worse of φ and ∇φ. Rotation's and
Auto's rows are the defaults' form choice (the diagonal form on the levels its rule takes; none under complex k).

| M2L in f32 | kD | ε | φ | ∇φ | ÷ Rotation without the form (worse) |
| --- | --- | --- | ---: | ---: | ---: |
| rotation | 100 | 1e-3 | 5.10e-05 | 8.62e-05 | 1.002 |
| rotation | 100 | 1e-4 | 3.01e-06 | 5.46e-06 | 1.007 |
| rotation | 500 | 1e-3 | 9.06e-05 | 1.16e-04 | 1.000 |
| rotation | 500 | 1e-4 | 4.74e-06 | 5.53e-06 | 0.979 |
| rotation | 100 + 1i | 1e-3 | 2.61e-06 | 4.77e-06 | 1.000 |
| rotation | 100 + 1i | 1e-4 | 8.51e-07 | 9.53e-07 | 1.000 |
| rotation | 100 + 10i | 1e-3 | 7.04e-07 | 8.52e-07 | 1.000 |
| rotation | 100 + 10i | 1e-4 | 6.76e-07 | 6.80e-07 | 1.000 |
| auto | 100 | 1e-3 | 5.10e-05 | 8.62e-05 | 1.002 |
| auto | 100 | 1e-4 | 3.01e-06 | 5.46e-06 | 1.007 |
| auto | 500 | 1e-3 | 9.06e-05 | 1.16e-04 | 1.000 |
| auto | 500 | 1e-4 | 4.74e-06 | 5.53e-06 | 0.979 |
| auto | 100 + 1i | 1e-3 | 2.61e-06 | 4.77e-06 | 1.000 |
| auto | 100 + 1i | 1e-4 | 8.51e-07 | 9.53e-07 | 1.000 |
| auto | 100 + 10i | 1e-3 | 7.04e-07 | 8.52e-07 | 1.000 |
| auto | 100 + 10i | 1e-4 | 6.76e-07 | 6.80e-07 | 1.000 |
| planewave | 100 | 1e-3 | 5.14e-05 | 8.66e-05 | 1.010 |
| planewave | 100 | 1e-4 | 3.04e-06 | 5.66e-06 | 1.037 |
| planewave | 500 | 1e-3 | 9.06e-05 | 1.16e-04 | 1.000 |
| planewave | 500 | 1e-4 | 4.74e-06 | 5.53e-06 | 0.979 |
| planewave | 100 + 1i | 1e-3 | 2.67e-06 | 5.07e-06 | 1.063 |
| planewave | 100 + 1i | 1e-4 | 8.12e-07 | 9.48e-07 | 0.995 |
| planewave | 100 + 10i | 1e-3 | 6.80e-07 | 8.83e-07 | 1.036 |
| planewave | 100 + 10i | 1e-4 | 6.22e-07 | 6.55e-07 | 0.963 |

## 4. The device in f32

### 4.1 Metal (the M6, Apple M6 GPU)

`helmholtz_device`'s f32 cases (every kind on the device; against the host f32 FMM of the same settings, errors over every
target against the f64 direct sum; release build at opt-level 1), the one-rank run:

| case | device φ | device ∇φ | host f32 φ | host f32 ∇φ | device − host φ, ∇φ | host level calls |
| --- | ---: | ---: | ---: | ---: | --- | ---: |
| Yukawa, cube, κD = 1, ε = 1e-3, real charges, gradients, rank 0 empty | 2.20e-5 | 4.85e-5 | 2.20e-5 | 4.85e-5 | 3.13e-7, 1.60e-7 | 0 |
| Yukawa, clusters, κD = 30, ε = 1e-4, complex charges, separate targets | 7.54e-6 | 0.00e0 | 7.53e-6 | 0.00e0 | 1.09e-7, 0.00e0 | 0 |

At 2 and 4 ranks the same, each bit for bit the one-rank device f32 FMM (`run-mpi-tests.sh run … 1 2 4`, all passed). The
host level calls at kD = 100 + 2i are a level above Metal's shared memory for a kernel (on the host operator, its regions
moved).

### 4.2 CUDA (dps31, RTX A4000, x86_64 host)

The same cases on CUDA (one rank shown; dps31's MPI run at opt-level 1), the host reference with CUDA's machine class:

| case | device φ | device ∇φ | host f32 φ | host f32 ∇φ | device − host φ, ∇φ | host level calls |
| --- | ---: | ---: | ---: | ---: | --- | ---: |

Every kind on the device, no level call on the host operator. Also on dps31: the kernels' CUDA suite with the ignored tests
(133 passed), each kernel family's f32 check against its f64 call within 0.7–3.3·10⁻⁷ of the largest value (bounds
6·10⁻⁶–3·10⁻⁵); exec with `cuda` (every test executable passed) and its ignored gates (on the tree before the self-review
fixes, which changed no Laplace code and only f32's device tile sizing); `helmholtz_device` at 1, 2 and 4 ranks (526, 432
and 350 s at opt-level 1, the whole f64 suite with the f32 cases); validate's `device_fmm`. `mpi_exec` with `cuda` fails
at every rank count on a Laplace debug assertion (`tetraleaf-exec/src/device/calls.rs:331`, M2M's children 64 against the
view's 192) that `main` at dae85a58 fails identically on dps31: not this branch's (it changes no Laplace device code),
reported to the coordinating session.

## 5. Precision module (C17)

Kept: the device operator is generic over `DeviceScalar` (Laplace's), and the f32 path added two two-arm dispatches in
`precision`'s terms (`device::driver`, `open_device`); a sealed trait would rebind every Helmholtz item for no other gain.
