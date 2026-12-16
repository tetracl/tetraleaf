# Helmholtz CH7.5e: the device `Auto` on `PlaneWave`

Helmholtz task CH7.5e ([docs/helmholtz/tasks/CH7.5e.md](../../docs/helmholtz/tasks/CH7.5e.md)); roadmap
"CH7.5e The device `Auto` on `PlaneWave`" (CH7.5c's question 2); proposal §2 (constraint 1). It measures the Laplace
device FMM's `M2lStrategy::Auto` as the static rule resolved it (`Dense` at every p on CUDA, Phase 4S decision 9)
against `PlaneWave` on merge and shift (`DevicePlaneWave::Kernels`, CH7.5c's default), with `Auto`'s near pairs, and
reads the rule the plan stated before the runs. CUDA only (the plan to H9.G, decision 3: no timed run on the M6; Metal
and the CPU runtime keep their rules).

Measured on **locust** (NVIDIA GH200: the H100, CUDA 12.6; 72 Neoverse-V2 cores; `tools/gh200/`), 2026-12-15 22:41 to
2026-12-16 02:12 UTC, source 2c053e90 (the static rule `main`'s), release build, rustc 1.99.0, CubeCL 0.11.4, every
BLAS thread variable at 1, one rank; the GPU free of other compute processes before every launch and the other
processes at most 1.5 cores (the script's gate, `QUIET` 150 %), none above 1.3 cores during a launch; load average
at most 2.6.

## Summary

1. **`PlaneWave` wins on CUDA wherever it was measured from p = 6**: the evaluation takes 0.37–0.93× `Auto`'s
   (today's `Dense`) at f64 p = 6 to 20 and 0.66–0.93× at f32 p = 6 to 10 at N = 10⁶ and 10⁷ on the cube and the
   Plummer sphere (medians of three launches); M2L alone 0.15–0.61×. At N = 10⁴ and 10⁵ it is at most 1.00× (the
   median) in that range, so the rule needs no N term: CH7.5c's losses at N = 10⁵ came from the two strategies' own near
   pairs, which `Auto` does not have (its cost model is the host rule's whatever the device resolves to).
2. **At p = 4 `Dense` holds**: 1.07× in f64 at N = 10⁶ on the cube (Dense faster), a tie in f32 (≤ 1.00).
3. **Errors**: `PlaneWave`'s φ and ∇φ errors at the samples within 1.067× `Auto`'s at every case run (largest at f64
   p = 12), so within CH7.5b's 1.1 at every p the rule takes, including those CH7.5b did not run (f64 p = 6, 7, 10, 14,
   16, 20; f32 p = 6, 7, 10). The near pairs (W and X converted) were the same in every launch.
4. **Builds**: at p ≥ 12 `PlaneWave` needs no dense tables; with a table cache the builds differ by less than 0.6 s
   at N = 10⁶ (Auto 2.05–2.64 s, PlaneWave 1.97–2.03 s at f64 p = 12 to 20); without one the dense build at f64 p = 20
   took 32 s on locust's Grace once (the smoke run).
5. **Proposed rule** (the PR's question 1): on CUDA `Auto` resolves to `PlaneWave` at f64 p = 6 to 20 and f32 p = 6 to
   10 (the largest f32 degree measured), `Dense` at the others; where it gives `PlaneWave` the strategy decision is
   not tuned and a cached strategy does not override it; Metal and the CPU runtime unchanged.

## 1. Method

`layout_sweep --part auto` (this task; its module docs). Per launch one precision, distribution and N (the C3.3 cube or
Plummer sphere, sources equal to targets, `max_level` 16, 64 points per leaf, gradients on, one charge vector) and
every p of the list; per p four builds in A B B A order: A `Auto` (the static rule, `Dense` on CUDA), B `PlaneWave` with
`DevicePlaneWave::Kernels` and `cost_model(CostModel::calibrated(Auto, ..))`, so that both convert the same W and X
pairs (checked per build). Each build: its wall time, a first evaluation (the warm-up, and the errors: relative ℓ2 of φ
and ∇φ at the 1,000 sampled targets of C3.3 against the f64 direct sum, `fmm_accuracy::Oracle`), then ten timed
evaluations (`Fmm::evaluate`: charges up and output down included); a side's evaluation is the median of its 20. M2L is
the `KindTiming::Device` total (CUDA events) of one more build per side, the median of ten after two warm-ups. A case's
ratio is the median over its three launches of B over A. Launches: `tools/helmholtz/ch7-5e-runs.sh sweep` (48, all exit
0), the three rounds the outermost loop.

The decision rule, stated in the plan before the runs: (1) errors within 1.1× at every N; (2) a p enters where the ratio
is ≤ 0.97 on both distributions at N = 10⁶ (and 10⁷ where run), the contiguous range ending at the largest measured p;
(3) an N term only if a smaller N gives > 1.03 at an entered p; (4) 0.97 < ratio ≤ 1.03 stays `Dense`.
`tools/helmholtz/ch7-5e-tables.py` applies it.

## 2. Tables

The tables script's output (ratios PlaneWave / Auto; "(3)" the launches; the absolute times of the cube at 10⁶ in the
"errors and builds" tables). At N = 10⁷ (ms, the median launch): the cube at f64 p = 8 789 → 698, p = 12 1,176 → 813,
p = 16 2,141 → 1,016, p = 20 3,202 → 1,433; the Plummer sphere 916 → 750, 1,631 → 932, 3,492 → 1,324, 5,531 → 2,075.

### f64: evaluation, PlaneWave / Auto (today), median of the launches [min–max]

| p | cube 1e+04 | cube 1e+05 | cube 1e+06 | cube 1e+07 | plummer 1e+04 | plummer 1e+05 | plummer 1e+06 | plummer 1e+07 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 1.01 [1.01–1.02] (3) | 0.97 [0.94–0.97] (3) | 1.07 [0.84–1.08] (3) | – | 0.99 [0.99–0.99] (3) | 0.97 [0.96–0.97] (3) | 0.97 [0.92–1.15] (3) | – |
| 6 | 0.97 [0.97–0.98] (3) | 0.94 [0.93–0.95] (3) | 0.93 [0.87–0.94] (3) | – | 0.99 [0.99–1.04] (3) | 0.96 [0.95–0.96] (3) | 0.93 [0.91–0.94] (3) | – |
| 7 | 0.77 [0.69–0.78] (3) | 0.77 [0.77–0.77] (3) | 0.82 [0.78–0.82] (3) | – | 0.85 [0.85–0.85] (3) | 0.82 [0.81–0.83] (3) | 0.78 [0.75–0.81] (3) | – |
| 8 | 0.89 [0.89–0.90] (3) | 0.80 [0.78–0.81] (3) | 0.83 [0.73–0.84] (3) | 0.88 [0.88–0.88] (3) | 0.92 [0.92–0.92] (3) | 0.86 [0.85–0.86] (3) | 0.81 [0.81–0.85] (3) | 0.82 [0.81–0.82] (3) |
| 10 | 0.90 [0.90–0.91] (3) | 0.76 [0.76–0.77] (3) | 0.80 [0.76–0.83] (3) | – | 0.94 [0.90–0.94] (3) | 0.84 [0.84–0.86] (3) | 0.75 [0.75–0.76] (3) | – |
| 12 | 0.79 [0.79–0.79] (3) | 0.58 [0.57–0.58] (3) | 0.62 [0.59–0.65] (3) | 0.69 [0.69–0.70] (3) | 0.83 [0.83–0.83] (3) | 0.68 [0.68–0.68] (3) | 0.56 [0.54–0.57] (3) | 0.57 [0.57–0.57] (3) |
| 14 | 0.77 [0.77–0.77] (3) | 0.55 [0.55–0.56] (3) | 0.59 [0.58–0.59] (3) | – | 0.83 [0.83–0.83] (3) | 0.65 [0.65–0.65] (3) | 0.53 [0.52–0.54] (3) | – |
| 16 | 0.62 [0.62–0.62] (3) | 0.38 [0.38–0.38] (3) | 0.39 [0.39–0.39] (3) | 0.48 [0.47–0.48] (3) | 0.68 [0.68–0.70] (3) | 0.47 [0.47–0.48] (3) | 0.37 [0.36–0.38] (3) | 0.38 [0.38–0.38] (3) |
| 18 | 0.63 [0.63–0.63] (3) | 0.39 [0.39–0.40] (3) | 0.42 [0.42–0.42] (3) | – | 0.70 [0.70–0.72] (3) | 0.49 [0.49–0.49] (3) | 0.39 [0.39–0.40] (3) | – |
| 20 | 0.65 [0.65–0.65] (3) | 0.38 [0.38–0.38] (3) | 0.38 [0.37–0.39] (3) | 0.45 [0.44–0.45] (3) | 0.71 [0.71–0.71] (3) | 0.48 [0.48–0.48] (3) | 0.38 [0.38–0.38] (3) | 0.38 [0.37–0.38] (3) |

### f64: M2L, PlaneWave / Auto (today), median of the launches [min–max]

| p | cube 1e+04 | cube 1e+05 | cube 1e+06 | cube 1e+07 | plummer 1e+04 | plummer 1e+05 | plummer 1e+06 | plummer 1e+07 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 1.05 [1.04–1.05] (3) | 0.76 [0.76–0.76] (3) | 0.69 [0.69–0.69] (3) | – | 0.94 [0.94–1.42] (3) | 0.73 [0.72–0.73] (3) | 0.73 [0.72–0.73] (3) | – |
| 6 | 1.11 [1.11–1.11] (3) | 0.72 [0.72–0.72] (3) | 0.55 [0.55–0.55] (3) | – | 1.11 [1.11–1.11] (3) | 0.75 [0.75–0.75] (3) | 0.59 [0.59–0.59] (3) | – |
| 7 | 0.49 [0.49–0.49] (3) | 0.35 [0.35–0.35] (3) | 0.28 [0.28–0.28] (3) | – | 0.63 [0.63–0.63] (3) | 0.38 [0.38–0.38] (3) | 0.30 [0.30–0.30] (3) | – |
| 8 | 0.68 [0.68–0.69] (3) | 0.41 [0.41–0.42] (3) | 0.33 [0.33–0.33] (3) | 0.32 [0.32–0.32] (3) | 0.74 [0.74–0.74] (3) | 0.49 [0.49–0.50] (3) | 0.35 [0.35–0.35] (3) | 0.33 [0.33–0.33] (3) |
| 10 | 0.77 [0.77–0.79] (3) | 0.44 [0.44–0.44] (3) | 0.36 [0.36–0.36] (3) | – | 0.85 [0.85–0.86] (3) | 0.53 [0.53–0.53] (3) | 0.36 [0.36–0.36] (3) | – |
| 12 | 0.54 [0.54–0.54] (3) | 0.26 [0.26–0.26] (3) | 0.21 [0.21–0.21] (3) | 0.20 [0.20–0.20] (3) | 0.56 [0.56–0.56] (3) | 0.33 [0.33–0.33] (3) | 0.21 [0.21–0.21] (3) | 0.21 [0.21–0.21] (3) |
| 14 | 0.50 [0.50–0.50] (3) | 0.29 [0.29–0.29] (3) | 0.25 [0.25–0.25] (3) | – | 0.54 [0.54–0.54] (3) | 0.33 [0.33–0.33] (3) | 0.25 [0.25–0.25] (3) | – |
| 16 | 0.33 [0.33–0.33] (3) | 0.19 [0.19–0.19] (3) | 0.16 [0.16–0.16] (3) | 0.15 [0.15–0.16] (3) | 0.34 [0.34–0.34] (3) | 0.22 [0.22–0.22] (3) | 0.16 [0.16–0.16] (3) | 0.16 [0.16–0.16] (3) |
| 18 | 0.38 [0.38–0.38] (3) | 0.22 [0.22–0.22] (3) | 0.21 [0.21–0.21] (3) | – | 0.40 [0.40–0.40] (3) | 0.26 [0.26–0.26] (3) | 0.21 [0.21–0.21] (3) | – |
| 20 | 0.40 [0.40–0.40] (3) | 0.23 [0.23–0.23] (3) | 0.21 [0.21–0.21] (3) | 0.21 [0.21–0.21] (3) | 0.43 [0.43–0.43] (3) | 0.27 [0.27–0.27] (3) | 0.22 [0.22–0.22] (3) | 0.22 [0.22–0.23] (3) |

### f64: errors and builds

| p | errors PlaneWave / Auto, largest (φ, ∇φ) | near pairs kept | Auto ms 10^6 cube | PlaneWave ms 10^6 cube | Auto build s 10^6 | PlaneWave build s 10^6 |
| ---: | ---: | --- | ---: | ---: | ---: | ---: |
| 4 | 1.006 | yes | 41.70 | 43.92 | 1.94 | 1.94 |
| 6 | 1.003 | yes | 49.04 | 45.75 | 1.92 | 1.95 |
| 7 | 1.006 | yes | 58.61 | 47.94 | 1.88 | 1.98 |
| 8 | 1.018 | yes | 55.96 | 45.82 | 1.93 | 1.97 |
| 10 | 1.009 | yes | 69.32 | 54.88 | 1.96 | 1.95 |
| 12 | 1.067 | yes | 98.66 | 60.83 | 2.05 | 1.97 |
| 14 | 1.051 | yes | 125.42 | 73.06 | 2.16 | 1.97 |
| 16 | 0.967 | yes | 211.88 | 83.56 | 2.22 | 2.00 |
| 18 | 0.980 | yes | 258.69 | 108.99 | 2.36 | 2.04 |
| 20 | 0.970 | yes | 334.20 | 128.47 | 2.64 | 2.03 |

### f64: the rule

- PlaneWave at p = 6–20, no N term
- p = 4: Dense faster (1.072 at N >= 10^6)

### f32: evaluation, PlaneWave / Auto (today), median of the launches [min–max]

| p | cube 1e+04 | cube 1e+05 | cube 1e+06 | cube 1e+07 | plummer 1e+04 | plummer 1e+05 | plummer 1e+06 | plummer 1e+07 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 0.98 [0.98–0.99] (3) | 0.96 [0.95–0.97] (3) | 0.96 [0.96–0.99] (3) | – | 0.97 [0.97–0.97] (3) | 0.96 [0.95–0.96] (3) | 1.00 [0.93–1.03] (3) | – |
| 6 | 1.00 [1.00–1.00] (3) | 0.94 [0.86–0.95] (3) | 0.92 [0.87–0.99] (3) | – | 0.99 [0.99–0.99] (3) | 0.94 [0.93–0.94] (3) | 0.93 [0.91–0.93] (3) | – |
| 7 | 0.99 [0.99–1.00] (3) | 0.93 [0.68–0.94] (3) | 0.92 [0.90–0.92] (3) | – | 1.00 [0.99–1.09] (3) | 0.94 [0.93–0.95] (3) | 0.91 [0.87–0.98] (3) | – |
| 8 | 0.88 [0.87–0.88] (3) | 0.82 [0.82–0.83] (3) | 0.80 [0.80–0.81] (3) | 0.89 [0.89–0.90] (3) | 0.94 [0.93–0.94] (3) | 0.86 [0.86–0.87] (3) | 0.76 [0.76–0.79] (3) | 0.82 [0.82–0.82] (3) |
| 10 | 0.79 [0.75–0.81] (3) | 0.68 [0.67–0.68] (3) | 0.67 [0.65–0.72] (3) | – | 0.80 [0.78–0.81] (3) | 0.76 [0.76–0.77] (3) | 0.66 [0.63–0.66] (3) | – |

### f32: M2L, PlaneWave / Auto (today), median of the launches [min–max]

| p | cube 1e+04 | cube 1e+05 | cube 1e+06 | cube 1e+07 | plummer 1e+04 | plummer 1e+05 | plummer 1e+06 | plummer 1e+07 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 0.95 [0.93–0.97] (3) | 0.74 [0.73–0.74] (3) | 0.76 [0.76–0.76] (3) | – | 0.86 [0.85–0.87] (3) | 0.73 [0.72–0.73] (3) | 0.77 [0.77–0.77] (3) | – |
| 6 | 1.04 [1.04–1.04] (3) | 0.71 [0.67–0.71] (3) | 0.59 [0.59–0.59] (3) | – | 0.96 [0.96–0.96] (3) | 0.69 [0.69–0.76] (3) | 0.61 [0.61–0.61] (3) | – |
| 7 | 1.04 [1.03–1.05] (3) | 0.71 [0.71–0.71] (3) | 0.55 [0.55–0.55] (3) | – | 1.01 [1.00–1.30] (3) | 0.69 [0.67–0.69] (3) | 0.58 [0.58–0.58] (3) | – |
| 8 | 0.73 [0.72–0.73] (3) | 0.46 [0.46–0.46] (3) | 0.35 [0.35–0.35] (3) | 0.33 [0.33–0.33] (3) | 0.80 [0.79–0.82] (3) | 0.50 [0.50–0.50] (3) | 0.37 [0.37–0.37] (3) | 0.35 [0.35–0.35] (3) |
| 10 | 0.56 [0.56–0.56] (3) | 0.33 [0.33–0.33] (3) | 0.28 [0.28–0.28] (3) | – | 0.57 [0.57–0.57] (3) | 0.38 [0.38–0.38] (3) | 0.28 [0.28–0.28] (3) | – |

### f32: errors and builds

| p | errors PlaneWave / Auto, largest (φ, ∇φ) | near pairs kept | Auto ms 10^6 cube | PlaneWave ms 10^6 cube | Auto build s 10^6 | PlaneWave build s 10^6 |
| ---: | ---: | --- | ---: | ---: | ---: | ---: |
| 4 | 1.006 | yes | 24.28 | 23.62 | 1.92 | 1.91 |
| 6 | 1.003 | yes | 26.95 | 25.93 | 1.87 | 1.93 |
| 7 | 1.006 | yes | 28.45 | 26.10 | 1.83 | 1.90 |
| 8 | 1.018 | yes | 33.17 | 26.42 | 2.10 | 1.90 |
| 10 | 1.007 | yes | 43.94 | 29.63 | 1.88 | 1.91 |

### f32: the rule

- PlaneWave at p = 6–10, no N term
- p = 4: tie (0.996 at N >= 10^6), stays Dense


## 3. The rule and what it changes

- `tetraleaf_exec::tune::static_strategy`: on CUDA `PlaneWave` at `CUDA_PLANE_WAVE_F64` (6..=20) and `CUDA_PLANE_WAVE_F32`
  (6..=10), `Dense` elsewhere; Metal and the CPU runtime as before. The tuner records the strategy decision as static
  (`Candidate::PlaneWave`, never timed or stored) where the rule gives `PlaneWave`, before any cache is read.
- Not changed: the host's `Auto` (bit for bit), Metal's and the CPU runtime's static rule, every named strategy, the
  near pairs under `Auto` on CUDA (the cost model is the host rule's), the tuner's candidate sets
  (`CANDIDATE_SET_VERSION` unchanged).
- Changed on CUDA by design: an `Auto` FMM at f64 p = 6 to 20 or f32 p = 6 to 10 runs merge and shift; its output is
  `PlaneWave`'s (within 1.07× `Dense`'s errors here), no longer `Dense`'s bits.
- Not measured: f32 above p = 10 (keeps `Dense`), Rotation (Phase 4S T7: slower than `Dense` at every p on the H100),
  the near rule's cost model on the device (an off-list follow-up, CH7.5g, signed off at the plan).

## 4. D9 and the gates

See §5 (filled from the runs after the rule: `tetraleaf-bench --backend cuda` A B B A against `main`, and the CUDA
gates).

## 6. Reproducing

```sh
# locust, after tools/gh200/sync.sh; in the environment (tools/gh200/env.sh):
cargo build --release -p tetraleaf-validate --features cuda --example layout_sweep
cp target/release/examples/layout_sweep /data/ucahtbe/runs/ch7-5e/layout_sweep-2c053e90
tools/helmholtz/ch7-5e-runs.sh sweep /data/ucahtbe/runs/ch7-5e/layout_sweep-2c053e90 \
    /data/ucahtbe/runs/ch7-5e/tables /data/ucahtbe/runs/ch7-5e/sweep
# on the Mac, after fetching the outputs:
tools/helmholtz/ch7-5e-tables.py <sweep dir>
```

Raw outputs: `~/projects/fmm-archive/locust/ch7-5e/sweep/` (not in the repository).
