# S5: cubek-fft for the φ step (Helmholtz CH0.5)

Spike S5 of `docs/design/helmholtz-fmm-proposal.md` (§10 CH0.5, §6.5 "Transforms", §6.7 "Device:
cubek-fft, after spike S5", §8 R14, §12 D10), run on 2026-12-13 on branch `tbetcke/h-ch0-5`. Plan:
`docs/helmholtz/tasks/CH0.5.md`. A bounded measurement: D10 was signed off before it (2026-12-12:
the transform as a GEMM), so this report records the comparison and says whether a later task should
reopen D10. It asks for no sign-off.

## Summary

- **cubek-fft 0.3.1 is not accurate in f64.** Its twiddles take 2π from `core::f32::consts::PI`
  (`F::new(2.0 * PI)`, an f32 constant), so every f64 transform carries f32's error of π. The relative
  ℓ2 error per ring is 1.4·10⁻⁷ at N = 64 and 2.1·10⁻⁷ at N = 1024, against a double-double DFT, on the
  H100 and on the CPU runtime, in both directions. The GEMM is at 0.5–1.7·10⁻¹⁵, and the f64 product
  (the DFT as a sum on the host) at 0.4–1.2·10⁻¹⁵. As shipped, cubek-fft cannot serve an f64 φ step.
- **The same kernel with the constant fixed is accurate.** The spike restates cubek-fft's
  shared-memory kernel in two variants: 2π in f64 (per-butterfly cos and sin, as shipped), giving
  3.0–4.2·10⁻¹⁶; and twiddles from a table, giving 1.6–2.1·10⁻¹⁶. On the H100 both are within 1.2×
  of the GEMM's error on every case (on the CPU runtime 1.23×), and the table variant is below the
  product's.
- **Time on the H100, the census's mix.** The plan fixed one number before any run: the
  census-weighted ratio R = Σ s t_FFT / Σ s t_GEMM over the largest batches, with s each case's share of
  the census's transforms. The best accurate FFT, the table variant, gives **R = 0.598**. The f64-π
  variant gives 0.777. cubek-fft as shipped gives 0.831, but fails the accuracy pass. By the plan's
  reading (R ≤ 0.5 reopens), **D10 stays: keep the transform as a GEMM, nothing reopened.**
- **Where the FFT wins, and why that is not enough.** By power-of-two size, share-weighted, the
  table variant over the GEMM is:
  - N₂ = 64: 1.05, and N₂ = 128: 0.93. These sizes carry 68 % of the census's transforms.
  - N₂ = 256: 0.80, with 25 %.
  - N₂ = 512: 0.48, and N₂ = 1024: 0.26. These carry 7 %.

  At p ≥ 116 the FFT takes 0.13–0.42× the GEMM's time (0.13–0.24 at p ∈ {116, 121} and p ≥ 226,
  0.41–0.42 at p = 129 and 135, padded from 520 and 544 to 1024). But those are the coarse levels of
  W1 at kD ≥ 500, with a few hundred boxes. The low levels with many boxes have N_host = 52–108, where the
  GEMM's K = 2p + 1 ≈ N/2 costs no more than a padded FFT's log₂ N stages.
- **The per-butterfly twiddles cost 1.2–1.5× the table's time** at the large batches. cos and sin in
  f64 are not free on the H100, though they are not the "most of the gain" that §6.7 feared.
- **Power-of-two padding.**
  - Memory: 1.46–1.52× the signature bytes over the census (AVX-512, AVX2: 1.521; NEON: 1.458). It
    is up to 1.97× on one level, and every level-sized array on the grid is padded the same way. The
    largest level, W1 at kD = 1000, ε = 10⁻⁸, level 6, grows from 5.3 GB to 10.2 GB.
  - Time: the GEMM itself on the padded grid takes 1.0–1.92× its time on the host grid. So most of
    the FFT's loss at N₂ = 64–128 comes from the padding (the transform works on 64 or 128 samples
    where the GEMM needs 52 or 72), not from the method.
- **The GEMM is the spike's tiled kernel, not cubek-matmul.** In f64, cubek-matmul's CMMA strategies
  refuse every shape (as `spikes/cubecl-gemm` found). Its unit strategies run 1.7–3.2× (`DoubleUnit`)
  and 3.0–12.9× (`SimpleUnit`) slower than a plain shared-memory tiled kernel. The tiled kernel
  reaches 11 TFLOP/s at p = 249 and was the fastest GEMM on every case. Neither side is tuned: the
  FFT kernels run one transform per cube, and the GEMM uses no tensor cores (DMMA). R is a comparison
  of two first implementations.
- **The CPU runtime** (Grace, recorded, not read; CHA.19 removes it): the accuracy is the H100's, and the
  shared-memory FFTs take about 100–230× the GEMM's time at most sizes (R = 111 for the table variant;
  partly timed beside another project's builds; §5).
- **Upstream** (`docs/design/cubecl-upstream.md`, entry 7): the f32 π, with the twiddle table as
  its natural fix, and an f64 accuracy test. These are worth reporting to tracel-ai/cubek. Radix 3
  and 5, which would remove the padding, are what the low levels would need for the FFT to win there.

## 1. Set-up

The spike is `spikes/fft-device`, package `tetraleaf-spike-fft-device`, a member of the spikes
workspace. Its new dependency is `cubek-fft = "=0.3.1"` (signed off 2026-12-13, the user: "Spikes
workspace (Recommended)"). 0.3.1 is the release built on cubecl ^0.11.1, beside the pins `cubecl
=0.11.4` and `cubek-matmul`/`cubek-std` `=0.3.1`; `spikes/Cargo.lock` gained cubek-fft alone. The
double-double type is `spikes/truncation`'s `Dd`.

**Transforms** (S9's definitions, `spikes/fft-plans`). A ring holds K = 2p + 1 modes, μ = −p … p,
mode k in slot μ mod N.
- Synthesis (S → F's φ step): F(φⱼ) = Σ_μ c_μ e^{+iμφⱼ}.
- Analysis (F → R's): c_μ = Σⱼ F(φⱼ) e^{−iμφⱼ}.

Neither is scaled; data is f64 throughout.

**Paths.**
- **GEMM.** One real GEMM per batch and direction, on the host grid N (the census's "as built"),
  with a ring's real and imaginary parts adjacent in a row:
  - synthesis [M × 2K] · [2K × 2N];
  - analysis [M × 2N] · [2N × 2K].

  M is the batch's rings, and the matrix is built in f64 from exact index reduction. Three
  implementations: cubek-matmul's `SimpleUnit` and `DoubleUnit`, each named explicitly and checked
  to resolve f64 for every stage and register type; and `gemm:tiled`, a shared-memory kernel of
  16 × 16 units, 4 × 4 outputs each, k-tiles of 16, one fma accumulator per output (from
  `spikes/cubecl-gemm`'s `smem` kernel, for rectangular run-time shapes). The CMMA strategies
  refuse f64 ("No tile size", as in `spikes/cubecl-gemm`).
- **FFT**, on the power of two N₂ ≥ N:
  - synthesis: a scatter kernel into zeroed planes, then the transform;
  - analysis: the transform, then a gather of the 2K slots.

  The scatter and gather are timed with the transform. Transforms:
  - `fft:cubek`: cubek-fft 0.3.1's `cfft_launch_any_size`, i.e. its shared-memory kernel on every
    size here, one cube of min(N/2, units) per transform;
  - `fft:f64-pi`: that kernel restated on plain arrays (`kernels::fft_shared_kernel`, with
    attribution) with 2π read in f64;
  - `fft:table`: the same with cos and sin of 2πt/N read from a table of N/2 values per plane.

  The variants read plain arrays without bounds checks, where cubek-fft reads tensor views with
  `read_checked` and `write_checked`: their accuracy against `fft:cubek` isolates the π, their time
  (about 10 % faster for `fft:f64-pi`) does not.

**Cases** (`results/cases.md`). Every distinct (p, N_host) of S8's final-pass batch tables
(`spikes/census/results/final-batches-{avx512,avx2,neon}.md`): 41 pairs, p = 8 … 249, N_host = 36 …
1000, N₂ = 64 … 1024. Each runs at its largest and its smallest census batch (rings = boxes × (2p + 1)
per direction): 75 cases, in both directions. The largest batch is 2,266,460 rings (W1 at kD = 1000,
10⁻⁶, level 7, analysis). Each pair's share is its fraction of all census transforms (the three tables
together).

**Accuracy** (`run::accuracy`). 64 rings per (p, grid, direction): random modes for synthesis, and for
analysis their double-double synthesis rounded to f64 (band-limited, as F → R's input is). Each path's
output is compared with the double-double DFT on its own grid and with the f64 product on the same
grid. Measures: the largest relative ℓ2 error per ring, and max |error| / max |reference|. Every path
also ran on the host grid where N_host is not a power of two (the GEMMs) and on N₂ (all).

**Timing** (`run::time_row`, `device::time`). The inputs are resident: 64 random base rings repeated
over the batch on the device. The time is the median of 7 samples, each of 2^k launch sequences
between two `client.sync()` calls, with k doubled until a sample takes ≥ 50 ms. It is reported per ring
of each direction, and the tables sum synthesis and analysis.

| Machine | Device | Runs |
| --- | --- | --- |
| locust | NVIDIA GH200 480GB (H100, 232,448 B shared memory per cube, 1024 units), CUDA 12.6 through cubecl's LLVM NVPTX; Grace (72 Neoverse-V2) for the CPU runtime (65,536 B "shared", 72 units) | `spikes/fft-device/run.sh /data/ucahtbe/logs/ch0-5 all`, 2026-12-13 13:46–14:11 UTC, then `… cpu-times` 14:12–15:09 UTC, rustc 1.99.0. The CUDA timings ran 13:53:30–14:05:54 behind the quiet gate (the 1-minute load at most 1.6, no other cargo, tetraloma or harness process, the GPU ours alone; `results/locust/load.txt`). |
| the M6 | Apple M6, the CPU runtime | correctness only (`cargo test`, 145 s); no times |

Raw outputs are in `results/locust/`: `tests.txt`, `accuracy-cuda.md`, `accuracy-cpu.md`,
`times-cuda.md`, `times-cpu.md`, `load.txt`, `gate.txt`, `machine.txt`. Also `results/cases.md` and
`results/memory.md` (`s5 cases`, `s5 memory`). The tables below come from
`tools/helmholtz/tasks/ch0-5-tables.py spikes/fft-device/results/locust cuda` (and `cpu`).

## 2. Accuracy (CUDA)

The largest relative ℓ2 error per ring against the double-double DFT, over every p of each size, both
directions:

| N | product (host f64) | GEMM (all three) | fft:cubek | fft:f64-pi | fft:table |
| --- | --- | --- | --- | --- | --- |
| host grid (36 … 1000) | 1.14e-15 | 1.56e-15 | – | – | – |
| 64 | 4.30e-16 | 5.07e-16 | 1.43e-7 | 3.03e-16 | 1.64e-16 |
| 128 | 5.45e-16 | 6.95e-16 | 1.57e-7 | 3.45e-16 | 1.78e-16 |
| 256 | 6.72e-16 | 9.50e-16 | 1.74e-7 | 3.68e-16 | 1.91e-16 |
| 512 | 8.70e-16 | 1.22e-15 | 1.92e-7 | 3.99e-16 | 1.94e-16 |
| 1024 | 1.15e-15 | 1.69e-15 | 2.09e-7 | 4.17e-16 | 2.08e-16 |

Per path, against the plan's pass (≤ 10× the GEMM's error on the same (p, N, direction), and
≤ 10⁻¹³):

| path | direction | largest rel ℓ2 vs dd | largest ratio to the GEMM | pass |
| --- | --- | --- | --- | --- |
| gemm (each) | synthesis / analysis | 1.13e-15 / 1.69e-15 | – | yes |
| fft:cubek | synthesis / analysis | 2.09e-7 / 2.04e-7 | 5.6e8 / 2.9e8 | **no** |
| fft:f64-pi | synthesis / analysis | 4.17e-16 / 3.93e-16 | 1.15 / 0.65 | yes |
| fft:table | synthesis / analysis | 2.08e-16 / 1.66e-16 | 0.64 / 0.32 | yes |

The three GEMMs give the same errors to three digits on every case: they sum in the same k order. The
FFT variants' distance from the f64 product is the product's own error (≤ 1.2·10⁻¹⁵). The test suite
(`tests/correctness.rs`) holds every path but `fft:cubek` within 10⁻¹³ of the double-double DFT, the
scatter and gather bit for bit to host loops, and a round trip to 10⁻¹³, on the CPU runtime (the M6 and
Grace) and on CUDA (locust, the ignored test; `results/locust/tests.txt`).

## 3. Time (CUDA)

ns per ring, synthesis plus analysis, at the census's largest batch for each (p, N_host). The best GEMM
was `gemm:tiled` on every case. r = FFT / GEMM. The "GEMM pow2 / host" column is the GEMM on the
padded grid over the GEMM on the host grid.

| p | N host | N₂ | GEMM | cubek | f64-pi | table | r f64-pi | r table | f64-pi / table | GEMM pow2 / host |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 8 | 36 | 64 | 2.17 | 4.91 | 4.39 | 2.99 | 2.02 | 1.38 | 1.47 | 1.27 |
| 12 | 52 | 64 | 2.75 | 4.79 | 4.28 | 2.93 | 1.56 | 1.07 | 1.46 | 1.07 |
| 14 | 60 | 64 | 2.95 | 4.84 | 4.32 | 2.97 | 1.46 | 1.01 | 1.45 | 1.00 |
| 15 | 64 | 64 | 3.11 | 4.95 | 4.43 | 3.06 | 1.42 | 0.98 | 1.45 | – |
| 17 | 72 | 128 | 5.92 | 10.19 | 9.31 | 6.69 | 1.57 | 1.13 | 1.39 | 1.57 |
| 22 | 92 | 128 | 7.59 | 10.28 | 9.39 | 6.76 | 1.24 | 0.89 | 1.39 | 1.32 |
| 26 | 108 | 128 | 10.07 | 10.38 | 9.49 | 6.87 | 0.94 | 0.68 | 1.38 | 1.07 |
| 32 | 132 | 256 | 17.06 | 22.28 | 21.37 | 16.95 | 1.25 | 0.99 | 1.26 | 1.74 |
| 41 | 168 | 256 | 23.02 | 22.53 | 21.62 | 17.18 | 0.94 | 0.75 | 1.26 | 1.42 |
| 59 | 240 | 256 | 49.33 | 25.14 | 24.49 | 18.73 | 0.50 | 0.38 | 1.31 | 1.04 |
| 65 | 264 | 512 | 56.35 | 50.25 | 47.08 | 38.35 | 0.84 | 0.68 | 1.23 | 1.86 |
| 121 | 488 | 512 | 174.26 | 51.77 | 48.66 | 39.80 | 0.28 | 0.23 | 1.22 | 1.02 |
| 129 | 520 | 1024 | 202.75 | 116.80 | 107.92 | 85.65 | 0.53 | 0.42 | 1.26 | 1.92 |
| 249 | 1000 | 1024 | 707.07 | 120.40 | 111.56 | 89.02 | 0.16 | 0.13 | 1.25 | 1.01 |

(Selected rows; every case, both batches, is in `results/locust/times-cuda.md` and the script's full
table.) Share-weighted by power-of-two size:

| N₂ | census share | GEMM | fft:table | fft:f64-pi | fft:cubek | table / GEMM | f64-pi / GEMM |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 64 | 0.317 | 2.82 | 2.97 | 4.33 | 4.84 | 1.05 | 1.53 |
| 128 | 0.362 | 7.30 | 6.77 | 9.42 | 10.30 | 0.93 | 1.29 |
| 256 | 0.248 | 21.32 | 17.13 | 21.61 | 22.52 | 0.80 | 1.01 |
| 512 | 0.057 | 81.11 | 38.73 | 47.50 | 50.64 | 0.48 | 0.59 |
| 1024 | 0.016 | 338.93 | 86.63 | 108.97 | 117.82 | 0.26 | 0.32 |

The summary, over the largest batches (41 cases, the whole census share):

| FFT path | accuracy pass | R = Σ s t_FFT / Σ s t_GEMM | share-weighted mean of r |
| --- | --- | --- | --- |
| fft:cubek | **no** | 0.831 | 1.411 |
| fft:f64-pi | yes | 0.777 | 1.293 |
| fft:table | yes | **0.598** | 0.937 |

Notes on the times:
- **Small batches are launch-bound.** At about a thousand rings per direction, both sides take
  13–22 ns per ring whatever N, and r is near 1: p = 9, 11 and 15 at their smallest batch
  (1,064–1,736 rings per direction), r (table) 0.92–1.26. At p = 19, 22 and 26's smallest batches (390–530 rings
  per direction) the GEMM takes about 80 ns per ring against the FFT's 39–65 (r 0.49–0.81): the
  tiled GEMM's grid has too few cubes there. These batches carry a negligible share of R.
- **cubek-matmul against the tiled kernel** (the largest batches, both directions): `DoubleUnit`
  takes 1.71–3.18× (median 1.87) and `SimpleUnit` 2.95–12.90× (median 4.09) the tiled kernel's time.
- **Bandwidth.** At p = 12 the tiled GEMM moves the input and output rows (1.2 kB per ring) at about
  0.8 TB/s. The table FFT moves the padded planes through global memory twice (scatter, then
  transform: about 3.5 kB per ring) at about 2.2 TB/s. A transform that read the modes and wrote only
  the live slots would save part of that. This was not measured.

## 4. The padding

**Memory** (`results/memory.md`, from the census tables, no run). Per level, the signature bytes of the
converted boxes are (sources + targets) × rings × N × 16 B. Every array on the grid scales by
N₂ / N_host, and that includes the transfer functions and the diagonal pairs' buffers.

| class | levels | Σ host grid | Σ power of two | ratio | per-level ratio | largest level |
| --- | --- | --- | --- | --- | --- | --- |
| AVX-512 | 220 | 80.7 GB | 122.7 GB | 1.521 | 1.000–1.969 | W1 kD 1000 10⁻⁸ level 6: 5.25 → 10.19 GB |
| AVX2 | 227 | 81.1 GB | 123.4 GB | 1.521 | 1.000–1.969 | the same |
| NEON | 138 | 9.0 GB | 13.1 GB | 1.458 | 1.000–1.969 | W3 (10⁶) kD 500 10⁻⁸ level 3: 0.77 → 1.28 GB |

These are whole-level sizes, before the distribution over ranks.

**Time.** The "GEMM pow2 / host" column above is 1.00–1.92. The time a transform on the padded grid
loses comes from the extra samples, not from the FFT. At N₂ = 64 and 128, where 68 % of the
transforms are, the padding is what keeps the table FFT from beating the GEMM.

## 5. The CPU runtime (Grace)

Recorded, not read (the plan; CHA.19 removes the runtime). `results/locust/accuracy-cpu.md` (16 rings per
(p, grid, direction)) and `times-cpu.md`: the largest batches, capped at 2¹² rings per direction. A first run
at 2¹⁶ was stopped after 33 rows, when one FFT launch had taken 9.6 s (`times-cpu-65536-stopped.md`). The
paths run here are the library GEMMs and the three FFTs; `gemm:tiled` was left out, because its 256-unit
cubes with barriers are emulated very slowly there (`spikes/cubecl-gemm`). The CPU runtime reports 65,536 B
of "shared memory" and 72 units per cube. The timings ran 14:16:50–15:09 UTC behind the quiet gate, but from
14:37 to 15:03 another project's builds (tetraloma's `cargo test --no-run`, under the same account) ran beside
them, with the 1-minute load up to 93 (`results/locust/load.txt`): the rows from about N₂ = 256 on were timed
on a busy node. They were not rerun, as the plan reads none of them.

**Accuracy.** The same as on the H100. cubek-fft gives 1.3–2.1·10⁻⁷ (N = 64 … 1024), `fft:f64-pi`
3.0–4.2·10⁻¹⁶, `fft:table` 1.6–2.0·10⁻¹⁶, the GEMMs 0.5–1.6·10⁻¹⁵ and the product 0.4–1.1·10⁻¹⁵. The pass
is the same too (`fft:f64-pi` up to 1.23× the GEMM's error, `fft:table` 0.67×).

**Time.** Every FFT path takes 5.5–2,800× the best GEMM's time (`SimpleUnit` here; most rows 100–230×,
the outliers in the busy window), and R is 111 (table), 147 (f64-pi) and 130 (cubek):
- the shared-memory FFT runs one cube of min(N/2, 72) units per transform, with a barrier per stage, which
  the CPU runtime emulates;
- a launch over 4,096 rings takes 0.2–3 s, so many rows are single samples (the 2 s rule of
  `device::time`), and the FFT columns scatter by up to 4× between neighbouring sizes;
- the ratio falls to 6–12 only at N₂ = 1024, where the GEMM's K N grows.

The CPU runtime is no place for this FFT. Nothing here bears on D10, which is about the GPU.

## 6. The outputs §10 asks for

- **f64 accuracy against the product and an extended-precision DFT** (§2, §5). cubek-fft 0.3.1: 1.4–2.1·10⁻⁷,
  from its f32 π. Fixed: 3·10⁻¹⁶ (f64 π) and 2·10⁻¹⁶ (table), within the product's error.
- **Time against the transform as a GEMM, N_φ = 64 to 1024, at S8's batch sizes, on the GH200 and the
  CPU runtime** (§3, §5). R = 0.598 at best on the GH200, the FFT ahead at N₂ ≥ 256 and level at
  N₂ = 64–128; R = 111 on the CPU runtime.
- **The cost of the per-butterfly twiddles** (§3). 1.2–1.5× a twiddle table's time.
- **The cost of power-of-two padding, in time and memory** (§3, §4). The memory is 1.46–1.52× over
  the census, up to 1.97× per level. The time is up to 1.92× for the same method.
- **Adopt, contribute upstream, or keep the GEMM** (D10, signed off: keep).
  - The measurement supports keeping the GEMM. By the plan's rule, R > 0.5, so no later task is
    recommended to reopen D10.
  - What would change that: a radix-3 and radix-5 FFT on the host's smooth grids (no padding), a
    fused scatter or gather, and the φ step's share of a device run. That share is 1–2 % on the host
    (CH4.1a, S9), and CH7.4 measures it on the device.
  - Contribute upstream: the f32 π (entry 7 of `docs/design/cubecl-upstream.md`), a twiddle table,
    and an f64 accuracy test.
- **For CH7.4** (the device transform as a GEMM): cubek-matmul offers no f64 CMMA, and its f64 unit
  strategies run 1.7–13× slower than a plain tiled kernel. The transform's GEMM wants a hand-written
  kernel, as the Laplace translations have.

## 7. Caveats

- **Both implementations are first versions.** The GEMM uses no tensor cores: H100 f64 DMMA is not
  reachable through cubek-matmul 0.3.1. The FFT runs one transform per cube with a barrier per stage.
  Tuning either moves R.
- **Times are the φ step alone**, with data resident. The θ (Legendre) step, the transfers and the
  layout a real level needs are left out, and so is the cost of keeping the device's signatures on N₂
  through the diagonal M2L.
- **One device.** The FFT kernels' shared-memory path covers N ≤ 8192 on the H100. Other GPUs, or
  cubek-fft's four-step path, may round and time differently.
- **The tiled GEMM computes in tiles of 64 output columns and 16 k.** At small N the host-grid GEMM
  already does padded work (synthesis at N = 52 or 60 computes 128 columns, as at N₂ = 64), so "GEMM
  pow2 / host" understates what the padding would cost a tighter GEMM, and slightly favours the FFT
  at N₂ = 64–128. The conclusion does not change: at those sizes the FFT does not beat the GEMM.
- **Deviations from the plan.** 41 pairs, p = 8 … 249 (the plan's 40 and p = 7 were a miscount of the
  census tables, `results/cases.md`); accuracy on separate batches of 64 rings (16 on the CPU runtime)
  per (p, grid, direction) rather than sampled rings of each case's batch (the error of a ring does not
  depend on its batch on the shared-memory path); rayon in place of num-complex; the CPU runtime's
  batches capped at 2¹² rings, not 2¹⁶ (§5).
- **The cases are the census's default trees** (S8's §2.7), and R weights by their transforms. A
  workload dominated by the coarse levels (kD ≥ 500, few boxes) would favour the FFT more.
