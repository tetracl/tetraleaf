# CH0.5 S5: cubek-fft for the φ step

Started 2026-12-13 on `tbetcke/h-ch0-5`. Roadmap: "CH0.5 S5: cubek-fft for the φ step" (H0; the
locust lane, item 22, after CH7.5f). Proposal: §10 CH0.5; §6.5 ("Transforms"), §6.7 ("Device:
cubek-fft, after spike S5", "Grid sizes"), §8 R14, §12 D10.

## Goal
Measure, on locust's H100 and on the CubeCL CPU runtime, cubek-fft's batched complex FFT against
the φ transform written as a GEMM, in f64, at the census's (N_φ, batch) points, so that the report
can say whether a later task should reopen D10 (signed off 2026-12-12: the transform as a GEMM).

## Acceptance (proposal §10, verbatim)
"f64 accuracy against the product transform in f64 and an extended-precision DFT; time against the
transform as a GEMM, N_φ = 64 to 1024 at the batch sizes of S8's final pass (amended at CH0.8b), on
the GH200 and the CPU runtime; the cost of the per-butterfly twiddles and of power-of-two padding, in
time and memory; adopt, contribute upstream, or keep the GEMM (D10; signed off before the spike, the
GEMM, so the spike is a bounded measurement: amended at the plan of 2026-12-12)"

The roadmap's line adds: one session; the report says whether a later task should reopen D10; no
sign-off; CH7.4 does not wait for it.

## What the source already says (cubek-fft 0.3.1, read 2026-12-13)
0.3.1 (2026-10-20) is the release built on cubecl ^0.11.1 beside the workspace's cubek 0.3.1 pins
(0.4.0-pre.3 follows the cubecl 0.12 pre-releases, not taken). `cfft` takes split planes and runs
batched transforms along one dimension of a contiguous tensor: one cube per transform in shared
memory up to the device's per-cube limit (`max_shared_fft_n`: 2 · 8 · N bytes, so N ≤ 8192 in f64
on the H100), else a four-step path. Powers of two only (asserted). Each butterfly computes its
twiddle as cos and sin of `sign · 2π · j / m`, **with 2π from `core::f32::consts::PI` cast to F**:
in f64 the angle carries f32's error of π (relative 2.8·10⁻⁸), so the f64 transform is expected to
be accurate to about 10⁻⁷, not 10⁻¹⁵. The spike measures this; it is the first item for the report's
"contribute upstream".

## Read first
- Proposal §6.5 "Transforms", §6.7 (the device part, "Grid sizes"), R14, D10.
- `spikes/census/SPIKE_REPORT.md` §2.7 and `results/final-batches-{avx512,avx2,neon}.md` (the cases).
- `spikes/fft-plans/` (S9): the layout, synthesis and analysis (`naive_synthesis`,
  `naive_analysis`), the slot μ mod N_φ, the report's form.
- `spikes/truncation/src/real.rs` (`Dd`, `sin_cos`): the double-double reference.
- `tetraleaf-kernels/src/translate.rs`, "The library GEMM" and `library_gemm`: cubek-matmul's launch
  and the input-precision guard; `spikes/cubecl-gemm/src/bench.rs` (timing with `client.sync()`).
- cubek-fft 0.3.1's `src/fft/{cfft,fft_parallel,limits}.rs`.

## Changes
Spike only; no product crate, root manifest or root lock file changes.
- A new spike `spikes/fft-device/` (package `tetraleaf-spike-fft-device`), a member of the spikes
  workspace. Features `cpu` (default) and `cuda`, as `cubecl-gemm`'s.
- **A dependency** (question 1, signed off 2026-12-13: "Spikes workspace (Recommended)"): `cubek-fft = { version = "=0.3.1", default-features = false }` in
  `spikes/Cargo.toml`'s `[workspace.dependencies]` beside the CubeCL pins (MIT OR Apache-2.0; its
  only non-optional dependency is cubecl ^0.11.1, already pinned at =0.11.4), so `spikes/Cargo.lock`
  gains cubek-fft alone. Dependencies of the spike: cubecl, cubek-matmul, cubek-std, cubek-fft (the
  workspace entries), `tetraleaf-spike-truncation` by path (`Dd`), num-complex.
- `src/lib.rs`, the cases and the host side:
  - `Case { p, n_host, n_pow2, boxes }`: rings R = 2P − 1 per box, transforms R · boxes per direction;
    N_φ host the census's "as built" (the product's `azimuth_count`), N_pow2 the next power of two;
  - synthesis F(φⱼ) = Σ_μ c_μ e^{+iμφⱼ} and analysis c_μ = Σⱼ F(φⱼ) e^{−iμφⱼ}, unscaled, μ = −p … p
    at slot μ mod N (S9's definitions);
  - the references on the host: the DFT as a sum in f64 (the product, as S9's `naive_*`) and in
    double-double (`Dd`, twiddles from `Dd::sin_cos` of 2π t / N with t = μ j mod N exact);
  - the GEMM's matrices: synthesis W_s (2K × 2N, K = 2P − 1, rows [Re c; Im c] per ring adjacent,
    columns [Re F | Im F]), analysis W_a (2N × 2K), built in f64 from exact index reduction.
- `src/device.rs`, the device paths, f64, one `ComputeClient` per backend:
  - **GEMM**: one real GEMM per direction and batch: [M × 2K] · [2K × 2N] (synthesis) or
    [M × 2N] · [2N × 2K] (analysis), M = R · boxes, the ring's real and imaginary parts adjacent in a
    row (a layout CH7.4 may choose). Through cubek-matmul with a strategy named explicitly; the probe
    order is `SimpleCyclicCmma`, `SimpleCyclicMma`, then the unit/register strategies 0.3.1 offers
    (named in the report), each kept only if its launch succeeds and the resolved `MatmulElems` are
    f64 throughout (the guard of `translate.rs`). If none passes in f64, a plain shared-memory tiled
    f64 GEMM in the spike (one accumulator per output, fma, k ascending) is the baseline, said so.
  - **cubek-fft as shipped**: scatter the modes into zeroed planes of N_pow2 (synthesis), `cfft`
    inverse along the last dimension; analysis `cfft` forward, then gather the 2P − 1 slots. Scatter
    and gather are spike kernels (one unit per value) and are timed with the transform.
  - **two spike variants of the shared-memory kernel** (cubek-fft's `cfft_shared_kernel` and
    `fft_butterfly_parallel` copied with attribution, MIT OR Apache-2.0; one comptime switch):
    (a) the same per-butterfly cos and sin with 2π in F (f64), (b) twiddles read from a table of
    N/2 values per plane computed on the host from exact index reduction. (a) against the shipped
    kernel isolates the f32 π; (b) against (a) is the cost of the per-butterfly twiddles.
- `examples/s5.rs`: `accuracy`, `times` and `memory` sub-commands writing Markdown tables;
  `results/<machine>/` holds the raw outputs; `tools/helmholtz/tasks/ch0-5-tables.py` (importing
  `tools/helmholtz/common.py`) builds the report's tables; `run.sh` runs the settings.
- `SPIKE_REPORT.md`; `spikes/README.md`'s table gains the row.

## The cases
Every distinct (p, N_φ host) of the three final-batch tables (40 pairs, N_pow2 = 64 … 1024, p = 7 …
249), each at the largest and the smallest batch the census lists for it (boxes = the larger of
sources and targets), both directions. On the CPU runtime the batch is capped at 2¹⁶ transforms (2¹² in the run: at 2¹⁶ one FFT launch took 9.6 s)
(stated with the rows), every pair still run. The census-weighted ratio (below) weights each pair by
its share of the transforms over all three tables.

## Tests that prove it
`cargo test -p tetraleaf-spike-fft-device` (CPU runtime; `--features cuda -- --ignored` on locust):
- the host references: the f64 sum against `Dd` on N = 64 … 1024 within 10⁻¹³ relative ℓ2 per ring;
  `Dd`'s twiddles: |w|² = 1 within 10⁻³⁰, w_{N/4} = ∓i exactly;
- the GEMM path against the f64 sum, both directions, p ∈ {7, 31, 129} at small batches: within
  10⁻¹³ relative ℓ2 per ring (the matrices exact to f64 rounding);
- the variant kernels (a), (b) against the f64 sum on the pow2 grid, within 10⁻¹³;
- cubek-fft as shipped against the f64 sum: no bound asserted (its error is a finding), the test
  asserts only that it is finite and within 10⁻⁵ (the transform is otherwise right);
- scatter and gather against host loops bit for bit; a round trip (synthesis then analysis, ÷ N)
  returns the modes within the paths' bounds.

## Accuracy (the measured outputs)
Per case and path, against the `Dd` DFT on the path's own grid: the largest relative ℓ2 per ring and
the largest |error| / ‖ring‖_∞ over the sampled rings (the first, the last and 62 random rings of the
batch, every ring for batches under 64 rings), synthesis and analysis; and the distance of each FFT
path from the f64 product on the same pow2 grid. Inputs: modes uniform in the unit square
(synthesis); for analysis the `Dd` synthesis of such modes rounded to f64 on the path's grid
(band-limited, as F → R's input is).

## How the report reads its result (stated before the runs)
- **Accuracy pass** of a path: its largest relative ℓ2 per ring ≤ 10× the GEMM's on the same case,
  and ≤ 10⁻¹³ (S9's bound).
- **Time** per case: the median of 7 samples, each ≥ 0.05 s of repeated launches between two
  `client.sync()` calls, kernels only (data resident, the scatter and gather included for the FFT
  paths, the GEMM's matrices uploaded once); synthesis and analysis apart and summed. The GEMM time
  is the best passing strategy's.
- **Ratio** r = t_FFT / t_GEMM per case, for each FFT path that passes accuracy (as shipped, if it
  does; (a); (b)); the census-weighted ratio R over the largest-batch cases, R = Σᵢ sᵢ t_FFT,ᵢ /
  Σᵢ sᵢ t_GEMM,ᵢ with t in ns per ring (synthesis plus analysis, each per ring of its direction) and
  sᵢ the pair's share of the census's transforms (the time of the census's mix; fixed on 2026-12-13
  before any time was read). The share-weighted mean of the r is printed beside it, not read.
- **D10's read-out**, on the GH200's largest-batch rows: R ≤ 0.5 for a passing path → the report
  recommends a later task (off the list) to reopen D10 once CH7.4 measures the φ step's share of a
  device run, with the upstream changes the passing path needs (f64 π, a twiddle table, padding);
  R > 0.5 → keep the GEMM, nothing reopened. The CPU runtime's rows are recorded, not read (CHA.19
  removes that runtime). The host's φ step is 1–2 % of a run (CH4.1a, S9); the report says that a
  reopening is worth at most the φ step's share.
- **Padding, memory**: per census row the signature and transfer-function bytes on N_pow2 against
  N_host (the ratio N_pow2 / N_host, 1.0–1.95×, with the level's bytes), computed from the tables,
  no run. **Padding, time**: the FFT's time at N_pow2 against the GEMM at N_host is the measured
  comparison; the report adds the GEMM at N_pow2 on the largest-batch rows so that the grid's share
  and the method's share separate.

## Checks
- On the M6: `cargo fmt --all -- --check` (root) and `cargo fmt` in `spikes/`; from `spikes/`:
  `cargo clippy -p tetraleaf-spike-fft-device --all-targets -- -D warnings`, `cargo check
  --all-targets` (every spike), `cargo test -p tetraleaf-spike-fft-device` (CPU runtime, correctness).
- On locust (`tools/gh200/remote.sh`, from `spikes/`): Clippy with `--features cpu,cuda`, the tests
  with `--features cpu,cuda -- --include-ignored`.
- No product crate changes, so `/verify`'s workspace checks do not apply beyond fmt (the spikes
  workspace is outside the root's; root `CLAUDE.md`, "Layout"). The PR is spike plus docs: CI's
  `changes` job runs no Rust job for it, or the manifest rule runs everything if it counts
  `spikes/Cargo.lock`; either way the report says what ran.

## Machine runs
- locust (GH200, H100, f64; `nvidia-smi` and `uptime` checked, the other projects' processes noted,
  a load sampler beside the outputs): `spikes/fft-device/run.sh locust` → accuracy, times (CUDA and the
  CPU runtime on Grace), one setting per launch. Decides the report's tables and D10's read-out.
- The M6: correctness tests only, no times.

## Constraints and risks
- Constraint 1 (Laplace): untouched; no product code changes.
- No dependency enters the root graph; the licence check covers the root only, cubek-fft is
  MIT OR Apache-2.0.
- Risk: cubek-matmul may refuse f64 on every named strategy (CMMA forms on CUDA register no f64
  operands in 0.11.x); the spike's tiled GEMM then stands in, which understates a tuned GEMM. The
  report says which ran.
- Risk: the CPU runtime's shared memory limit may send small N to the four-step path or refuse; the
  report records the path each case took.
- Bounded: one session. Anything beyond (radix 3 and 5, an upstream PR) goes to the report's
  recommendations, not into this task.

## Pending runs
None. locust, 2026-12-13: `spikes/fft-device/run.sh /data/ucahtbe/logs/ch0-5 all` (13:46–14:11 UTC: the tests,
the accuracy, the CUDA timings 13:53:30–14:05:54 behind the gate); its CPU-runtime timings at 2¹⁶ rings were
stopped (one launch 9.6 s) and rerun at 2¹² as `… cpu-times` (14:12–15:09; from 14:37 to 15:03 beside another
project's builds, recorded in the report §5). Outputs in `spikes/fft-device/results/locust/`.

## Open questions
None open. Question 1 (the dependency) signed off 2026-12-13, the user: "Spikes workspace
(Recommended)": `cubek-fft =0.3.1` in the spikes workspace's `[workspace.dependencies]`.
