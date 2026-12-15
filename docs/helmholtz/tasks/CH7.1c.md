# CH7.1c The stacked GEMM of the matrix M2L levels on the device

Started 2026-12-15 on `tbetcke/h-ch7-1c`. Roadmap: "CH7.1c The stacked GEMM of the matrix M2L levels on the device.
Proposal §6.5 ("Split planes, real kernels"): the levels whose host M2L is Batched or Dense run one real GEMM per offset
on the device (the stacked table [A_r; A_i] with the columns [X_r, X_i] and the epilogue, or Laplace's grouped GEMM on
the real block form, unchanged), Batched's split tables uploaded once. *Done when:* device locals within the host's error
on those levels, the device FMM as CH7.1b's reading. *Needs:* CH7.1b, CH7.4 (the order, the user, 2026-12-15).
*Machines:* locust." Proposal: §10 CH7.1 ("the stacked GEMM where Dense applies"); §2 (constraints 1, 2, 4, 8); §3.3
(split planes), §4 (the complex epilogue), §6.5 ("Split planes, real kernels"). CH7.1 is done with this task (CH7.1a–c).

## Goal

The Helmholtz device FMM runs the M2L of every level whose host M2L is Batched's or Dense's on the device, through
Laplace's grouped GEMM (`tetraleaf_kernels::translate::grouped`) unchanged, so that a default device FMM keeps its
low-degree levels (Batched to the crossover) on the device.

## Acceptance (proposal §10 CH7.1, verbatim, and this sub-task's reading)

"device output within the host's error". The roadmap's *Done when* for this part: "device locals within the host's
error on those levels, the device FMM as CH7.1b's reading".

**The reading, stated before the runs.**

- *The locals on the matrix levels* (`check_matrix_locals`): with M2L alone on the device (every other kind on the host
  by `host_fallback`, so the multipoles are the host's bits), on every level whose M2L runs on the device's GEMM, the
  window's locals (every vector, both planes, summed over the ranks) differ from the host FMM's of the same settings by
  at most 10⁻¹² relative L2. Why: the GEMM adds each product of a column into one accumulator from zero with `fma`, k
  ascending, and the reduction adds that into the local, where the host's column kernel rounds each product and each
  sum into the local; per pair the two chains differ by at most about 2n u of the terms' magnitudes, n = (p + 1)² ≤ 256
  on Batched's levels (the crossover ≤ 15), about 10⁻¹³; the levels below add the coarser level's difference through the
  host's L2L. The measured ratio is reported per case and backend; a case above it is a finding for the report, not a
  wider bound after the data.
- *The FMM*: CH7.1b's reading (CH7.3d's), unchanged: the device FMM against the host FMM of the same builder, relative
  L2 over every target of every rank (φ, then ∇φ) ≤ 0.01 e_h, e_h the host FMM's relative L2 error against the direct
  sum (every target; the worst vector); |e_d / e_h − 1| ≤ 10⁻³; P ranks bit for bit the one-rank device FMM; two
  evaluations bit for bit.
- *The device runs it*: on each case some level's M2L runs on the GEMM (`HelmholtzDeviceCounters::matrix_launches` > 0
  on some rank), and none with M2L on the host.
- *The compile time* of the GEMM's variants on the first device run, per backend and order n (one variant per distinct
  degree of the matrix levels: n is the GEMM's comptime parameter).

## The form (decided here, within the roadmap's choice)

The roadmap leaves two forms open: the stacked table [A_r; A_i] (2n × n) with an epilogue, or Laplace's grouped GEMM on
the real block form [[A_r, −A_i], [A_i, A_r]] (2n × 2n). The first needs a non-square GEMM, a new kernel; the second
caps the degree at 13 (2n ≤ 441, the GEMM's largest order) and stores 4n² values per offset. This task takes Laplace's
grouped GEMM unchanged on **the split planes as columns of n values**, the four real products of §4 as separate
entries, which is what the host's Batched level call does with its column kernel (`helmholtz/batched.rs`):

- an expansion's planes (CONVENTIONS §3.15, "Storage": per box and vector the real plane, then the imaginary plane, n
  values each) are columns of n values of the level's buffer: the multipole column (s m + v) P + j (P multipole planes),
  the local column ((t − w) m + v) 2 + i (w the window's first box), i, j the planes;
- the view's rows are the window's local columns, its entries (multipole column, group) with groups per offset d:
  - **two multipole planes** (complex k, or complex charges): the tables A_i, A_r, −A_i at groups 3d, 3d + 1, 3d + 2;
    the real row of a target takes (M_r, 3d + 1) then (M_i, 3d + 2), the imaginary row (M_r, 3d) then (M_i, 3d + 1):
    per offset the host's order (L_r += A_r M_r − A_i M_i; L_i += A_i M_r + A_r M_i), offsets in row order;
  - **one multipole plane** (real k, real charges): Batched's tables as they lie, A_r and A_i at 2d and 2d + 1; the
    real row takes (M, 2d), the imaginary (M, 2d + 1);
  - **Yukawa** (one plane in and out per real column): one matrix per offset at d;
- each row's groups ascend strictly (V rows are in offset order), so the view is a valid grouped view and its
  reduction adds each target's entries in row order (`Accumulate::Rows`).

The tables: Batched's values as they lie (one plane, Yukawa) or re-laid per offset to (A_i, A_r, −A_i) (two planes, 1.5×
Batched's bytes: −A_i stored, the reduction only adds); Dense's [A_r; A_i] split to the same layouts at attach.
Proposal §6.5 sketches "without duplicating table storage": the two-plane levels hold −A_i beside A_i (the PR asks
whether to amend §6.5's wording).

Classes (`HelmholtzM2l::Classes`, opt-in) stays on the host: the roadmap names Batched and Dense. A level whose degree
exceeds the GEMM's order (n > 441, p > 20: Dense under a large budget or `HelmholtzM2l::Batched` without a crossover)
stays on the host.

## Read first

- `tetraleaf-exec/src/helmholtz/batched.rs` (the host's chain), `operator.rs` (`FmmOperator::m2l`'s dispatch, `batched`,
  `rotation_level`, `diagonal_device_level`, `multipole_columns`, `local_columns`).
- `tetraleaf-tables/src/helmholtz/{dense,batched}.rs` (layouts; `matrix`).
- `tetraleaf-kernels/src/translate.rs` (the grouped view's rules, `Tables`, `GroupedPlan`, `PlanSettings`,
  `TranslationScratch`, `grouped`), `view.rs` (`GroupedArrays`).
- `tetraleaf-exec/src/tune.rs` (`static_layout`, `static_gather`: Laplace's static rule, read only).
- `tetraleaf-exec/src/helmholtz/device.rs` (CH7.1b's `rcr_call`, `translate_on_device`; CH7.4b's `diagonal_call`).

## Changes (`tetraleaf-exec` only)

- `helmholtz/operator.rs`: crate-private `matrix_device_level(level)` (feature `gpu`): the level's degree and its
  Batched or Dense tables where `FmmOperator::m2l`'s dispatch reaches Batched's level call or Dense's pairs (not pruned,
  no override `Off`, no waves, no diagonal form), else `None`. No host body changes.
- `helmholtz/device.rs`:
  - **At attach**, per level whose M2L is placed on the device and `matrix_device_level` gives tables of order n ≤ 441
    with V pairs: the tables in the layout above (`translate::Tables`, one upload), the view of the window's local
    columns (`GroupedView`, one upload), its `GroupedPlan` under Laplace's static rule for f64 (`tune::static_layout`,
    `static_gather`, `GemmPolicy::HandWritten`, the budget `default_scratch_bytes`), and one `TranslationScratch` shared
    by the levels (the largest plan's).
  - **Per level call** (as CH7.1b's translations): the level's multipoles up into `inputs`, the window's locals into
    `expansions`, `grouped` (three launches per chunk, two with the fused gather), the locals down.
  - `HelmholtzDeviceCounters::matrix_launches`: the last evaluation's launches inside matrix level calls (the transfer
    check's allowance, as `diagonal_launches`).
  - Module docs: a section "The matrix levels on the device", the residency table, "Per evaluation", the placement text.
- `tetraleaf-exec/CLAUDE.md`: the device lines (one line).

No change to `tetraleaf-kernels`, `tetraleaf-tables`, `tetraleaf-plan`, Laplace's paths (`device.rs`, `tune.rs`,
`driver.rs`, `operator`, `fmm`), a convention, a dependency or CI.

## Tests that prove it

`tests/helmholtz_device.rs` (its own MPI executable), on the CPU runtime (CI's `run-tests-kernels` at one rank; by hand
at 2 and 4) and CUDA (locust):

- **`check_matrix_launch`**: some level runs Batched's or Dense's M2L on the device (`matrix_launches` > 0 on some rank),
  none with M2L on the host; prints the levels and degrees.
- **`check_matrix_locals`** (the reading's first item): M2L alone on the device against the host, per matrix level.
- **`check_device`** (the reading's second item) under `HelmholtzM2l::Batched` and `HelmholtzM2l::Dense` (named, so that
  no level depends on the machine class: Batched's crossover reads it), one and three vectors, on:
  - the cube at kD = 1, ε = 10⁻³, complex charges, gradients (two multipole planes; real k);
  - the clusters at kD = 20, p = 8, real charges, separate targets (one multipole plane);
  - the cube at kD = 20 + 2i, ε = 10⁻³ (complex k; rank 0 empty);
  - Yukawa at κD = 1 (one real column) and κD = 30 (complex charges, two real columns);
  - in release the cube at kD = 20, ε = 10⁻⁶ (higher degrees, the GEMM's larger orders), Batched.
- **The defaults** (`default_builder`, `HelmholtzM2l::Auto`): the existing cases now run Batched's levels on the device
  where the class takes them; unchanged checks.
- **P ranks**: every `check_device` checks the one-rank device FMM bit for bit at 2 and 4 ranks.
- **The transfers** (`check_transfers`): a matrix call two uploads and one download as a translation call, its launches
  within `matrix_launches`.
- **Unit tests** (`device.rs`): the view's rows and groups for each of the three forms against a hand-built V row (the
  host's order per offset), and the tables' layout against `BatchedM2l::matrix` and `DenseM2l::matrix`; the order limit
  (n ≤ 441).

## Checks

`/verify` for the locust lane: on the M6 `cargo fmt`, Clippy of `tetraleaf-exec` (no features, `cpu,metal`), `cargo
check -p tetraleaf-exec --features cuda`, docs, `helmholtz_device` at 1 rank on the CPU runtime (debug and release). On
locust: Clippy `cpu,cuda`, `helmholtz_device` with `cpu,cuda` in release at 1, 2 and 4 ranks, the workspace's Clippy,
docs, `cargo test` and `cargo test --workspace` at opt-level 1, the MPI list at 2 and 4 ranks; an x86 run of
`helmholtz_device` on dps31 (CH7.4b's lesson: the defaults' levels read the machine class).

## Machine runs

locust: the tests above with CUDA (correctness), once with `CUBECL_DEBUG_LOG` for the GEMM variants' first-run compile
per backend and order. dps31: `helmholtz_device` on its CPU runtime and RTX A4000 (correctness, x86). No timing (CH7.6).

## Constraints and risks

- Constraint 1: Laplace's kernels and `tune`'s static rule are called, not changed; no Laplace file is edited.
- Constraint 2: each local value has one owner adding its row's entries in order; chunks change no bit (Laplace's
  identities), so P ranks give the one-rank device FMM's bits.
- Constraint 4 and 8: f64 only (the device path's refusal stands); the GEMM compiles per order n (a variant per distinct
  degree of the matrix levels, Batched's at most the crossover's 16 degrees).
- Risk: the two-plane tables 1.5× Batched's on the device (at p = 15, 0.50 GB a level in f64); a failed allocation is
  the build's `FmmError::Device`.
- Risk: the defaults' levels depend on the machine class (CH7.4b's lesson): the named settings make the tests' levels
  machine-independent, and dps31 runs the x86 class before CI.
- Calibrations under an old default: none changes (the placement is the device's; no rule, crossover or cost constant
  moves; the host's choice of levels is unchanged).

## Results

`tests/helmholtz_device.rs`, release, every check passed: the M6's CPU runtime at 1 rank (81 s); locust (Grace's CPU
runtime and the H100 in one process) at 1, 2 and 4 ranks (280, 315 and 272 s); dps31 (x86: its CPU runtime and the RTX
A4000) at 1 and 2 ranks (445 and 484 s). The matrix cases are 16 `check_device` runs per backend (5 scenarios under Batched with 1 and 3
vectors and under Dense with 1, and in release Batched on the cube at kD = 20, ε = 10⁻⁶); their levels and degrees:

| Case | Matrix levels (level, p) | n |
| --- | --- | --- |
| cube, kD = 1, ε = 10⁻³, complex charges (two multipole planes) | (2, 7) | 64 |
| clusters, kD = 20, p = 8, real charges (one plane) | (2–5, 8) | 81 |
| cube, kD = 20 + 2i, ε = 10⁻³ (complex k) | (2, 9) | 100 |
| Yukawa, κD = 1, real charges (one real column) | (2, 7) | 64 |
| Yukawa, κD = 30, complex charges (two real columns) | (2–5, 15) | 256 |
| cube, kD = 20, ε = 10⁻⁶ (release) | (2–3, 15) | 256 |

The reading, worst over the cases, per backend and machine:

| Machine, ranks | Backend | Locals, M2L alone (≤ 10⁻¹²) | device − host / host error (≤ 10⁻²) | \|e_d / e_h − 1\| (≤ 10⁻³) |
| --- | --- | --- | --- | --- |
| M6, 1 | CPU runtime | 4.46·10⁻¹⁵ | 4.53·10⁻⁸ | 6.2·10⁻¹⁰ |
| locust, 1 | CPU runtime / H100 | 4.45·10⁻¹⁵ / 4.45·10⁻¹⁵ | 4.52·10⁻⁸ / 4.52·10⁻⁸ | 6.6·10⁻¹⁰ / 7.4·10⁻¹⁰ |
| locust, 2 | CPU runtime / H100 | 4.44·10⁻¹⁵ / 4.44·10⁻¹⁵ | 4.55·10⁻⁸ / 4.55·10⁻⁸ | 4.3·10⁻¹⁰ / 6.0·10⁻¹⁰ |
| locust, 4 | CPU runtime / H100 | 4.42·10⁻¹⁵ / 4.42·10⁻¹⁵ | 4.58·10⁻⁸ / 4.58·10⁻⁸ | 6.5·10⁻¹⁰ / 7.5·10⁻¹⁰ |
| dps31, 1 | CPU runtime / RTX A4000 | 4.45·10⁻¹⁵ / 4.45·10⁻¹⁵ | 4.58·10⁻⁸ / 4.57·10⁻⁸ | 6.0·10⁻¹⁰ / 6.4·10⁻¹⁰ |

The locals' worst is the Batched release case at n = 256 (two planes); per case 1.3–4.5·10⁻¹⁵. The largest absolute
difference is the release case: device − host 3.4·10⁻¹⁵ (φ) and 2.6·10⁻¹⁵ (∇φ) relative L2 under Batched, against
4.8·10⁻¹⁶ and 3.8·10⁻¹⁶ for the same tree under `default_builder` on the M6 (its levels by NEON's choice), against a host
error of 7.5·10⁻⁸ (φ). P ranks bit for bit the one-rank device FMM at 2 and 4 ranks (locust), two evaluations bit for bit, every
`matrix_launches` > 0 with M2L on the device and 0 with it on the host, the transfers within their bounds.

**Compile time** (locust, `CUBECL_DEBUG_LOG`, the first launch of each variant, compilation included): the GEMM compiles
once per order n, four orders here (64, 81, 100, 256): Grace's CPU runtime (`GemmCpuKernel`) 0.047–0.065 s each, the
H100 (`GemmCubeKernel`) 0.091–0.100 s each; the gather and the reduction by chunk one variant per order and backend,
0.011–0.023 s each. The whole test's 163 variants take 12.95 s of first launches.

**The debug run** (opt-level 0, `--features cpu`, one rank, the M6 at load 12–15 from the other lanes): 1151 s with every
matrix case, passed. Not a CI path (CI runs this executable in release with `cpu`; its default-feature debug run is the
refusals only); the final tree runs the matrix cases in debug as Batched with one vector and Dense on the first case
only, not re-timed.

**`/verify` on locust** (the tree before the debug trim): fmt check, Clippy (`tetraleaf-exec` `cpu,cuda`, the default
members, examples, the workspace), docs, `cargo test` and `cargo test --workspace` at opt-level 1, the MPI list at 2 and 4
ranks (36 runs): every one passed. The final tree's `helmholtz_device` (`cpu,cuda`, release, 1 rank): passed, 281 s.

## Deviations

- The form: neither of the roadmap's two named forms but Laplace's grouped GEMM unchanged on the planes as columns of n
  values ("The form", above), decided at the plan; the two-plane levels store −A_i beside A_i (1.5× Batched's bytes),
  against proposal §6.5's "without duplicating table storage" (the PR's question 1; §6.5 amended, below).
- Classes stays on the host (the roadmap names Batched and Dense).

## Decisions

1. Proposal §6.5 ("Split planes, real kernels") amended to name the device's form (Laplace's grouped GEMM on the split
   planes, the real products per offset as entries, −A_i stored: 1.5× Batched's table bytes for two planes; p > 20 and
   Classes on the host), with an Appendix A line: #371's question 1, the user, 2026-12-15: "Q1 as recommended".
