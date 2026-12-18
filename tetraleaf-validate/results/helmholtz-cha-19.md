# Helmholtz CHA.19: the CubeCL CPU runtime removed

Record: `docs/helmholtz/tasks/CHA.19.md`. Branch `tbetcke/h-cha-19`, 2026-12-18. No timing here: the one timed check is
D9 on locust (§5).

## 1. What went

| Item | Where | Replaced by |
| --- | --- | --- |
| feature `cpu` | `tetraleaf-kernels`, `-exec`, `-validate`, `-bench`, `spikes/{device-arith, download-path, cubecl-gemm, fft-device}` | — |
| `BackendKind::Cpu`, `Backend::Cpu`, `BackendKind::is_gpu` | kernels, exec | `BackendKind::ALL = [Metal, Cuda]`, `Backend::ALL = [Host, Metal, Cuda]` |
| `P2pLayout::Cpu` (`p2p_vector_kernel`, `p2p_dipole_vector_kernel`, `CPU_VECTOR_BITS`, `cpu_vectors`) | `p2p.rs` | `Cube`, `Plane` |
| `LeafLayout::Cpu` (`expand_cpu_kernel`, `evaluate_cpu_kernel`, the rolled accumulation of CH7.5f) | `leaf.rs` | `Cube` |
| `GemmLayout::Cpu` (`gemm_cpu_kernel`, `CPU_GEMM_BLOCK`) | `translate/` | `Cube`, `Shared` |
| `RotationLayout::Cpu` (`rotation_cpu_kernel`) | `rotation.rs` | `Cube` |
| `PlaneWaveLayout::Cpu` (the kernels' comptime `cube` flag and their local-array branches) | `plane_wave.rs` | `Cube` |
| the CPU runtime's one-unit defaults of the Helmholtz kernels (P2P, leaf, RCR, diagonal, waves) | `helmholtz_*.rs`, exec's `helmholtz/device/` | the GPU defaults |
| the CPU units cap (`Device::limit_units`, `units_cap`, `CPU_MAX_UNITS`, `cpu_units`, `DeviceReport::cpu_units`, `RankPlacement::cpu_units`, exec's no-pool rule) | kernels, exec | — (`threads(n)` builds the pool on every backend) |
| `DeviceP2pLayout::Cpu`, `DeviceLeafLayout::Cpu`; the tuner's CPU candidates and cache encodings | exec | — |
| CH7.5f's `fma_may_split`, `assert_same_or_split`, `SPLIT_ULPS`, `SPLIT_RELATIVE_L2` | kernels' and exec's tests | `assert_same`: bit for bit on every backend |
| the harnesses' CPU modes (`--device cpu`, `--backend cpu`, `cha-6a-bits`' `cpu`) | validate's examples, bench, `tools/` | `cha-6a-bits` gains `metal` (f32) |
| CI's CPU-runtime runs (kernels' tests, `operator device_`, `helmholtz_device`), the tracel cache and the compile-time step | `run-tests-kernels` | type-checks only; `/verify`'s device check (§3) |
| CONVENTIONS §3.13's CPU-runtime column and the `fma` exception of CH7.5f | `docs/CONVENTIONS.md` | — (no `CONVENTION_VERSION` change: §3.13 is outside it) |

Lines: about 150 files, net −3,500 (`git diff --shortstat` of the branch against `main`, its merges of `main` aside).

What stays: the GPU kernels compile as before. The elementwise grid keeps its `chunk` (1 on every GPU) and the movement
kernels their block loop; the plane-wave kernels lose a comptime flag that was always true on a GPU, so their IR is the
same. The `tracel-llvm` bundle stays in CUDA builds (CubeCL's CUDA compiler is LLVM's NVPTX back end: `cubecl-cuda` →
`cubecl-llvm` → `tracel-llvm-bundler`); the default, host and Metal builds hold neither it nor `cubecl-cpu` (`cargo tree
-i` finds nothing). `Cargo.lock` keeps their entries: cargo locks every optional dependency of `cubecl`.

## 2. Coverage before and after

### `tetraleaf-kernels`

| | before (d0cf1ae0) | after |
| --- | --- | --- |
| `tests_on!` registrations: CPU runtime | 121 (plain tests, CI) | 0 |
| Metal (ignored, the M6) | 66 | 65 |
| CUDA (ignored, dps31 / locust) | 123 | 122 |
| CPU-only ignored sweeps: p = 20 leaf sweep, every plane-wave degree, GEMM of 1000 columns | 3 | moved to CUDA (2); the GEMM of 1000 columns already in CUDA's `gemm_on_the_gpu` |
| CPU-only unit tests: `launch_errors_surface_at_the_view_cpu`, `the_gemm_is_the_host_loop` (diagonal) | 2 | the first covered by Metal's and CUDA's; the second moved to CUDA |
| movement refusals (9, plain tests on the CPU runtime) | 9 | moved to CUDA (ignored) |

Every CPU-runtime test function had a CUDA registration before (CUDA's `gemm_on_the_gpu` stands for
`gemm_equals_the_host_loop`); none was CPU-only. The one registration gone from Metal and CUDA,
`units_cap_changes_no_result`, tested the CPU units cap. The tests that listed the CPU layout as a GPU's second layout take
a second cube layout instead (leaf 8 × 4, GEMM 4 × 2 × 2, rotation 8 units, plane waves 32), and the "CPU layout refused"
checks of the Helmholtz kernels refuse a cube of no units.

### `tetraleaf-exec`, `tetraleaf-validate`

| Test | before: CPU runtime | after |
| --- | --- | --- |
| `operator`'s `device_*` (5 plain, 3 ignored to p = 20) | CI, plain | removed: the `…_on_cuda` tests run every degree of both (f64 0–20, f32 0–8); the CPU runtime's second layout is a second cube layout on every backend |
| `accuracy`, `adaptive`, `dipoles` (ignored gates) | f64 on the CPU runtime | CUDA's blocks (f32 and f64, the same degrees) |
| `device_fmm` (ignored C4.8 gate) | f64 rows, the tuning budget, the whole output, the plane-wave gate | CUDA's blocks (the same rows at N = 10⁵, plus 10⁶) |
| `device_ranks` (ignored C5.1 gate) | f64 p = 8, f32 p = 3 at 10⁴, the transfers at 10⁵, dipoles | CUDA's block (f32 p = 3, 8 and f64 p = 8 at 10⁵, dipoles in both) |
| `device_tune`'s MPI test (the tuner's scenarios) | f64 p = 6, f32 p = 3, the strategy at f64 p = 12 | `device_cuda`'s (f32 p = 8, 3; f64 p = 6, 4; CUDA's strategy at p = 12); the CPU rule "Rotation at f64 p = 12 without a cache" has no backend left |
| `mpi_exec`'s device repeats of every `Fmm` scenario, the device errors and tuning on several ranks, `reusable_outputs`' device passes, the variants block | with `--features cpu`, by hand | with `--features cuda`, by hand (dps31, locust); the CPU runtime's own rules (no pool, the units cap) gone |
| `helmholtz_device` | CI, one rank (all its device checks) | with `--features cuda`, by hand (`/verify`'s device check); CI keeps its refusals at 2 and 4 ranks |
| validate's `tests/device_fmm.rs` (the device harness smoke, Laplace and Helmholtz) | plain test, by hand | `#![cfg(feature = "cuda")]`, by hand |

## 3. CI without device execution, and the check that replaces it

`run-tests-kernels` now runs Clippy of `tetraleaf-kernels` without a backend, with `cuda` and with `metal`, the kernels' host-side unit
tests (layouts, grids, plans), and `cargo check` of exec, validate and bench with `cuda` (every target). **No CI job runs
device code.** What it ran until now on the CPU runtime: the kernels' 121 tests, exec's 5 `operator` device tests and
`helmholtz_device` at one rank. The per-PR replacement (review 2026-12-14, T13; decision 1 of the record) is `/verify`'s
"Device check": a branch that changes device code runs, on dps31 (CUDA, correctness only):

```sh
cargo test -p tetraleaf-kernels --release --features cuda -- --include-ignored --show-output
RUST_MIN_STACK=8388608 cargo test -p tetraleaf-exec --features cuda --release
RUST_MIN_STACK=8388608 cargo test -p tetraleaf-exec --features cuda --release -- --ignored
MPI_TESTS_ONLY="helmholtz_device mpi_exec" MPI_TESTS_FEATURES=cuda .github/scripts/run-mpi-tests.sh build target/mpi-cuda.txt
.github/scripts/run-mpi-tests.sh run target/mpi-cuda.txt 2 4
```

and Metal's tests on the M6. A self-hosted runner on dps31 was the alternative, refused: a shared university machine
running pull-request code is an outward-facing change for the user to make, not a task's.

Metal: `cargo check -p tetraleaf-kernels --features metal` builds on x86_64 Linux (dps31; wgpu's Metal backend compiled
out), so CI's job lints the kernels with `metal` too; Metal's tests stay the M6's (`/verify`).

## 4. Runs (correctness)

Filled in from the runs (§4.1–§4.4); every run names its machine.

### 4.1 dps31, CUDA (RTX A4000, sm_86, 101,376 B shared memory per cube; x86 AVX2; correctness only)

Branch at b6108c8b/dd42386d (the last two commits change docs, CI and braces only), logs
`dps31:/local/betcke/fmm/runs/cha-19/`.

| Command | Result |
| --- | --- |
| `cargo test -p tetraleaf-kernels --release --features cuda --no-fail-fast -- --include-ignored --show-output` | 49 unit and 133 integration tests passed (668 s) |
| `cargo test -p tetraleaf-exec --features cuda --release --no-fail-fast` (every test executable, 1 rank) | every executable passed but two, both fixed (below) and rerun: `mpi_exec` and `operator` passed, `helmholtz_device` passed |
| `mpi_exec` with CUDA under `mpirun -n 2`, `-n 4` (release) | passed (227 s, 211 s) |
| `helmholtz_device` with CUDA at 1, 2, 4 ranks (release; `main` with #417) | passed (229 s, 271 s, 266 s) |
| `cargo test -p tetraleaf-validate --features cuda --release --test device_fmm` | passed (Laplace smoke and Helmholtz W1 at kD = 10 and 10 + 1i) |
| `cargo test --workspace` at CI's opt-level 1 (`target/opt1`) | 1,831 passed, 0 failed |
| `run-mpi-tests.sh build`, `run … 2 4` (CI's MPI list, opt-level 1) | 36 of 36 passed |
| `cargo test -p tetraleaf-exec --features cuda --release --no-fail-fast -- --ignored` (the gates; `main` with #415, #417 merged) | every gate passed: `accuracy` 149 s, `adaptive` 122 s, `device_cuda` 208 s, `device_fmm` 511 s, `device_ranks` 118 s, `dipoles` 162 s, `multi_rank` 2,143 s, `operator`'s 7 CUDA tests 113 s, the ignored Helmholtz test 169 s |

What the first CUDA run found, each a test that had only ever run on the CPU runtime:

- **The p = 20 leaf sweep** (moved from the CPU runtime): its cube layouts of 64 and 32 units with tiles of 32 need
  113,152 B of shared memory in f64, above the A4000's 101,376 B (the H100 has 232,448 B). The leaf tests now name and skip a
  layout the device refuses at the degree (`layouts_at`); the cube of 32 units with tiles of 8 runs there.
- **`mpi_exec`'s dipole check** compared CUDA's default with the host's default: CUDA's static rule takes PlaneWave at f64
  p = 6–20 (CH7.5e), the host Dense below its own crossover, so 4.3e-6 apart against a bound of 1e-12. It now names CUDA's
  resolved strategy on the host reference, as `device_common::dipole_scenario` already did; a semantic change of the check
  (the device against the host of the same strategy), recorded.
- **validate's Helmholtz smoke** (`Case::defaults` on CUDA against the host): the near rules' counts differed (CUDA's
  machine class against the x86 host's); the host case names CUDA's class (`Case::machine_class_backend`, #417's setting).
- The library-candidates unit test's substitute GEMM layout had another tile width (a test edit of this branch).

### 4.2 The M6, Metal (outside the sandbox; correctness only)

| Command | Result |
| --- | --- |
| `cargo test -p tetraleaf-kernels --release --features metal -- --ignored --show-output` | 65 integration and 1 unit test passed (24 s) |
| `cargo test -p tetraleaf-exec --features metal --release --test operator --test device_metal -- --ignored` | `device_metal` passed (125 s), `operator`'s 7 Metal device tests passed |

### 4.3 Laplace's device outputs against `main`, bit for bit

`tools/helmholtz/tasks/cha-6a-bits.sh` (CHA.6a's A/B, `metal` added here): `main` 838ca7f8 (with #417) against the branch, one rank
and two, f32 and f64 (f32 alone on Metal), the cube and the Plummer sphere at p = 8, one and three vectors, under
`PlaneWave` (the device's plane-wave lists).

| Machine | Backend | Files | Differences |
| --- | --- | --- | --- |
| the M6 | Metal | 9 | 0 |
| dps31 | CUDA | 18 | 0 |

Scope: the A/B runs the plane-wave path. Dense, the library GEMM and Rotation on the device are held to `main` by their
kernels' bit-for-bit host replicas (the GEMM, rotation and plane-wave identities of §2, on CUDA and Metal) and by the
operator tests against the host within the Phase 4 bounds; their launches are unchanged in the diff (the self-review read
every GPU arm).

### 4.3a Again after `main` (group I's kernel helpers, #414) was merged (cfff2381)

| Machine | Command | Result |
| --- | --- | --- |
| dps31 | `cargo test -p tetraleaf-kernels --release --features cuda --no-fail-fast -- --include-ignored` | 49 + 133 passed |
| dps31 | `cargo test -p tetraleaf-exec --features cuda --release --test helmholtz_device --test operator` | passed (230 s); 40 passed, 7 ignored |
| dps31 | `cha-6a-bits.sh BACKEND=cuda`, `main` f3d9ad0e against the branch | 18 files, 0 differences |
| the M6 | `cargo test -p tetraleaf-kernels --release --features metal -- --ignored` | 65 + 1 passed |
| the M6 | `cha-6a-bits.sh BACKEND=metal`, `main` f3d9ad0e against the branch | 9 files, 0 differences |

### 4.4 The group B regression found on the way

`helmholtz_device` on CUDA failed on dps31 since #413 (group B; found by `fmm-solo-cha-6e`): CH7.9's CUDA machine class
(NEON's table) made a CUDA build with every kind on the host fallback choose other M2L forms and leaf sizes than the host
FMM on an x86 host. Fixed in #417 (`tbetcke/h-group-b-fix`) before this PR, which moves that test's device runs to CUDA;
record `docs/helmholtz/tasks/group-b.md`, "Fix after the merge".

## 5. D9 on locust

locust (GH200: 72 Grace cores, H100), 2026-12-18 14:11–14:34, `GATE=1 tools/helmholtz/tasks/group-a-anchor.sh` (CHR.2's D9
command `tools/bench/run.sh --backend host,cuda --precision f32,f64 --degree 3,6,8` as part `chr2`, and `--backend cuda
--strategy dense` as part `dense`; N = 10⁶, the cube with gradients, 2 warm-ups and 10 timed evaluations per run), `main`
f3d9ad0e (A) against the branch cfff2381 (B), ten runs in the order A B B A A B B A A B, each side its own checkout and
target directory, the BLAS threads at 1, rustc 1.99.0. The gate saw other processes at 5 % throughout (run 10's end at
96 %, its run already done). Raw outputs on locust, `/data/ucahtbe/fmm/runs/cha-19-d9/`; tables by
`tools/helmholtz/tasks/group-a-tables.py`.

Every row's ranges overlap and every difference of the medians lies within `main`'s spread (the largest, CUDA f64 p = 6
`chr2`, +3.18 ms against a spread of 5.75 ms); the errors are equal on every row (D9: within noise).

| backend | precision | p | part | strategy main | strategy CHA.19 | main (ms) | CHA.19 (ms) | spread main (ms) | Δ median | ranges | errors equal |
| --- | --- | ---: | --- | --- | --- | --- | --- | ---: | ---: | --- | --- |
| cuda | f32 | 3 | chr2 | Dense | Dense | 22.29, 25.12, 21.99, 22.55, 22.60 | 22.11, 22.17, 22.03, 22.27, 22.09 | 3.12 | -0.43 (-1.9%) | overlap | yes |
| cuda | f32 | 3 | dense | Dense | Dense | 22.04, 22.16, 21.67, 21.78, 22.06 | 22.23, 21.73, 22.11, 21.77, 22.07 | 0.49 | +0.03 (+0.1%) | overlap | yes |
| cuda | f32 | 6 | chr2 | PlaneWave, merge and shift on the device | PlaneWave, merge and shift on the device | 23.22, 23.60, 24.31, 24.06, 23.96 | 23.18, 23.28, 23.50, 23.42, 23.71 | 1.09 | -0.54 (-2.2%) | overlap | yes |
| cuda | f32 | 6 | dense | Dense | Dense | 25.82, 25.75, 25.21, 26.34, 25.06 | 25.80, 25.55, 25.56, 25.26, 24.74 | 1.27 | -0.20 (-0.8%) | overlap | yes |
| cuda | f32 | 8 | chr2 | PlaneWave, merge and shift on the device | PlaneWave, merge and shift on the device | 25.24, 24.99, 25.39, 27.64, 25.35 | 24.12, 25.34, 23.87, 26.06, 25.82 | 2.65 | -0.00 (-0.0%) | overlap | yes |
| cuda | f32 | 8 | dense | Dense | Dense | 31.19, 31.77, 30.71, 31.50, 37.14 | 31.89, 31.82, 32.00, 37.61, 31.30 | 6.43 | +0.38 (+1.2%) | overlap | yes |
| cuda | f64 | 3 | chr2 | Dense | Dense | 44.27, 41.37, 40.41, 44.00, 41.27 | 43.04, 39.47, 43.28, 43.75, 39.22 | 3.85 | +1.67 (+4.0%) | overlap | yes |
| cuda | f64 | 3 | dense | Dense | Dense | 44.41, 41.62, 44.34, 45.44, 43.72 | 42.39, 40.34, 40.06, 44.04, 43.13 | 3.82 | -1.95 (-4.4%) | overlap | yes |
| cuda | f64 | 6 | chr2 | PlaneWave, merge and shift on the device | PlaneWave, merge and shift on the device | 42.16, 42.88, 43.54, 47.91, 42.50 | 42.10, 46.27, 46.06, 46.06, 43.34 | 5.75 | +3.18 (+7.4%) | overlap | yes |
| cuda | f64 | 6 | dense | Dense | Dense | 48.91, 43.80, 49.06, 48.85, 49.83 | 48.68, 44.43, 48.85, 48.42, 44.66 | 6.03 | -0.49 (-1.0%) | overlap | yes |
| cuda | f64 | 8 | chr2 | PlaneWave, merge and shift on the device | PlaneWave, merge and shift on the device | 48.31, 48.82, 45.14, 45.14, 45.39 | 47.94, 47.79, 47.99, 48.49, 44.35 | 3.68 | +2.55 (+5.6%) | overlap | yes |
| cuda | f64 | 8 | dense | Dense | Dense | 58.91, 54.43, 55.66, 61.32, 59.30 | 57.76, 54.48, 54.31, 57.20, 56.68 | 6.89 | -2.23 (-3.8%) | overlap | yes |
| host | f32 | 3 | chr2 | Batched | Batched | 44.51, 44.73, 46.07, 44.63, 44.74 | 45.60, 45.24, 45.44, 43.83, 44.36 | 1.56 | +0.51 (+1.1%) | overlap | yes |
| host | f32 | 6 | chr2 | Batched | Batched | 59.83, 58.92, 59.64, 59.39, 59.38 | 59.74, 58.84, 60.29, 59.58, 58.79 | 0.91 | +0.19 (+0.3%) | overlap | yes |
| host | f32 | 8 | chr2 | PlaneWave | PlaneWave | 64.81, 63.68, 63.33, 63.76, 62.73 | 64.13, 63.02, 63.96, 65.96, 64.22 | 2.09 | +0.44 (+0.7%) | overlap | yes |
| host | f64 | 3 | chr2 | Batched | Batched | 78.67, 80.09, 77.37, 79.32, 76.75 | 77.86, 77.55, 79.95, 78.25, 78.48 | 3.34 | -0.43 (-0.5%) | overlap | yes |
| host | f64 | 6 | chr2 | Batched | Batched | 97.38, 99.17, 98.58, 100.20, 99.03 | 98.51, 97.59, 99.22, 98.26, 99.19 | 2.82 | -0.52 (-0.5%) | overlap | yes |
| host | f64 | 8 | chr2 | PlaneWave | PlaneWave | 103.14, 99.84, 100.14, 102.92, 102.37 | 102.61, 101.96, 100.15, 102.04, 102.41 | 3.31 | -0.33 (-0.3%) | overlap | yes |

