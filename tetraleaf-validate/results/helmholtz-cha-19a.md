# Helmholtz CHA.19a: the plane-wave device modules' shared half

Record `docs/helmholtz/tasks/CHA.19a.md`; review 2026-12-16, L16. `tetraleaf-kernels`' Laplace module `plane_wave.rs` and the
Helmholtz family's `helmholtz_plane_wave.rs` keep one copy of their kernel-agnostic half in `plane_wave::shared`: the merge
and gather kernels with their launches, `check_csr`, the plan's validation and uploads (`WaveLists`) and the scratch
(`WaveScratch`). The public types wrap them with their own checks, order and messages; the public API is unchanged.

## 1. Size

| file | `main` 734edb15 (lines) | branch (lines) |
| --- | ---: | ---: |
| `plane_wave.rs` | 1,775 | 1,441 |
| `helmholtz_plane_wave.rs` | 1,604 | 1,293 |
| `plane_wave/shared.rs` | — | 561 (docs, the launch asserts and four unit tests included) |
| total | 3,379 | 3,295 |

The two modules lose 645 lines; the duplicated half is held once. The shared launches assert their own bounds (the block
length, the scratch, the shift tables; O(1) on the host per launch), added at the self-review so that their soundness
does not rest on each caller's checks alone.

## 2. Bits

| check | machine | commit | result |
| --- | --- | --- | --- |
| `cargo test -p tetraleaf-kernels --release --features cuda -- --include-ignored` | dps31 (RTX A4000) | 595448d5 | 49 + 133 passed (16 plane-wave tests, both families, f32 and f64, bit for bit against the host `mul_add` replicas) |
| the same | dps31 | 67951c2a | 49 + 133 passed |
| `cargo test -p tetraleaf-kernels --release --features metal -- --ignored` | the M6 | 595448d5 | 65 + 1 passed (Laplace's three plane-wave tests; the Helmholtz plane-wave tests are registered for CUDA only) |
| `BACKEND=cuda tools/helmholtz/tasks/cha-6a-bits.sh`, `main` 734edb15 against the branch | dps31 | 595448d5 | 18 files, 0 differences |
| `BACKEND=metal tools/helmholtz/tasks/cha-6a-bits.sh`, the same | the M6 | 595448d5 | 9 files, 0 differences (every file `PlaneWave`) |
| `cargo test -p tetraleaf-exec --features cuda --release --test helmholtz_device` | dps31 | 595448d5 | 1 passed |
| `cargo test -p tetraleaf-exec --features cuda --release` and `-- --ignored` | dps31 | 67951c2a | 363 passed (plain); 16 passed with `--ignored` (the gates: `multi_rank` 2,031 s, `device_fmm` 479 s, `operator`'s 7 CUDA tests 115 s, …), 0 failed |
| `helmholtz_device`, `mpi_exec` (`--features cuda`) at 2 and 4 ranks (`run-mpi-tests.sh`, opt-level 1) | dps31 | 67951c2a | `mpi_exec` 2 ranks 118.7 s, 4 ranks 116.8 s; `helmholtz_device` 2 ranks 352.2 s, 4 ranks 337.7 s; all passed |
| `cargo test -p tetraleaf-exec --features metal --release -- --ignored` | the M6 | 67951c2a | 18 passed, 0 failed |

## 3. D9 on locust

locust (GH200: 72 Grace cores, H100), 2026-12-19 16:05–16:21, `GATE=1 tools/helmholtz/tasks/group-a-anchor.sh` (CHR.2's D9
command `tools/bench/run.sh --backend host,cuda --precision f32,f64 --degree 3,6,8` as part `chr2`, `--backend cuda
--strategy dense` as part `dense`; N = 10⁶, the cube with gradients, 2 warm-ups and 10 timed evaluations per run), `main`
734edb15 (A) against the branch 595448d5 (B), ten runs in the order A B B A A B B A A B, each side its own checkout and target
directory, the BLAS threads at 1, rustc 1.99.0; other processes at 33–35 % of a core throughout, no run repeated. Raw outputs
`~/projects/fmm-archive/locust/cha-19a-d9/`; table by `tools/helmholtz/tasks/group-a-tables.py`. The branch's last commit
(67951c2a) adds only the shared launches' host asserts after this run.

Reading (the plan's, fixed before the run): D9 passes when every row's ranges overlap or the difference of the medians lies
within `main`'s spread, with the errors equal on every row; the rows that run the changed kernels are CUDA's `PlaneWave` ones
(f32 and f64 at p = 6, 8, part `chr2`). **Every row's ranges overlap and the errors are equal on every row: D9 passes.** The
four `PlaneWave` rows: −1.4 %, 0.0 %, −0.1 %, −0.1 %.

| backend | precision | p | part | strategy main | strategy CHA.19a | main (ms) | CHA.19a (ms) | spread main (ms) | Δ median | ranges | errors equal |
| --- | --- | ---: | --- | --- | --- | --- | --- | ---: | ---: | --- | --- |
| cuda | f32 | 3 | chr2 | Dense | Dense | 11.20, 11.17, 10.90, 10.82, 10.66 | 10.76, 11.82, 10.42, 10.86, 11.11 | 0.54 | -0.05 (-0.4%) | overlap | yes |
| cuda | f32 | 3 | dense | Dense | Dense | 11.50, 11.53, 11.22, 11.24, 10.93 | 11.00, 11.12, 11.19, 11.06, 11.03 | 0.60 | -0.18 (-1.6%) | overlap | yes |
| cuda | f32 | 6 | chr2 | PlaneWave, merge and shift on the device | PlaneWave, merge and shift on the device | 12.79, 12.45, 12.87, 12.63, 12.68 | 12.50, 12.55, 12.13, 12.50, 12.63 | 0.41 | -0.17 (-1.4%) | overlap | yes |
| cuda | f32 | 6 | dense | Dense | Dense | 14.71, 14.13, 14.04, 14.15, 13.95 | 14.44, 14.29, 14.09, 14.21, 14.01 | 0.76 | +0.08 (+0.6%) | overlap | yes |
| cuda | f32 | 8 | chr2 | PlaneWave, merge and shift on the device | PlaneWave, merge and shift on the device | 14.32, 14.27, 14.51, 14.34, 14.48 | 14.63, 13.99, 14.14, 14.60, 14.34 | 0.24 | -0.00 (-0.0%) | overlap | yes |
| cuda | f32 | 8 | dense | Dense | Dense | 19.95, 20.06, 20.46, 20.05, 20.14 | 20.03, 20.61, 20.44, 20.01, 19.69 | 0.51 | -0.03 (-0.2%) | overlap | yes |
| cuda | f64 | 3 | chr2 | Dense | Dense | 15.58, 16.88, 15.56, 15.35, 16.47 | 15.51, 15.42, 16.73, 15.39, 15.22 | 1.52 | -0.17 (-1.1%) | overlap | yes |
| cuda | f64 | 3 | dense | Dense | Dense | 16.00, 16.77, 17.11, 16.82, 17.43 | 16.70, 15.53, 16.77, 16.47, 15.68 | 1.43 | -0.35 (-2.1%) | overlap | yes |
| cuda | f64 | 6 | chr2 | PlaneWave, merge and shift on the device | PlaneWave, merge and shift on the device | 18.01, 17.97, 18.74, 18.78, 18.96 | 18.98, 17.67, 17.81, 18.87, 18.73 | 0.99 | -0.02 (-0.1%) | overlap | yes |
| cuda | f64 | 6 | dense | Dense | Dense | 21.27, 22.70, 21.41, 21.79, 21.61 | 21.57, 20.31, 21.32, 21.52, 20.68 | 1.43 | -0.29 (-1.4%) | overlap | yes |
| cuda | f64 | 8 | chr2 | PlaneWave, merge and shift on the device | PlaneWave, merge and shift on the device | 21.52, 20.78, 20.89, 22.06, 20.56 | 20.85, 21.39, 21.62, 20.53, 20.86 | 1.50 | -0.03 (-0.1%) | overlap | yes |
| cuda | f64 | 8 | dense | Dense | Dense | 30.39, 33.60, 31.25, 31.44, 31.20 | 30.84, 29.99, 31.01, 33.80, 30.61 | 3.21 | -0.41 (-1.3%) | overlap | yes |
| host | f32 | 3 | chr2 | Batched | Batched | 24.71, 25.04, 25.16, 26.95, 25.89 | 25.37, 26.80, 24.69, 25.01, 26.19 | 2.23 | +0.20 (+0.8%) | overlap | yes |
| host | f32 | 6 | chr2 | Batched | Batched | 34.21, 34.51, 33.94, 36.16, 35.37 | 34.36, 36.12, 34.20, 34.22, 35.92 | 2.22 | -0.15 (-0.4%) | overlap | yes |
| host | f32 | 8 | chr2 | PlaneWave | PlaneWave | 38.48, 38.55, 40.54, 40.22, 40.92 | 38.17, 40.22, 39.41, 39.35, 40.33 | 2.44 | -0.82 (-2.0%) | overlap | yes |
| host | f64 | 3 | chr2 | Batched | Batched | 48.82, 47.52, 47.83, 47.69, 48.22 | 48.23, 49.30, 48.27, 47.47, 48.19 | 1.30 | +0.40 (+0.8%) | overlap | yes |
| host | f64 | 6 | chr2 | Batched | Batched | 66.26, 67.44, 67.65, 67.59, 67.89 | 67.43, 67.13, 67.90, 67.55, 67.55 | 1.63 | -0.04 (-0.1%) | overlap | yes |
| host | f64 | 8 | chr2 | PlaneWave | PlaneWave | 74.03, 71.23, 72.25, 72.26, 72.20 | 72.61, 71.32, 71.76, 72.20, 72.53 | 2.80 | -0.05 (-0.1%) | overlap | yes |
