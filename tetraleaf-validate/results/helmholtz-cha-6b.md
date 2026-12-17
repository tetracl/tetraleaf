# Helmholtz CHA.6b: the device lists on the same traversal

Task record `docs/helmholtz/tasks/CHA.6b.md`; branch `tbetcke/h-cha-6b`, `main` at ad148fad. The two device builders of
the plane-wave M2L's lists now run each parent through `driver::plane` (CHA.6a's traversal): Laplace's
`plane_wave_parents` (`device.rs`, at attach) and the Helmholtz device's `chunk_lists` (`helmholtz/device/plane_wave.rs`,
when a level call is first prepared), each a list-building `PlaneKernel` driven by the new `plane::parent_frames` (the
run's sources by slot, then the parent call of frames 0, 1 and 2, every computed child served). `PlaneLevel` takes an
offset type (`u16` for the plan's `VList`, `u32` for the Helmholtz device's grouped view) and `parent_call` the frame as
an argument; the host's arithmetic and order are unchanged.

## 1. Summary

- One traversal for the host's merge and shift and both devices' lists: the slot table, the parent runs (the Helmholtz
  device's now from the boxes' Morton keys), the per-parent order of merges, gathers and incoming blocks.
- The lists equal `main`'s: the old builders kept as `#[cfg(test)]` oracles and compared array for array (§2).
- Every device output bit for bit `main`'s on the CPU runtime (the M6), CUDA x86 (dps31) and CUDA GH200 (locust), and the
  host's on NEON and AVX-512 (§3).
- D9: §4.

## 2. The lists against the builders before

- Helmholtz (`the_lists_are_the_builders_before_the_shared_traversal`): 96 cases, full regions of 4³ and 8³ boxes,
  three windows (whole, starting and ending mid-parent, a middle part), boxes without a row, one and three vectors,
  capacities 0 (one parent a chunk), 400, 3,000 and unbounded: every list equal.
- Laplace (`plane_wave_parents_are_the_builders_before_the_shared_traversal`): `Plan::from_key_types` (one rank) on a
  uniform tree of level 3 and the same with two octants of level 3 refined once, every level, p = 8: every parent's
  sources, accumulators, incoming blocks and locals equal.

## 3. Outputs against `main`

| what | machine | cases | result |
| --- | --- | --- | --- |
| Laplace host, `cha-6a-bits.sh` | the M6 (NEON) | 216 files (CHA.6a's set) | 0 differences |
| Laplace host | Kathleen (AVX-512), job 693573 | 216 | 0 differences |
| Laplace device, `BACKEND=cpu` | the M6, CPU runtime | 18 files (f32/f64, p = 8, cube and sphere, 1 and 3 vectors, 1 and 2 ranks) | 0 differences |
| Laplace device, `BACKEND=cuda` | locust (H100) | 18 | 0 differences |
| Laplace device, `BACKEND=cuda` | dps31 (RTX A4000, x86) | 18 | 0 differences |
| Helmholtz device, `cha-5d-ab.py` on `cha-6b-lines.txt` | the M6, CPU runtime | 8 lines | 0 differ |
| Helmholtz device, the same with `--backend cuda` | dps31 | 8 lines | 0 differ |
| Helmholtz device, the first 4 lines on CUDA | locust | 4 lines | 0 differ |

The Laplace device runs take `PlaneWave` (the example names it; every file's line says so). Of the Helmholtz device
lines, the first four take the diagonal form under the defaults at these kD (0 plane-wave launches in their "Device"
table, 24–144 diagonal launches), so they check that path unchanged; lines 5–8 turn the form off, and the device then
runs the exponential M2L's lists: 4, 4, 24 and 4 plane-wave launches on the CPU runtime, 0, 4, 16 and 0 on dps31's CUDA
(lines 5 and 8's degrees above the A4000's waves' limit, so their waves ran on the host). Every checksum and error the
same on both sides.

## 4. D9 (constraint 1)

LOCUST_D9

### Kathleen

Job 693573 (`singlenode`, node-c11a-020, 40 Cascade Lake cores, AVX-512; c11b-004 and c11b-013 excluded; 81 min): the
host bits A/B, then D9 (`tools/helmholtz/cha-7c-d9.sh`, A `main` at ad148fad, B the branch at bbf1d0b3, five runs a side
A B B A A B B A A B), then the same with both sides' loops aligned (`RUSTFLAGS='-C llvm-args=-align-loops=64'`, the
target directories `target-aligned`). Raw outputs `~/projects/fmm-archive/kathleen/cha-6b/`.

The reading: the `PlaneWave` rows (f32 and f64 p = 8, the host traversal's) are within noise in both sets, their ranges
overlapping (normal −0.1 % and +0.9 % untimed; aligned +0.4 % and +1.0 %). In normal builds rows the change does not run
lie beyond the spread both ways, as at CHA.6a and the four tasks before it: slower f32 Rotation (+6.3 %), f64 Classes
(+11.4 %), f64 Dense (+3.6 %), f64 Batched (+2.4 %); faster f32 Classes (−6.5 %), f64 Rotation (−4.3 %). With both sides'
loops aligned every row of the 25 is within noise and every range overlaps. Code placement, taken as recommended (the
lane rules of 2026-12-17; CHA.6a's question 1 the precedent).

#### Normal builds

##### Untimed (the summary's median of 10 evaluations)

| precision | p | strategy (part) | main (ms) | branch (ms) | spread (ms) | Δ median | within noise | ranges | errors equal |
| --- | ---: | --- | --- | --- | ---: | ---: | --- | --- | --- |
| f32 | 3 | Batched (auto) | 78.27, 75.54, 77.54, 77.18, 76.78 | 77.72, 76.13, 73.01, 76.62, 72.32 | 2.73 | -1.05 (-1.4%) | yes | overlap | yes |
| f32 | 6 | Batched (auto) | 112.86, 110.24, 110.60, 112.66, 113.39 | 109.69, 109.94, 111.30, 112.47, 115.55 | 3.15 | -1.36 (-1.2%) | yes | overlap | yes |
| f32 | 6 | Classes (classes) | 291.48, 292.98, 287.00, 293.99, 291.74 | 275.36, 270.91, 273.31, 272.75, 268.50 | 7.00 | -18.99 (-6.5%) | faster beyond | apart, branch faster | yes |
| f32 | 6 | Dense (dense) | 193.03, 190.32, 191.73, 192.84, 198.62 | 190.89, 193.37, 190.54, 189.90, 188.61 | 8.30 | -2.31 (-1.2%) | yes | overlap | yes |
| f32 | 6 | Rotation (rotation) | 308.21, 303.64, 307.05, 305.18, 302.68 | 323.65, 324.33, 331.25, 325.35, 321.24 | 5.53 | +19.15 (+6.3%) | **no** | apart, branch slower | yes |
| f32 | 8 | PlaneWave (auto) | 148.84, 146.69, 146.65, 149.72, 151.40 | 147.04, 149.44, 148.62, 147.44, 149.70 | 4.75 | -0.21 (-0.1%) | yes | overlap | yes |
| f64 | 3 | Batched (auto) | 114.26, 116.59, 112.01, 113.31, 115.44 | 112.84, 114.14, 111.44, 111.18, 108.20 | 4.58 | -2.82 (-2.5%) | yes | overlap | yes |
| f64 | 6 | Batched (auto) | 152.30, 152.99, 151.49, 154.02, 152.43 | 151.17, 157.25, 153.57, 156.11, 160.17 | 2.53 | +3.67 (+2.4%) | **no** | overlap | yes |
| f64 | 6 | Batched (off) | 154.42, 154.82, 150.97, 150.86, 158.10 | 155.66, 160.47, 155.34, 154.86, 155.35 | 7.24 | +0.93 (+0.6%) | yes | overlap | yes |
| f64 | 6 | Classes (classes) | 370.07, 367.08, 364.80, 370.76, 362.72 | 408.84, 404.97, 414.08, 414.09, 406.11 | 8.04 | +41.76 (+11.4%) | **no** | apart, branch slower | yes |
| f64 | 6 | Dense (dense) | 313.84, 311.98, 309.31, 310.10, 312.75 | 323.16, 317.77, 333.57, 319.37, 326.48 | 4.52 | +11.19 (+3.6%) | **no** | apart, branch slower | yes |
| f64 | 6 | Rotation (rotation) | 368.63, 360.15, 365.23, 355.48, 372.64 | 345.77, 349.61, 354.94, 346.40, 351.37 | 17.16 | -15.62 (-4.3%) | yes | apart, branch faster | yes |
| f64 | 8 | PlaneWave (auto) | 201.12, 203.41, 200.41, 200.91, 195.73 | 202.71, 197.76, 202.80, 205.06, 204.25 | 7.68 | +1.89 (+0.9%) | yes | overlap | yes |

##### Kinds timed (`sync`: the kind table's mean evaluation)

| precision | p | part | main (ms) | branch (ms) | spread (ms) | Δ median | within noise | ranges | errors equal |
| --- | ---: | --- | --- | --- | ---: | ---: | --- | --- | --- |
| f32 | 3 | auto | 76.95, 75.79, 76.48, 75.08, 77.67 | 77.35, 76.34, 77.70, 76.65, 76.69 | 2.60 | +0.20 (+0.3%) | yes | overlap | – |
| f32 | 6 | auto | 114.82, 111.39, 111.98, 111.15, 113.08 | 109.50, 108.66, 110.33, 109.98, 113.31 | 3.67 | -2.00 (-1.8%) | yes | overlap | – |
| f32 | 6 | classes | 294.44, 293.57, 296.77, 292.03, 292.24 | 276.88, 278.98, 275.32, 277.71, 270.63 | 4.75 | -16.69 (-5.7%) | faster beyond | apart, branch faster | – |
| f32 | 6 | dense | 198.66, 194.56, 198.19, 193.45, 194.15 | 192.74, 192.25, 193.42, 192.74, 190.38 | 5.21 | -1.82 (-0.9%) | yes | apart, branch faster | – |
| f32 | 6 | rotation | 312.58, 307.73, 311.86, 311.33, 309.31 | 326.63, 332.71, 327.11, 327.65, 326.09 | 4.85 | +15.79 (+5.1%) | **no** | apart, branch slower | – |
| f32 | 8 | auto | 148.72, 148.50, 147.48, 145.05, 147.03 | 148.40, 145.83, 144.76, 148.68, 147.21 | 3.67 | -0.27 (-0.2%) | yes | overlap | – |
| f64 | 3 | auto | 113.46, 108.94, 112.71, 112.98, 115.84 | 114.81, 110.88, 110.69, 115.83, 115.30 | 6.90 | +1.82 (+1.6%) | yes | overlap | – |
| f64 | 6 | auto | 150.66, 147.58, 152.06, 150.27, 153.77 | 157.34, 155.77, 155.35, 155.35, 153.68 | 6.20 | +4.69 (+3.1%) | yes | overlap | – |
| f64 | 6 | classes | 365.64, 370.30, 373.43, 366.05, 374.77 | 416.43, 410.42, 413.12, 416.81, 422.63 | 9.13 | +46.13 (+12.5%) | **no** | apart, branch slower | – |
| f64 | 6 | dense | 309.98, 316.23, 311.45, 317.40, 316.36 | 316.76, 323.43, 322.71, 325.14, 327.34 | 7.42 | +7.20 (+2.3%) | yes | overlap | – |
| f64 | 6 | rotation | 366.87, 358.86, 360.18, 363.96, 361.27 | 352.93, 358.60, 349.35, 348.99, 350.27 | 8.01 | -11.00 (-3.0%) | faster beyond | apart, branch faster | – |
| f64 | 8 | auto | 207.76, 199.11, 199.26, 199.25, 201.10 | 211.23, 203.09, 202.06, 200.53, 195.16 | 8.65 | +2.80 (+1.4%) | yes | overlap | – |

#### Both sides aligned

##### Untimed (the summary's median of 10 evaluations)

| precision | p | strategy (part) | main (ms) | branch (ms) | spread (ms) | Δ median | within noise | ranges | errors equal |
| --- | ---: | --- | --- | --- | ---: | ---: | --- | --- | --- |
| f32 | 3 | Batched (auto) | 74.19, 73.98, 76.23, 75.56, 78.06 | 77.11, 75.25, 74.35, 74.59, 73.79 | 4.08 | -0.97 (-1.3%) | yes | overlap | yes |
| f32 | 6 | Batched (auto) | 110.64, 110.66, 111.45, 112.23, 111.09 | 109.78, 108.66, 111.35, 114.64, 109.89 | 1.60 | -1.20 (-1.1%) | yes | overlap | yes |
| f32 | 6 | Classes (classes) | 281.39, 280.70, 281.28, 283.49, 283.68 | 282.54, 280.27, 278.68, 283.21, 276.23 | 2.98 | -1.12 (-0.4%) | yes | overlap | yes |
| f32 | 6 | Dense (dense) | 194.80, 191.61, 195.03, 192.80, 189.63 | 195.02, 193.66, 192.33, 191.64, 193.15 | 5.40 | +0.35 (+0.2%) | yes | overlap | yes |
| f32 | 6 | Rotation (rotation) | 328.79, 333.62, 331.64, 327.88, 326.36 | 325.23, 322.94, 323.47, 331.31, 327.81 | 7.26 | -3.55 (-1.1%) | yes | overlap | yes |
| f32 | 8 | PlaneWave (auto) | 146.69, 146.12, 144.30, 151.43, 147.20 | 147.22, 145.69, 147.80, 149.20, 143.14 | 7.13 | +0.52 (+0.4%) | yes | overlap | yes |
| f64 | 3 | Batched (auto) | 117.36, 110.74, 112.51, 111.19, 116.77 | 115.49, 107.98, 114.65, 113.35, 114.11 | 6.63 | +1.60 (+1.4%) | yes | overlap | yes |
| f64 | 6 | Batched (auto) | 155.08, 154.74, 152.36, 158.31, 158.40 | 158.73, 155.46, 153.84, 152.29, 145.98 | 6.04 | -1.24 (-0.8%) | yes | overlap | yes |
| f64 | 6 | Batched (off) | 155.00, 158.86, 157.35, 145.43, 157.38 | 155.95, 153.69, 158.37, 153.56, 163.01 | 13.43 | -1.40 (-0.9%) | yes | overlap | yes |
| f64 | 6 | Classes (classes) | 407.62, 405.21, 406.14, 409.78, 405.37 | 405.56, 399.85, 405.04, 403.12, 403.65 | 4.57 | -2.49 (-0.6%) | yes | overlap | yes |
| f64 | 6 | Dense (dense) | 333.49, 324.47, 325.13, 323.33, 329.59 | 327.42, 321.22, 330.56, 322.79, 334.15 | 10.15 | +2.30 (+0.7%) | yes | overlap | yes |
| f64 | 6 | Rotation (rotation) | 364.17, 366.20, 363.57, 365.88, 365.36 | 365.96, 365.96, 361.97, 366.14, 369.30 | 2.64 | +0.60 (+0.2%) | yes | overlap | yes |
| f64 | 8 | PlaneWave (auto) | 197.53, 195.02, 198.35, 204.43, 200.63 | 198.89, 206.06, 200.39, 201.92, 197.74 | 9.41 | +2.04 (+1.0%) | yes | overlap | yes |

##### Kinds timed (`sync`: the kind table's mean evaluation)

| precision | p | part | main (ms) | branch (ms) | spread (ms) | Δ median | within noise | ranges | errors equal |
| --- | ---: | --- | --- | --- | ---: | ---: | --- | --- | --- |
| f32 | 3 | auto | 74.94, 77.09, 75.25, 74.89, 76.55 | 79.00, 75.22, 77.76, 76.79, 76.83 | 2.20 | +1.58 (+2.1%) | yes | overlap | – |
| f32 | 6 | auto | 108.66, 111.10, 110.38, 112.11, 111.40 | 108.16, 111.41, 111.76, 108.86, 110.89 | 3.45 | -0.21 (-0.2%) | yes | overlap | – |
| f32 | 6 | classes | 283.34, 283.48, 280.44, 281.15, 284.07 | 286.11, 282.37, 288.64, 282.32, 281.90 | 3.63 | -0.96 (-0.3%) | yes | overlap | – |
| f32 | 6 | dense | 195.75, 197.14, 192.30, 193.04, 194.50 | 198.77, 194.75, 194.20, 197.10, 196.72 | 4.84 | +2.22 (+1.1%) | yes | overlap | – |
| f32 | 6 | rotation | 334.58, 331.51, 329.57, 327.80, 326.46 | 329.19, 327.76, 324.63, 334.31, 331.70 | 8.12 | -0.38 (-0.1%) | yes | overlap | – |
| f32 | 8 | auto | 148.86, 148.47, 146.87, 148.81, 149.22 | 146.26, 145.43, 150.33, 150.28, 145.95 | 2.36 | -2.55 (-1.7%) | faster beyond | overlap | – |
| f64 | 3 | auto | 108.10, 109.42, 114.95, 110.21, 114.94 | 111.17, 114.40, 111.45, 113.57, 115.92 | 6.85 | +3.36 (+3.1%) | yes | overlap | – |
| f64 | 6 | auto | 156.47, 149.28, 152.23, 156.30, 156.92 | 152.94, 151.84, 159.65, 157.93, 153.57 | 7.64 | -2.73 (-1.7%) | yes | overlap | – |
| f64 | 6 | classes | 405.10, 406.13, 411.46, 409.75, 403.46 | 402.46, 407.60, 406.39, 410.50, 404.65 | 8.00 | +0.27 (+0.1%) | yes | overlap | – |
| f64 | 6 | dense | 328.75, 332.96, 332.35, 326.95, 333.64 | 336.42, 328.96, 327.59, 327.00, 327.60 | 6.69 | -4.75 (-1.4%) | yes | overlap | – |
| f64 | 6 | rotation | 366.92, 366.08, 365.17, 363.95, 365.37 | 370.44, 357.23, 357.67, 373.45, 357.67 | 2.96 | -7.70 (-2.1%) | faster beyond | overlap | – |
| f64 | 8 | auto | 198.75, 199.10, 201.34, 201.08, 201.31 | 203.56, 199.83, 203.38, 202.89, 199.43 | 2.59 | +1.81 (+0.9%) | yes | overlap | – |

## 5. Checks

On the M6: `cargo fmt --all -- --check`; Clippy `-D warnings` (default, `--examples`, `--workspace --all-targets`, exec
`--features cpu,metal`, exec and validate `--features rustfft`); `cargo check -p tetraleaf-exec --features cuda`; docs with
`-D warnings` (default and exec `--features cpu`); at opt-level 1 `cargo test --tests` (CI's skips), `--doc`,
`cargo test --workspace`; `run-mpi-tests.sh` at 2 and 4 ranks (36 launches); `cargo test -p tetraleaf-exec --features cpu
--release` (349 tests) and `-- --ignored` (13): all passed. On locust: `cargo clippy -p tetraleaf-exec --all-targets
--features cpu,cuda -- -D warnings`, `cargo test -p tetraleaf-exec --features cuda --release` and `-- --ignored`: LOCUST_TESTS.
After merging `origin/main` (bench, validate and records; no exec change): CI.
