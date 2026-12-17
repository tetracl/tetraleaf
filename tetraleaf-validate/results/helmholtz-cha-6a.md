# Helmholtz CHA.6a: one host plane-wave traversal

Task record `docs/helmholtz/tasks/CHA.6a.md`; branch `tbetcke/h-cha-6a`, `main` at 40e0de5a. The plane-wave M2L's
traversal of both host operators (Laplace's `PlaneWave`, the Helmholtz exponential M2L) now exists once, in
`tetraleaf-exec/src/driver/plane.rs`, generic over the kernel trait `PlaneKernel` (merge per source and per accumulator,
gather per accumulator and per child, convert per child, and clock hooks that only the Helmholtz kernel reads).

## 1. Summary

- One traversal: `SLOT_OF`, `NO_SLOT`, `NO_BOX`, the parent runs (`parent_end`, also `PlaneBuffer::chunk`'s), the
  sources by slot, the parent call's order, the sibling search of the split by child, and the split rule `by_child`
  (each operator's share: Laplace's `PLANE_CHILD_SHARE` 4, the Helmholtz one's 2, now named) exist once. Laplace's
  `operator_plane_wave.rs` keeps its scratch, outgoing waves and `PlanePass` (its arithmetic: `WaveKernel::merge`,
  `gather`, `sums`, the tables' conversions, its tables resolved once per pass); the Helmholtz file keeps its chunked
  buffer, outgoing waves and `WavePass` (`shift_add`, `add`, `shift`, the sums and conversions, its parts' clocks).
- Laplace's outputs bit for bit `main`'s on NEON (the M6, locust) and AVX-512 (Kathleen): §2.
- The Helmholtz outputs bit for bit `main`'s: §3.
- Laplace within D9: on Kathleen every changed-path row in every set, and with both sides aligned all 25 rows; two
  untouched paths move by code placement in normal builds (question 1); on locust's eight clean runs every row
  (question 2). §4.
- Code: −250 lines net in the two operators' files, +330 in `driver/plane.rs` (of which 290 lines are tests and docs).

## 2. Laplace's bits against `main`

`tools/helmholtz/cha-6a-bits.sh` (the example `tools/helmholtz/cha-6a-bits.rs`, copied into both checkouts' examples for
the run and removed after): φ and ∇φ of one evaluation, little-endian, per rank, compared byte for byte; strategy
`PlaneWave` with gradients; f32 and f64; p = 6 and 8; 2·10⁴ points on the cube and on the sphere's surface with one
charge vector, and on the cube with three (`evaluate_many`); the splits auto, parents and children at 1 and 4 threads;
on 1 rank and on 2 (rank r passing every point i with i mod 2 = r, so the level windows start mid-parent). 216 files a
side; each compared against `main`'s, and on each side every split and thread count against parents at 1 thread.

| machine | ISA | files | differences |
| --- | --- | ---: | ---: |
| M6 | NEON | 216 | 0 |
| locust | NEON | 216 | 0 |
| Kathleen (job 693423, node-c11a-122) | AVX-512 | 216 | 0 |

## 3. The Helmholtz outputs against `main`

`tools/helmholtz/cha-5d-ab.py` on `tools/helmholtz/cha-6a-lines.txt` (the M6, release builds of `helmholtz_accuracy`,
`helmholtz_boxes` and `helmholtz_fmm3d` on both sides): every line of CHA.5d's list whose run takes the exponential
M2L on some level (18 lines: the waves by name and under `auto-pw`, every split and raise, the scans, the diagonal form
beside them, the near rules, Yukawa and complex k, 2 ranks with every node and exchange setting, `--settings defaults`),
and six larger cases (W1, W2 at kD = 100, W3 at kD = 200, ε = 10⁻⁸ with two vectors, 2 ranks by child, Yukawa without
pruning, FMM3D's `compare --settings defaults` on W3 at kD = 100) at 4 threads under every split and the waves' buffer
at 32 MB. Each pair's output is compared with the times masked: every checksum, error, count and degree. **24 lines, 0
differ.** A first run had line 22 (2 ranks) differ in timed columns only: one of `main`'s output lines arrived spliced
(Open MPI 5's interleaving of the two ranks' stdout), which shifted the masked columns; its checksum and errors were the
same, and the line run again alone was the same. After merging `origin/main` (#397, CH4.7b1a, which changed
`helmholtz/operator_plane_wave.rs` too) the A/B ran again against `main` at 2778dfe0: 24 lines, 0 differ (line 10, 2
ranks, first differing in one table's rule row from the same splice, the same alone).

## 4. D9 (constraint 1)

`tools/helmholtz/cha-7c-d9.sh` unchanged (A `main` at 40e0de5a in a copy of its own, B the branch at 65d84e54), five runs
a side in the order A B B A A B B A A B, tetraleaf-bench at N = 10⁶ on the cube, host only, every core, 10 timed
evaluations after 2 warm-ups; the auto rows at p = 8 run `PlaneWave` (the changed path), the others are the control.
`tools/helmholtz/cha-7c-d9.py` gives the tables, now with a column "ranges" (B31): "overlap", or "apart" with the side
that is slower when every run of one side is slower than every run of the other. Decision rule, fixed in the plan
before the runs: D9 as signed off (one-sided against `main`'s five-run spread; a failing row may be repeated once and the
repeat counts); a `PlaneWave` row beyond it after the repeat goes to the PR as a question, with both sides' M2L times.

### locust

The GH200's 72 cores, `GATE=1` (each run started with the other processes at most 150 % of a core), two launches of the
whole set, 12:53–13:20 and 13:33–14:09 GMT (raw outputs `~/projects/fmm-archive/locust/cha-6a/`, `d9/` and `d9-rerun/`).
Both were disturbed by another project's tests on locust (the same user; the gate's `ps` measure misses them): in the
first, runs 9 (`main`) and 10 (the branch), the gate log's end of run 9 at 366 % others and a load average of 37, their
times up to 8× the others' (f64 p = 8 `PlaneWave` 839.7 ms against about 100 ms); in the second, runs 1–3, load averages
up to 208 (f64 p = 6 Classes 1,211 ms on the branch). **The reading: the first launch's runs 1–8**, every one started and
ended with the others at 4 % (12 % at run 8's end) and a load average of 10–20 (the bench's own threads), four runs a side
in the order A B B A A B B A, a deviation from D9's five (question 2). On them every row is within noise, the branch
faster beyond the spread in two kind-timed rows and never slower; no row's ranges lie apart with the branch slower. The
changed path's rows (f32 and f64 p = 8 `PlaneWave`): −0.0 % and −1.5 % untimed, −0.7 % and −2.0 % kinds timed. The
two launches in full, with their disturbed runs, are in the archive: in the first, every row within noise (main's
spreads inflated by run 9); in the second, f32 and f64 p = 6 Classes beyond the spread untimed (+6.8 %, +3.2 %; the
branch's medians from its disturbed run 3) and every other row within noise, `PlaneWave` +0.9 % and +0.6 %.

#### Untimed (the summary's median of 10 evaluations)

| precision | p | strategy (part) | main (ms) | branch (ms) | spread (ms) | Δ median | within noise | ranges | errors equal |
| --- | ---: | --- | --- | --- | ---: | ---: | --- | --- | --- |
| f32 | 3 | Batched (auto) | 44.85, 46.48, 45.77, 45.79 | 45.62, 46.23, 46.35, 45.26 | 1.64 | +0.15 (+0.3%) | yes | overlap | yes |
| f32 | 6 | Batched (auto) | 59.29, 60.12, 59.21, 59.67 | 59.14, 58.99, 58.66, 58.85 | 0.91 | -0.56 (-0.9%) | yes | apart, branch faster | yes |
| f32 | 6 | Classes (classes) | 93.51, 93.90, 92.79, 93.90 | 93.14, 93.05, 94.01, 93.70 | 1.11 | -0.28 (-0.3%) | yes | overlap | yes |
| f32 | 6 | Dense (dense) | 77.35, 77.45, 77.41, 77.63 | 77.17, 78.08, 77.15, 77.14 | 0.28 | -0.27 (-0.3%) | yes | overlap | yes |
| f32 | 6 | Rotation (rotation) | 90.75, 91.53, 91.11, 91.06 | 90.15, 90.99, 91.06, 89.84 | 0.79 | -0.52 (-0.6%) | yes | overlap | yes |
| f32 | 8 | PlaneWave (auto) | 63.97, 62.61, 64.07, 62.36 | 63.70, 63.91, 62.63, 62.84 | 1.71 | -0.02 (-0.0%) | yes | overlap | yes |
| f64 | 3 | Batched (auto) | 80.02, 76.65, 79.75, 79.47 | 76.74, 79.80, 78.98, 76.56 | 3.36 | -1.75 (-2.2%) | yes | overlap | yes |
| f64 | 6 | Batched (auto) | 97.39, 99.52, 100.56, 99.31 | 99.03, 98.59, 98.16, 99.10 | 3.17 | -0.60 (-0.6%) | yes | overlap | yes |
| f64 | 6 | Batched (off) | 97.80, 98.10, 98.11, 100.08 | 99.98, 99.34, 98.08, 97.07 | 2.28 | +0.60 (+0.6%) | yes | overlap | yes |
| f64 | 6 | Classes (classes) | 143.17, 146.01, 143.50, 144.66 | 142.26, 146.31, 145.83, 145.13 | 2.85 | +1.40 (+1.0%) | yes | overlap | yes |
| f64 | 6 | Dense (dense) | 137.70, 139.23, 138.21, 138.33 | 137.47, 136.53, 137.36, 137.22 | 1.53 | -0.98 (-0.7%) | yes | apart, branch faster | yes |
| f64 | 6 | Rotation (rotation) | 123.62, 127.60, 124.23, 127.48 | 126.73, 127.31, 127.73, 126.20 | 3.98 | +1.17 (+0.9%) | yes | overlap | yes |
| f64 | 8 | PlaneWave (auto) | 98.89, 103.07, 104.92, 99.50 | 102.03, 99.81, 99.80, 98.81 | 6.03 | -1.48 (-1.5%) | yes | overlap | yes |

#### Kinds timed (`sync`: the kind table's mean evaluation)

| precision | p | part | main (ms) | branch (ms) | spread (ms) | Δ median | within noise | ranges | errors equal |
| --- | ---: | --- | --- | --- | ---: | ---: | --- | --- | --- |
| f32 | 3 | auto | 47.24, 47.45, 47.39, 47.04 | 46.67, 46.79, 46.33, 46.44 | 0.41 | -0.76 (-1.6%) | faster beyond | apart, branch faster | – |
| f32 | 6 | auto | 59.97, 59.93, 59.15, 59.21 | 59.17, 58.58, 58.77, 59.11 | 0.82 | -0.63 (-1.1%) | yes | overlap | – |
| f32 | 6 | classes | 93.26, 93.32, 93.25, 93.60 | 93.00, 92.86, 93.97, 93.07 | 0.35 | -0.25 (-0.3%) | yes | overlap | – |
| f32 | 6 | dense | 77.41, 78.18, 78.23, 76.88 | 78.51, 79.08, 77.84, 77.47 | 1.36 | +0.38 (+0.5%) | yes | overlap | – |
| f32 | 6 | rotation | 91.50, 91.42, 91.93, 91.30 | 90.30, 91.11, 90.61, 89.98 | 0.62 | -1.00 (-1.1%) | faster beyond | apart, branch faster | – |
| f32 | 8 | auto | 61.99, 62.98, 63.29, 61.72 | 61.97, 62.32, 62.08, 61.32 | 1.57 | -0.46 (-0.7%) | yes | overlap | – |
| f64 | 3 | auto | 78.92, 81.25, 81.34, 80.44 | 79.45, 81.01, 79.66, 80.61 | 2.42 | -0.71 (-0.9%) | yes | overlap | – |
| f64 | 6 | auto | 97.79, 98.82, 100.51, 98.04 | 98.52, 97.95, 98.85, 99.20 | 2.72 | +0.26 (+0.3%) | yes | overlap | – |
| f64 | 6 | classes | 142.33, 148.20, 143.91, 145.71 | 141.72, 146.28, 147.95, 143.20 | 5.87 | -0.07 (-0.0%) | yes | overlap | – |
| f64 | 6 | dense | 138.10, 139.74, 137.30, 136.90 | 137.79, 136.86, 137.37, 137.22 | 2.84 | -0.40 (-0.3%) | yes | overlap | – |
| f64 | 6 | rotation | 124.01, 123.45, 124.93, 128.19 | 124.67, 127.12, 123.34, 126.94 | 4.75 | +1.34 (+1.1%) | yes | overlap | – |
| f64 | 8 | auto | 99.84, 103.64, 102.13, 99.01 | 98.59, 98.64, 99.22, 102.35 | 4.63 | -2.05 (-2.0%) | yes | overlap | – |

### Kathleen

One `singlenode` job each, node-c11a-122 both times (40 Cascade Lake cores, AVX-512; c11b-004 and c11b-013 excluded):
job 693423 (the bits A/B, then D9; 40.6 min), job 693444 (D9's repeat of the parts classes and rotation, then the whole
set with both sides' loops aligned: `RUSTFLAGS='-C llvm-args=-align-loops=64'`, target directories `target-aligned`;
56.1 min). Raw outputs `~/projects/fmm-archive/kathleen/cha-6a/` (`d9/`, `repeat/`, `aligned/`).

The reading: the changed path's rows (f32 and f64 p = 8 `PlaneWave`) are within noise in every set, their ranges
overlapping (untimed +1.8 % and −1.2 %; aligned +0.1 % and +1.3 %). Four control rows, on paths the change does not run
(the M2L of Classes and Rotation goes through `driver::m2l`, never the plane-wave traversal), lie beyond the spread with
their ranges apart in the first launch, two each way: f32 Classes +6.3 % and f64 Rotation +5.2 % slower, f32 Rotation
−3.2 % and f64 Classes −3.9 % faster; D9's repeat gives the same four, each the same way (+6.2 %, +4.5 %, −3.3 %, −4.8 %
untimed). With both sides' loops aligned every row of the 25 is within noise and every range overlaps (f32 Classes
+0.0 %, f64 Rotation −0.3 %). Code placement, as at CHA.7c, CH8.1d, CH8.6a and CHA.5f, read on aligned builds as review
2026-12-14's B33 asks after three placements accepted in a row (question 1).

#### The first launch (job 693423)

##### Untimed (the summary's median of 10 evaluations)

| precision | p | strategy (part) | main (ms) | branch (ms) | spread (ms) | Δ median | within noise | ranges | errors equal |
| --- | ---: | --- | --- | --- | ---: | ---: | --- | --- | --- |
| f32 | 3 | Batched (auto) | 76.01, 77.59, 73.57, 73.97, 73.57 | 78.17, 79.06, 76.05, 74.61, 74.72 | 4.02 | +2.08 (+2.8%) | yes | overlap | yes |
| f32 | 6 | Batched (auto) | 109.98, 109.03, 111.48, 109.64, 110.20 | 112.89, 111.31, 111.32, 112.68, 111.11 | 2.46 | +1.34 (+1.2%) | yes | overlap | yes |
| f32 | 6 | Classes (classes) | 271.08, 272.37, 275.42, 274.44, 271.67 | 290.34, 295.36, 286.84, 289.42, 289.53 | 4.34 | +17.16 (+6.3%) | **no** | apart, branch slower | yes |
| f32 | 6 | Dense (dense) | 194.58, 191.71, 192.81, 193.57, 191.47 | 193.53, 189.57, 196.29, 192.89, 196.89 | 3.11 | +0.72 (+0.4%) | yes | overlap | yes |
| f32 | 6 | Rotation (rotation) | 321.31, 324.31, 323.46, 317.64, 320.98 | 310.94, 314.48, 310.30, 314.03, 309.54 | 6.66 | -10.37 (-3.2%) | faster beyond | apart, branch faster | yes |
| f32 | 8 | PlaneWave (auto) | 148.97, 151.48, 148.64, 149.54, 148.13 | 151.81, 149.01, 153.03, 150.32, 151.59 | 3.35 | +2.62 (+1.8%) | yes | overlap | yes |
| f64 | 3 | Batched (auto) | 112.40, 112.06, 113.73, 108.34, 111.90 | 105.73, 111.77, 110.36, 113.66, 107.50 | 5.38 | -1.70 (-1.5%) | yes | overlap | yes |
| f64 | 6 | Batched (auto) | 155.35, 147.88, 151.51, 155.10, 155.53 | 153.01, 150.51, 149.21, 156.57, 149.36 | 7.65 | -4.59 (-3.0%) | yes | overlap | yes |
| f64 | 6 | Batched (off) | 150.13, 158.66, 150.65, 155.21, 151.63 | 151.44, 155.51, 150.90, 153.23, 151.77 | 8.53 | +0.14 (+0.1%) | yes | overlap | yes |
| f64 | 6 | Classes (classes) | 389.21, 373.54, 380.75, 385.43, 379.19 | 365.17, 365.76, 365.50, 368.71, 368.85 | 15.67 | -14.99 (-3.9%) | yes | apart, branch faster | yes |
| f64 | 6 | Dense (dense) | 308.91, 305.52, 311.36, 306.90, 308.38 | 323.07, 308.80, 311.08, 308.37, 319.04 | 5.84 | +2.70 (+0.9%) | yes | overlap | yes |
| f64 | 6 | Rotation (rotation) | 348.05, 341.19, 346.50, 346.89, 355.04 | 367.87, 361.53, 371.69, 363.88, 364.91 | 13.84 | +18.02 (+5.2%) | **no** | apart, branch slower | yes |
| f64 | 8 | PlaneWave (auto) | 201.44, 201.89, 197.49, 199.28, 200.61 | 198.13, 199.64, 194.19, 207.60, 196.78 | 4.39 | -2.47 (-1.2%) | yes | overlap | yes |

##### Kinds timed (`sync`: the kind table's mean evaluation)

| precision | p | part | main (ms) | branch (ms) | spread (ms) | Δ median | within noise | ranges | errors equal |
| --- | ---: | --- | --- | --- | ---: | ---: | --- | --- | --- |
| f32 | 3 | auto | 77.80, 75.16, 74.28, 77.31, 74.31 | 78.60, 77.86, 77.50, 76.67, 76.92 | 3.52 | +2.34 (+3.1%) | yes | overlap | – |
| f32 | 6 | auto | 112.19, 110.36, 108.49, 112.87, 108.44 | 111.55, 112.55, 111.98, 113.16, 112.65 | 4.43 | +2.19 (+2.0%) | yes | overlap | – |
| f32 | 6 | classes | 275.11, 271.79, 274.89, 277.75, 277.01 | 296.87, 294.31, 296.62, 290.99, 287.88 | 5.96 | +19.20 (+7.0%) | **no** | apart, branch slower | – |
| f32 | 6 | dense | 194.86, 192.00, 195.27, 193.70, 195.96 | 193.90, 191.71, 191.76, 195.00, 194.54 | 3.96 | -0.96 (-0.5%) | yes | overlap | – |
| f32 | 6 | rotation | 323.70, 325.65, 325.54, 324.08, 322.30 | 314.56, 315.35, 310.13, 313.43, 313.20 | 3.35 | -10.66 (-3.3%) | faster beyond | apart, branch faster | – |
| f32 | 8 | auto | 150.49, 145.87, 150.96, 150.63, 150.67 | 152.70, 150.83, 151.44, 153.08, 151.18 | 5.09 | +0.81 (+0.5%) | yes | overlap | – |
| f64 | 3 | auto | 110.74, 110.21, 111.64, 111.11, 111.56 | 109.95, 109.77, 107.56, 112.53, 109.80 | 1.42 | -1.31 (-1.2%) | yes | overlap | – |
| f64 | 6 | auto | 156.23, 155.09, 154.94, 154.87, 154.05 | 151.33, 151.72, 154.58, 154.70, 150.48 | 2.18 | -3.22 (-2.1%) | faster beyond | overlap | – |
| f64 | 6 | classes | 385.60, 384.50, 381.96, 388.87, 385.46 | 367.27, 366.92, 370.53, 375.18, 372.18 | 6.91 | -14.93 (-3.9%) | faster beyond | apart, branch faster | – |
| f64 | 6 | dense | 305.58, 311.51, 306.75, 307.49, 303.54 | 307.38, 314.52, 308.67, 307.05, 312.83 | 7.97 | +1.92 (+0.6%) | yes | overlap | – |
| f64 | 6 | rotation | 343.53, 347.64, 351.17, 350.24, 353.17 | 369.38, 366.57, 369.68, 366.37, 363.37 | 9.64 | +16.33 (+4.7%) | **no** | apart, branch slower | – |
| f64 | 8 | auto | 202.16, 201.45, 197.88, 200.65, 198.24 | 201.20, 197.72, 200.65, 201.52, 210.62 | 4.29 | +0.54 (+0.3%) | yes | overlap | – |

#### D9's repeat of the failing parts (job 693444, step 1)

##### Untimed (the summary's median of 10 evaluations)

| precision | p | strategy (part) | main (ms) | branch (ms) | spread (ms) | Δ median | within noise | ranges | errors equal |
| --- | ---: | --- | --- | --- | ---: | ---: | --- | --- | --- |
| f32 | 6 | Classes (classes) | 279.94, 274.58, 274.44, 273.73, 268.09 | 291.40, 291.58, 291.65, 288.23, 290.00 | 11.85 | +16.96 (+6.2%) | **no** | apart, branch slower | yes |
| f32 | 6 | Rotation (rotation) | 324.49, 321.53, 330.31, 322.76, 318.53 | 316.29, 316.19, 308.78, 305.84, 312.17 | 11.77 | -10.59 (-3.3%) | yes | apart, branch faster | yes |
| f64 | 6 | Classes (classes) | 389.43, 389.69, 385.55, 381.70, 382.50 | 367.12, 373.71, 370.34, 365.46, 363.52 | 7.99 | -18.44 (-4.8%) | faster beyond | apart, branch faster | yes |
| f64 | 6 | Rotation (rotation) | 349.11, 354.62, 346.56, 347.64, 350.55 | 364.49, 368.58, 370.42, 362.36, 364.71 | 8.07 | +15.59 (+4.5%) | **no** | apart, branch slower | yes |

##### Kinds timed (`sync`: the kind table's mean evaluation)

| precision | p | part | main (ms) | branch (ms) | spread (ms) | Δ median | within noise | ranges | errors equal |
| --- | ---: | --- | --- | --- | ---: | ---: | --- | --- | --- |
| f32 | 6 | classes | 272.90, 274.32, 276.91, 276.91, 274.35 | 291.05, 291.52, 294.72, 290.96, 289.50 | 4.01 | +16.69 (+6.1%) | **no** | apart, branch slower | – |
| f32 | 6 | rotation | 325.73, 328.44, 324.13, 324.97, 317.94 | 312.77, 306.94, 315.73, 316.21, 309.91 | 10.49 | -12.20 (-3.8%) | faster beyond | apart, branch faster | – |
| f64 | 6 | classes | 384.71, 399.94, 383.03, 384.18, 394.00 | 372.40, 370.54, 370.05, 366.71, 368.26 | 16.91 | -14.66 (-3.8%) | yes | apart, branch faster | – |
| f64 | 6 | rotation | 350.43, 357.29, 349.40, 352.64, 348.09 | 360.72, 366.82, 362.08, 372.05, 364.61 | 9.20 | +14.18 (+4.0%) | **no** | apart, branch slower | – |

#### Both sides aligned (job 693444, step 2)

##### Untimed (the summary's median of 10 evaluations)

| precision | p | strategy (part) | main (ms) | branch (ms) | spread (ms) | Δ median | within noise | ranges | errors equal |
| --- | ---: | --- | --- | --- | ---: | ---: | --- | --- | --- |
| f32 | 3 | Batched (auto) | 78.07, 75.87, 74.09, 77.31, 77.41 | 76.00, 73.78, 76.23, 75.71, 77.52 | 3.98 | -1.31 (-1.7%) | yes | overlap | yes |
| f32 | 6 | Batched (auto) | 110.97, 111.21, 112.67, 110.64, 106.68 | 111.92, 114.87, 107.93, 109.53, 109.59 | 5.99 | -1.37 (-1.2%) | yes | overlap | yes |
| f32 | 6 | Classes (classes) | 278.71, 290.42, 290.13, 281.40, 279.68 | 277.31, 282.29, 281.44, 280.90, 285.56 | 11.71 | +0.04 (+0.0%) | yes | overlap | yes |
| f32 | 6 | Dense (dense) | 191.11, 190.32, 194.79, 191.26, 192.37 | 193.76, 193.32, 194.72, 192.69, 192.58 | 4.47 | +2.06 (+1.1%) | yes | overlap | yes |
| f32 | 6 | Rotation (rotation) | 329.53, 328.88, 329.22, 337.96, 332.44 | 329.57, 325.12, 324.72, 326.34, 332.03 | 9.08 | -3.18 (-1.0%) | yes | overlap | yes |
| f32 | 8 | PlaneWave (auto) | 150.68, 149.39, 151.29, 148.10, 149.96 | 151.16, 151.85, 148.61, 150.09, 149.44 | 3.18 | +0.13 (+0.1%) | yes | overlap | yes |
| f64 | 3 | Batched (auto) | 115.75, 108.33, 111.38, 113.27, 109.90 | 109.53, 118.61, 116.76, 117.26, 113.34 | 7.41 | +5.38 (+4.8%) | yes | overlap | yes |
| f64 | 6 | Batched (auto) | 159.42, 155.50, 152.45, 153.40, 150.97 | 156.32, 149.41, 155.94, 158.89, 154.51 | 8.45 | +2.54 (+1.7%) | yes | overlap | yes |
| f64 | 6 | Batched (off) | 150.44, 158.79, 157.52, 155.34, 144.51 | 154.92, 158.73, 152.81, 155.28, 155.38 | 14.28 | -0.06 (-0.0%) | yes | overlap | yes |
| f64 | 6 | Classes (classes) | 399.91, 406.26, 404.84, 402.68, 404.31 | 402.17, 407.11, 411.52, 406.45, 413.18 | 6.36 | +2.80 (+0.7%) | yes | overlap | yes |
| f64 | 6 | Dense (dense) | 323.53, 326.14, 323.24, 325.01, 323.22 | 326.88, 323.33, 318.97, 323.33, 324.72 | 2.93 | -0.20 (-0.1%) | yes | overlap | yes |
| f64 | 6 | Rotation (rotation) | 363.05, 372.30, 365.60, 354.81, 368.26 | 363.60, 364.49, 369.32, 369.86, 360.62 | 17.50 | -1.12 (-0.3%) | yes | overlap | yes |
| f64 | 8 | PlaneWave (auto) | 213.81, 200.89, 201.08, 200.06, 200.75 | 204.22, 203.47, 200.53, 205.32, 194.97 | 13.75 | +2.59 (+1.3%) | yes | overlap | yes |

##### Kinds timed (`sync`: the kind table's mean evaluation)

| precision | p | part | main (ms) | branch (ms) | spread (ms) | Δ median | within noise | ranges | errors equal |
| --- | ---: | --- | --- | --- | ---: | ---: | --- | --- | --- |
| f32 | 3 | auto | 74.66, 78.08, 78.78, 77.01, 75.23 | 75.92, 76.84, 73.69, 74.57, 75.85 | 4.12 | -1.16 (-1.5%) | yes | overlap | – |
| f32 | 6 | auto | 107.03, 112.41, 111.19, 110.98, 110.38 | 109.32, 113.19, 111.41, 108.67, 110.38 | 5.38 | -0.60 (-0.5%) | yes | overlap | – |
| f32 | 6 | classes | 286.02, 282.82, 289.21, 282.03, 286.53 | 283.84, 286.42, 283.33, 286.58, 287.60 | 7.17 | +0.39 (+0.1%) | yes | overlap | – |
| f32 | 6 | dense | 197.10, 196.38, 197.28, 193.96, 194.32 | 194.34, 198.11, 194.70, 193.34, 194.65 | 3.32 | -1.73 (-0.9%) | yes | overlap | – |
| f32 | 6 | rotation | 337.73, 333.80, 332.37, 331.08, 330.80 | 336.58, 330.39, 327.89, 329.95, 327.32 | 6.94 | -2.42 (-0.7%) | yes | overlap | – |
| f32 | 8 | auto | 150.68, 151.45, 151.71, 151.34, 150.87 | 147.34, 150.77, 148.69, 151.80, 150.41 | 1.03 | -0.93 (-0.6%) | yes | overlap | – |
| f64 | 3 | auto | 111.91, 110.72, 113.31, 112.30, 107.16 | 110.03, 112.23, 114.36, 115.52, 112.76 | 6.15 | +0.85 (+0.8%) | yes | overlap | – |
| f64 | 6 | auto | 162.19, 153.43, 157.59, 159.00, 153.81 | 153.27, 154.50, 158.13, 157.34, 158.62 | 8.75 | -0.25 (-0.2%) | yes | overlap | – |
| f64 | 6 | classes | 410.93, 406.18, 402.96, 403.17, 402.05 | 408.86, 405.35, 404.76, 404.08, 411.47 | 8.88 | +2.18 (+0.5%) | yes | overlap | – |
| f64 | 6 | dense | 327.41, 323.00, 317.76, 326.90, 325.53 | 324.53, 333.87, 323.37, 330.28, 325.08 | 9.65 | -0.45 (-0.1%) | yes | overlap | – |
| f64 | 6 | rotation | 364.28, 364.79, 367.37, 370.97, 363.74 | 370.97, 380.59, 368.38, 366.92, 365.43 | 7.23 | +3.60 (+1.0%) | yes | overlap | – |
| f64 | 8 | auto | 210.32, 201.77, 204.63, 204.29, 201.48 | 202.26, 201.33, 203.71, 203.39, 200.46 | 8.84 | -2.03 (-1.0%) | yes | overlap | – |

## 5. Checks

On the M6 (sandboxed; `/verify`): `cargo fmt --all -- --check`; Clippy `-D warnings` (default, `--examples`,
`--workspace --all-targets`, `-p tetraleaf-exec --all-targets --features cpu,metal`, `-p tetraleaf-exec -p
tetraleaf-validate --all-targets --features rustfft`); `cargo check -p tetraleaf-exec --features cuda`; `cargo doc
--no-deps` with `RUSTDOCFLAGS="-D warnings"`; at opt-level 1 (`target/opt1`) `cargo test --tests` with CI's skips,
`cargo test --doc`, `cargo test --workspace` (the five Helmholtz FMM executables at one rank); the MPI list
(`run-mpi-tests.sh`, 18 executables) at 2 and 4 ranks, 36 launches; `cargo test -p tetraleaf-exec --features cpu --release
--test helmholtz_device`. All passed. The traversal's unit tests (`driver::plane::tests`, 4; 0.15 s at opt-level 0):
`sources_by_slot` against a brute force over an 8³ level's V lists, the split by child against by parents (serially and
on 4 threads, every frame, windows starting and ending mid-parent, boxes not computed, two values per box), siblings
outside the window, the split rule.

## 6. Questions for sign-off

1. D9 on Kathleen: accept the four control rows beyond the spread in normal builds (f32 Classes +6.3 % and +6.2 %
   repeated, f64 Rotation +5.2 % and +4.5 %; f32 Rotation and f64 Classes faster beyond) as code placement, since
   Classes and Rotation never run the changed code and with both sides' loops aligned all 25 rows are within noise
   (recommended); or investigate them before merging.
2. D9 on locust: accept the reading on the first launch's clean runs 1–8, four a side (every row within noise, never
   slower beyond), both five-run launches being disturbed by another project's tests (recommended); or a third locust
   launch of five a side in a quiet window, after CHA.6d's load-average gate.
