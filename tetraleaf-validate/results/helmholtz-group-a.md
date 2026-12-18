# Helmholtz group A: one slot map and one chunk budget (CHA.6c), B42's anchor (CHA.6d)

Task record `docs/helmholtz/tasks/group-a.md`; branch `tbetcke/h-group-a`, `main` at e6ab258e. Raw outputs
`~/projects/fmm-archive/{kathleen,locust}/group-a/`.

## 1. Summary

- **CHA.6c.** The three chunked Helmholtz M2L buffers share `helmholtz/operator_buffers.rs`: `SlotMap` (a level's distinct
  sources to slots: the waves' chunk in first-reading order, the diagonal form's level in ascending box order) and
  `ChunkBudget` (the byte bound and the peak: the waves' and RCR's bounds, the diagonal form's peak with no bound).
  `RcrBuffer`'s slots are a chunk's pairs by angle class, not distinct sources, so it takes the budget alone. Every output
  bit for bit `main`'s: the harness A/B 15/15 lines on NEON (the M6) and on AVX-512 (Kathleen), every existing test of the
  buffers at every bound, split and chunk width, the MPI list at 2 and 4 ranks (§2).
- **CHA.6d.** The anchor: Laplace's benchmark of today (this branch) against CHR.2's baseline `f4a2c71`, five runs a side
  in the order A B B A A B B A A B. Every row whose strategy is the same on both sides overlaps the anchor's range with
  equal errors, on locust's host and H100 and on Kathleen (§3). The rows that moved moved by a recorded default: CUDA's
  `PlaneWave` at f32 p = 6–10 and f64 p = 6–20 (Helmholtz CH7.5e), 18–21 % faster at p = 8.
- **B42's "other".** CUDA f64 p = 8 at N = 10⁶ (Dense) reads 53.4–60.4 ms today and 54.9–58.3 ms at the anchor, its "other"
  32 ms at both: the doubling against `device-path.md` §18's 25.79 ms predates CHR.2's baseline. §4: the records place it
  in Phase 5 T6 (#83, the charges' forward and the output's backward through `Redistribution` on every evaluation), and
  the two-commit check confirms it: 22.8 ms at #83's parent, 55.0–58.9 ms at #83, "other" 0.03 → 34.7 ms. `device-path.md`
  §18 gains the line; roadmap CHA.22 measures and trims the step.

## 2. CHA.6c: the buffers

| buffer | before | after |
| --- | --- | --- |
| `PlaneBuffer` (the waves) | `position` per box, `sources` per position, `forget`; `bound`, `peak` | `SlotMap` (`insert` up to the chunk's capacity, `truncate` on a parent that does not fit, `clear` after the chunk); `ChunkBudget` (floor `MIN_BUFFER_BOXES`) |
| `RcrBuffer` (Rotation by pairs) | `bound`, `peak`; `order`, `slot_of` (a chunk's pairs by class) | `ChunkBudget` (floor the threads); `order`, `slot_of` kept |
| `DiagonalBuffer` | `slot_of` (slot + 1, refilled each call over the level's boxes), `slot_source`; `peak` | `SlotMap` (`insert` per diagonal pair, `sort`, `clear` after the targets); `ChunkBudget` with no bound |

No public API, table, convention or Laplace path changes; the capacity formula is the old two's (a unit test over a grid
of bounds, item sizes, floors and items), the slot orders are the old ones, and the byte reports grow by the same calls
(equal by the code; the tests' relations: `plane_wave.rs`' whole-level bytes, the diagonal peak across chunk widths).

| check | where | result |
| --- | --- | --- |
| `tools/helmholtz/cha-5d-ab.py` on `tools/helmholtz/tasks/group-a-lines.txt` (waves at every split, budgets 1 MB to whole; the diagonal form at budgets 1 MB to max, per rank and per node; RCR by pairs, boxes, auto at 2–4 threads; 1 and 2 ranks; W1–W3 at 2·10⁴ points; FMM3D's compare; the box study) | the M6 (NEON) | 15 lines, 0 differ |
| the same | Kathleen (AVX-512), job 693610 | 15 lines, 0 differ |
| `SlotMap`, `ChunkBudget` unit tests | the M6 | passed |
| `tests/helmholtz` (189), the MPI list at 2 and 4 ranks (`helmholtz_m2l`'s buffer checks, `helmholtz_yukawa`'s buffer report) | the M6 | passed |

## 3. CHA.6d: the anchor

Both sides built by rustc 1.99.0 (the branch's pin; CHR.2 ran the same), release, every BLAS thread variable at 1;
`tools/bench/run.sh` of each side: N = 10⁶, the cube with gradients, 2 warm-ups, 10 timed evaluations; "Untimed" is the
summary's median, "Kinds timed" a second build with kind timings `sync`. `tools/helmholtz/tasks/group-a-anchor.sh`, tables
`tools/helmholtz/tasks/group-a-tables.py`. The anchor is a record, not D9's pass or fail: no verdict column.

### locust (72 Neoverse V2 cores, the H100; GATE=1, no run contended)

2026-12-18 00:44–01:07 GMT. Parts `chr2` (CHR.2's command, `--backend host,cuda`, each side's defaults) and `dense` (CUDA
`--strategy dense`, the one CUDA strategy both sides share). Side A's `run.sh` sourced its own `env.sh` (the same toolchain
and spack environment; the plan's decision 8).

The reading: every host row and every CUDA row of one strategy on both sides (`dense`, and `chr2` at p = 3) overlaps the
anchor's range with equal errors; f64 p = 3 `chr2` moves +6.9 % within the anchor's 3.66 ms spread. The `chr2` rows at p = 6
and 8 compare the anchor's Dense with today's PlaneWave (CH7.5e's default): f32 p = 8 −20.7 %, f64 p = 8 −18.4 %, f32 p = 6
−5.4 %, f64 p = 6 within the spread. Load and output are 0.1 ms lower today on CUDA; "other" is 15–16 ms (f32) and 31–35 ms
(f64) on both sides (§4).

#### Untimed (the summary's median of 10 evaluations)

| backend | precision | p | part | strategy f4a2c71 | strategy branch | f4a2c71 (ms) | branch (ms) | spread f4a2c71 (ms) | Δ median | ranges | errors equal |
| --- | --- | ---: | --- | --- | --- | --- | --- | ---: | ---: | --- | --- |
| cuda | f32 | 3 | chr2 | Dense | Dense | 23.27, 22.32, 22.83, 22.68, 22.65 | 22.36, 22.07, 22.77, 22.79, 22.75 | 0.95 | +0.07 (+0.3%) | overlap | yes |
| cuda | f32 | 3 | dense | Dense | Dense | 22.27, 22.91, 23.40, 21.28, 23.25 | 21.86, 22.26, 21.87, 22.25, 22.23 | 2.12 | -0.67 (-2.9%) | overlap | yes |
| cuda | f32 | 6 | chr2 | Dense | PlaneWave, merge and shift on the device | 25.18, 25.96, 25.25, 24.98, 25.99 | 24.66, 24.23, 23.89, 22.99, 23.66 | 1.01 | -1.37 (-5.4%) | apart, branch faster | no |
| cuda | f32 | 6 | dense | Dense | Dense | 26.30, 25.28, 26.18, 26.41, 25.62 | 26.04, 26.30, 25.79, 25.42, 24.84 | 1.14 | -0.39 (-1.5%) | overlap | yes |
| cuda | f32 | 8 | chr2 | Dense | PlaneWave, merge and shift on the device | 32.41, 30.56, 32.16, 31.44, 30.52 | 24.61, 24.62, 25.24, 24.93, 25.32 | 1.89 | -6.50 (-20.7%) | apart, branch faster | no |
| cuda | f32 | 8 | dense | Dense | Dense | 32.20, 31.11, 31.11, 31.69, 31.60 | 31.52, 31.87, 31.26, 32.46, 31.74 | 1.09 | +0.14 (+0.5%) | overlap | yes |
| cuda | f64 | 3 | chr2 | Dense | Dense | 40.70, 40.36, 40.96, 44.02, 40.95 | 44.56, 40.58, 44.06, 41.52, 43.78 | 3.66 | +2.83 (+6.9%) | overlap | yes |
| cuda | f64 | 3 | dense | Dense | Dense | 40.59, 40.35, 44.08, 40.00, 40.59 | 40.30, 41.44, 40.26, 40.71, 43.98 | 4.08 | +0.12 (+0.3%) | overlap | yes |
| cuda | f64 | 6 | chr2 | Dense | PlaneWave, merge and shift on the device | 45.59, 43.05, 50.07, 49.31, 46.06 | 46.31, 46.55, 46.51, 43.34, 42.78 | 7.02 | +0.25 (+0.5%) | overlap | no |
| cuda | f64 | 6 | dense | Dense | Dense | 45.30, 44.98, 48.78, 45.69, 44.99 | 45.11, 46.55, 45.57, 44.30, 49.50 | 3.79 | +0.27 (+0.6%) | overlap | yes |
| cuda | f64 | 8 | chr2 | Dense | PlaneWave, merge and shift on the device | 54.98, 56.63, 58.48, 58.36, 51.55 | 48.83, 46.12, 48.67, 44.95, 46.23 | 6.93 | -10.40 (-18.4%) | apart, branch faster | no |
| cuda | f64 | 8 | dense | Dense | Dense | 54.96, 58.30, 57.52, 58.08, 54.86 | 58.25, 55.47, 60.43, 53.39, 59.05 | 3.44 | +0.72 (+1.3%) | overlap | yes |
| host | f32 | 3 | chr2 | Batched | Batched | 45.80, 45.64, 44.39, 44.93, 45.18 | 43.94, 45.00, 45.55, 45.07, 44.76 | 1.41 | -0.18 (-0.4%) | overlap | yes |
| host | f32 | 6 | chr2 | Batched | Batched | 58.89, 58.80, 58.98, 58.31, 59.20 | 59.17, 59.72, 59.15, 59.04, 58.68 | 0.88 | +0.26 (+0.4%) | overlap | yes |
| host | f32 | 8 | chr2 | PlaneWave | PlaneWave | 65.42, 66.70, 63.71, 64.91, 66.23 | 63.80, 63.81, 63.27, 63.29, 63.83 | 2.99 | -1.62 (-2.5%) | overlap | yes |
| host | f64 | 3 | chr2 | Batched | Batched | 80.09, 79.93, 78.60, 80.16, 79.49 | 79.28, 80.12, 79.49, 78.50, 76.65 | 1.56 | -0.65 (-0.8%) | overlap | yes |
| host | f64 | 6 | chr2 | Batched | Batched | 98.98, 98.02, 98.53, 100.10, 99.46 | 100.01, 100.18, 100.59, 100.06, 98.40 | 2.08 | +1.08 (+1.1%) | overlap | yes |
| host | f64 | 8 | chr2 | PlaneWave | PlaneWave | 104.63, 102.44, 103.71, 103.88, 101.64 | 102.51, 102.73, 102.88, 99.85, 102.33 | 2.99 | -1.20 (-1.2%) | overlap | yes |

#### Kinds timed (`sync`: medians over the runs of the kind table's means)

| backend | precision | p | part | load f4a2c71 | load branch | output f4a2c71 | output branch | other f4a2c71 | other branch | evaluation f4a2c71 | evaluation branch |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| cuda | f32 | 3 | chr2 | 0.36 | 0.25 | 1.08 | 0.94 | 15.47 | 15.91 | 21.11 | 21.14 |
| cuda | f32 | 3 | dense | 0.35 | 0.25 | 1.13 | 0.98 | 15.97 | 15.65 | 21.64 | 20.91 |
| cuda | f32 | 6 | chr2 | 0.35 | 0.26 | 1.13 | 0.97 | 15.64 | 15.16 | 24.73 | 22.21 |
| cuda | f32 | 6 | dense | 0.36 | 0.26 | 1.12 | 1.06 | 15.57 | 15.74 | 24.70 | 24.33 |
| cuda | f32 | 8 | chr2 | 0.37 | 0.26 | 1.14 | 0.99 | 16.32 | 15.20 | 31.60 | 23.57 |
| cuda | f32 | 8 | dense | 0.35 | 0.25 | 1.15 | 0.98 | 15.72 | 16.13 | 30.91 | 30.56 |
| cuda | f64 | 3 | chr2 | 0.57 | 0.48 | 1.52 | 1.43 | 31.42 | 34.51 | 39.77 | 42.49 |
| cuda | f64 | 3 | dense | 0.58 | 0.49 | 1.45 | 1.31 | 32.05 | 30.94 | 40.44 | 38.87 |
| cuda | f64 | 6 | chr2 | 0.57 | 0.48 | 1.52 | 1.35 | 31.49 | 31.67 | 45.38 | 42.00 |
| cuda | f64 | 6 | dense | 0.56 | 0.49 | 1.51 | 1.38 | 31.14 | 31.32 | 45.11 | 44.20 |
| cuda | f64 | 8 | chr2 | 0.57 | 0.49 | 1.55 | 1.44 | 34.53 | 32.87 | 57.33 | 45.83 |
| cuda | f64 | 8 | dense | 0.58 | 0.48 | 1.51 | 1.41 | 32.15 | 32.17 | 55.03 | 54.15 |
| host | f32 | 3 | chr2 | 0.23 | 0.22 | 0.61 | 0.62 | 29.77 | 29.84 | 46.82 | 46.91 |
| host | f32 | 6 | chr2 | 0.22 | 0.22 | 0.62 | 0.60 | 31.37 | 31.46 | 59.16 | 59.04 |
| host | f32 | 8 | chr2 | 0.23 | 0.22 | 0.59 | 0.60 | 28.84 | 29.28 | 63.25 | 62.48 |
| host | f64 | 3 | chr2 | 0.25 | 0.25 | 0.65 | 0.64 | 44.14 | 44.17 | 80.51 | 80.61 |
| host | f64 | 6 | chr2 | 0.26 | 0.25 | 0.66 | 0.63 | 45.59 | 45.86 | 99.62 | 99.74 |
| host | f64 | 8 | chr2 | 0.26 | 0.27 | 0.62 | 0.63 | 40.99 | 41.34 | 104.14 | 102.65 |

### Kathleen (40 Cascade Lake cores, AVX-512; job 693610, node-c11a-037)

The reading: every row overlaps the anchor's range with equal errors in normal builds but f64 p = 8 (2.1 % faster today,
apart), and in the aligned set but f32 p = 8 (1.6 % faster today, apart); no row slower. "Other" 34–36 ms (f32) and
52–53 ms (f64) on both sides.

`--backend host`, normal builds:

#### Untimed (the summary's median of 10 evaluations)

| backend | precision | p | part | strategy f4a2c71 | strategy branch | f4a2c71 (ms) | branch (ms) | spread f4a2c71 (ms) | Δ median | ranges | errors equal |
| --- | --- | ---: | --- | --- | --- | --- | --- | ---: | ---: | --- | --- |
| host | f32 | 3 | chr2 | Batched | Batched | 77.96, 76.19, 78.88, 75.99, 77.64 | 77.50, 79.01, 75.56, 75.23, 77.46 | 2.89 | -0.18 (-0.2%) | overlap | yes |
| host | f32 | 6 | chr2 | Batched | Batched | 116.11, 113.23, 114.28, 116.53, 111.16 | 111.55, 116.35, 114.97, 113.79, 111.92 | 5.38 | -0.49 (-0.4%) | overlap | yes |
| host | f32 | 8 | chr2 | PlaneWave | PlaneWave | 153.74, 153.05, 150.29, 155.36, 152.95 | 152.91, 150.11, 151.09, 149.80, 150.59 | 5.07 | -2.46 (-1.6%) | overlap | yes |
| host | f64 | 3 | chr2 | Batched | Batched | 112.68, 113.63, 113.11, 115.36, 115.65 | 113.80, 111.44, 114.67, 114.09, 108.11 | 2.97 | +0.17 (+0.1%) | overlap | yes |
| host | f64 | 6 | chr2 | Batched | Batched | 152.17, 152.66, 158.89, 162.19, 157.27 | 158.27, 152.97, 158.16, 155.25, 158.99 | 10.02 | +0.89 (+0.6%) | overlap | yes |
| host | f64 | 8 | chr2 | PlaneWave | PlaneWave | 204.22, 211.02, 205.81, 210.81, 206.67 | 203.70, 201.32, 203.15, 199.66, 202.25 | 6.80 | -4.42 (-2.1%) | apart, branch faster | yes |

#### Kinds timed (`sync`: medians over the runs of the kind table's means)

| backend | precision | p | part | load f4a2c71 | load branch | output f4a2c71 | output branch | other f4a2c71 | other branch | evaluation f4a2c71 | evaluation branch |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| host | f32 | 3 | chr2 | 0.65 | 0.64 | 1.19 | 1.21 | 33.73 | 35.18 | 77.09 | 77.42 |
| host | f32 | 6 | chr2 | 0.65 | 0.66 | 1.21 | 1.21 | 34.37 | 36.22 | 114.55 | 114.01 |
| host | f32 | 8 | chr2 | 0.64 | 0.66 | 1.22 | 1.24 | 34.30 | 34.72 | 154.32 | 151.04 |
| host | f64 | 3 | chr2 | 0.81 | 0.81 | 1.38 | 1.59 | 53.16 | 51.63 | 113.15 | 112.61 |
| host | f64 | 6 | chr2 | 0.80 | 0.80 | 1.33 | 1.43 | 51.49 | 52.21 | 159.59 | 159.36 |
| host | f64 | 8 | chr2 | 0.80 | 0.81 | 1.38 | 1.56 | 52.59 | 51.85 | 208.20 | 204.78 |

Both sides aligned (`-C llvm-args=-align-loops=64`; B33):

#### Untimed (the summary's median of 10 evaluations)

| backend | precision | p | part | strategy f4a2c71 | strategy branch | f4a2c71 (ms) | branch (ms) | spread f4a2c71 (ms) | Δ median | ranges | errors equal |
| --- | --- | ---: | --- | --- | --- | --- | --- | ---: | ---: | --- | --- |
| host | f32 | 3 | chr2 | Batched | Batched | 75.57, 74.30, 78.42, 79.17, 79.21 | 76.08, 77.85, 76.04, 78.44, 78.05 | 4.92 | -0.57 (-0.7%) | overlap | yes |
| host | f32 | 6 | chr2 | Batched | Batched | 112.07, 114.16, 113.46, 116.07, 111.31 | 114.60, 114.92, 115.76, 111.03, 109.35 | 4.76 | +1.14 (+1.0%) | overlap | yes |
| host | f32 | 8 | chr2 | PlaneWave | PlaneWave | 153.34, 153.98, 156.23, 154.71, 155.70 | 147.82, 148.73, 152.54, 152.23, 153.22 | 2.89 | -2.49 (-1.6%) | apart, branch faster | yes |
| host | f64 | 3 | chr2 | Batched | Batched | 112.83, 112.87, 116.78, 109.99, 111.33 | 105.57, 112.45, 115.33, 114.82, 115.95 | 6.79 | +1.99 (+1.8%) | overlap | yes |
| host | f64 | 6 | chr2 | Batched | Batched | 151.99, 155.23, 164.24, 152.52, 162.74 | 156.57, 158.48, 153.53, 161.69, 153.81 | 12.25 | +1.34 (+0.9%) | overlap | yes |
| host | f64 | 8 | chr2 | PlaneWave | PlaneWave | 216.47, 206.96, 218.20, 207.12, 206.19 | 205.10, 197.85, 209.03, 206.93, 204.84 | 12.01 | -2.01 (-1.0%) | overlap | yes |

#### Kinds timed (`sync`: medians over the runs of the kind table's means)

| backend | precision | p | part | load f4a2c71 | load branch | output f4a2c71 | output branch | other f4a2c71 | other branch | evaluation f4a2c71 | evaluation branch |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| host | f32 | 3 | chr2 | 0.65 | 0.64 | 1.21 | 1.23 | 33.94 | 33.04 | 77.23 | 76.39 |
| host | f32 | 6 | chr2 | 0.63 | 0.64 | 1.21 | 1.22 | 34.23 | 33.70 | 113.86 | 113.27 |
| host | f32 | 8 | chr2 | 0.64 | 0.66 | 1.16 | 1.26 | 34.85 | 34.83 | 154.60 | 151.81 |
| host | f64 | 3 | chr2 | 0.79 | 0.77 | 1.43 | 1.58 | 52.28 | 53.38 | 111.64 | 114.56 |
| host | f64 | 6 | chr2 | 0.79 | 0.80 | 1.40 | 1.39 | 53.50 | 53.84 | 158.08 | 159.51 |
| host | f64 | 8 | chr2 | 0.81 | 0.81 | 1.38 | 1.59 | 53.41 | 52.09 | 206.27 | 205.60 |

## 4. B42: CUDA f64 p = 8's "other"

`device-path.md` §18 (Phase 4S T9, #72) gives CUDA f64 p = 8 at N = 10⁶ as 25.79 ms (mean), "other" 0.03 ms; every
Helmholtz-era D9 read about twice that. The records (a subagent's search, checked in the code): no CUDA row at N = 10⁶ from
Phase 4S T11 (#74, 23.21 ms) to Phase 5S T1s (#99, f64 p = 6 already 45.75 ms); Phase 6 T5 split the evaluation (forward
14.0, backward 28.6 ms) and Phase 6 T7 saw "other" at 31–34 ms "in the Phase 4S build of this binary too", left to T11, which
ran no CUDA. The suspect was Phase 5 T6 (#83, 8a225ef0), which made `evaluate` forward the charges into leaf order and move
the output back through `Redistribution` (`to_vec`, pack, the routes' exchange, unpack; no one-rank shortcut then or now),
counted by the bench as "other"; the bench's settings did not change in the window.

The check: `PARTS=point` (CUDA, f64, p = 8, `--strategy dense`) at #83's parent 04850724 (A) and at #83 (B), five runs a
side, A B B A A B B A A B, GATE=1, no run contended (2026-12-18 01:07–01:12 GMT, locust's H100):

#### Untimed (the summary's median of 10 evaluations)

| backend | precision | p | part | strategy 04850724 | strategy 8a225ef0 | 04850724 (ms) | 8a225ef0 (ms) | spread 04850724 (ms) | Δ median | ranges | errors equal |
| --- | --- | ---: | --- | --- | --- | --- | --- | ---: | ---: | --- | --- |
| cuda | f64 | 8 | point | Dense | Dense | 22.82, 22.89, 22.84, 22.80, 22.81 | 58.73, 54.95, 55.19, 58.31, 58.85 | 0.08 | +35.49 (+155.5%) | apart, 8a225ef0 slower | yes |

#### Kinds timed (`sync`: medians over the runs of the kind table's means)

| backend | precision | p | part | load 04850724 | load 8a225ef0 | output 04850724 | output 8a225ef0 | other 04850724 | other 8a225ef0 | evaluation 04850724 | evaluation 8a225ef0 |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| cuda | f64 | 8 | point | 0.78 | 0.59 | 1.96 | 1.50 | 0.03 | 34.67 | 23.98 | 58.07 |

The step is #83's: the parent reads 22.8 ms (within 12 % of §18's 25.79 ms; Phase 4S T11 measured 23.21 ms after T9) with
"other" 0.03 ms; #83 reads 55.0–58.9 ms with "other" 34.7 ms, the ranges apart, the errors equal. Today's 53.4–60.4 ms
(Dense; §3) and the anchor's 54.9–58.3 ms carry the same "other" (32 ms). The plan's reading ("explained when a run with the
cause undone reproduces 25.79 ms within 15 %") holds. The host pays the same step (its "other" 29–46 ms on locust, 34–53 ms
on Kathleen): roadmap CHA.22 measures it by part and trims what one rank does not need.

## 5. Reproduction

- CHA.6c: `tools/helmholtz/cha-5d-ab.py <main's examples> <the branch's examples> <out> tools/helmholtz/tasks/group-a-lines.txt`.
- The anchor: `GATE=1 tools/helmholtz/tasks/group-a-anchor.sh <f4a2c71> <branch> <out>` on locust; `tools/helmholtz/tasks/group-a-kathleen.sh`
  in a `singlenode` job on Kathleen; `python3 tools/helmholtz/tasks/group-a-tables.py <out> f4a2c71 branch`.
- The two-commit check: `GATE=1 BACKENDS=cuda PARTS=point tools/helmholtz/tasks/group-a-anchor.sh <04850724> <8a225ef0> <out>`.
