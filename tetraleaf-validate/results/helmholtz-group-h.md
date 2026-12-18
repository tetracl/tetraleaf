# Helmholtz group H: D9 of the moves (CHA.4, the rest of CHA.8)

Record `docs/helmholtz/tasks/group-h.md`. Laplace's benchmark (`tools/bench/run.sh`, N = 10⁶, the cube with gradients,
2 warm-ups and 10 timed evaluations, every BLAS thread variable at 1) on `main` (A) and the branch (B), five runs a side in
the order A B B A A B B A A B, by `tools/helmholtz/tasks/group-a-anchor.sh` (part `chr2`: CHR.2's D9 command,
`--precision f32,f64 --degree 3,6,8`, each side's defaults); tables by `tools/helmholtz/tasks/group-a-tables.py`. The reading,
set in the plan before the runs (D9 as signed off): a row fails where B's median is slower than A's by more than A's
spread (max − min of A's five run medians); a failing row is repeated once; a move that stays is rerun aligned
(`-C llvm-args=-align-loops=64`, both sides) and named placement where it goes there. "errors equal": the bench's error
columns the same over all ten runs (the outputs' check).

## 1. Kathleen (AVX-512)

Job 693647, one exclusive `singlenode` node (node-c11a-020; c11b-004 and c11b-013 excluded), host only, 1 rank × 40
threads (the bench's default), A = `main` 3e4cce46 (tree `src/detached-3e4cce46`), B = the branch at e4fd279a (the host
build compiles no `device.rs` and no `translate.rs`: gpu only, so the later commits H7 and the test fixes leave it as
measured). 1,703 s for both sets.

**Normal builds (D9's set): every row within A's spread; errors equal on every row. Pass.**

### Untimed (the summary's median of 10 evaluations)

| backend | precision | p | part | strategy main | strategy branch | main (ms) | branch (ms) | spread main (ms) | Δ median | ranges | errors equal |
| --- | --- | ---: | --- | --- | --- | --- | --- | ---: | ---: | --- | --- |
| host | f32 | 3 | chr2 | Batched | Batched | 74.24, 74.77, 74.17, 77.00, 73.93 | 81.09, 76.58, 75.63, 78.62, 74.69 | 3.07 | +2.34 (+3.1%) | overlap | yes |
| host | f32 | 6 | chr2 | Batched | Batched | 108.75, 106.90, 111.40, 109.34, 108.42 | 110.20, 109.72, 110.22, 115.18, 110.47 | 4.49 | +1.47 (+1.4%) | overlap | yes |
| host | f32 | 8 | chr2 | PlaneWave | PlaneWave | 145.90, 145.91, 144.60, 144.85, 148.05 | 147.95, 145.92, 148.30, 147.98, 145.10 | 3.45 | +2.05 (+1.4%) | overlap | yes |
| host | f64 | 3 | chr2 | Batched | Batched | 107.08, 108.62, 121.81, 114.28, 111.65 | 115.07, 111.32, 110.16, 114.04, 104.80 | 14.73 | -0.34 (-0.3%) | overlap | yes |
| host | f64 | 6 | chr2 | Batched | Batched | 155.32, 155.50, 152.59, 154.59, 155.26 | 148.74, 145.85, 152.59, 155.41, 157.42 | 2.90 | -2.67 (-1.7%) | overlap | yes |
| host | f64 | 8 | chr2 | PlaneWave | PlaneWave | 195.74, 200.65, 202.88, 196.63, 197.75 | 195.03, 194.41, 197.81, 198.44, 196.57 | 7.15 | -1.17 (-0.6%) | overlap | yes |

### Kinds timed (`sync`: medians over the runs of the kind table's means)

| backend | precision | p | part | load main | load branch | output main | output branch | other main | other branch | evaluation main | evaluation branch |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| host | f32 | 3 | chr2 | 0.65 | 0.67 | 1.23 | 1.21 | 33.08 | 35.91 | 75.17 | 77.99 |
| host | f32 | 6 | chr2 | 0.65 | 0.63 | 1.20 | 1.20 | 34.58 | 35.39 | 111.04 | 112.03 |
| host | f32 | 8 | chr2 | 0.66 | 0.66 | 1.19 | 1.20 | 34.69 | 35.92 | 146.23 | 148.75 |
| host | f64 | 3 | chr2 | 0.81 | 0.81 | 1.58 | 1.37 | 53.28 | 52.18 | 113.60 | 112.40 |
| host | f64 | 6 | chr2 | 0.79 | 0.79 | 1.43 | 1.48 | 51.12 | 51.58 | 154.22 | 154.46 |
| host | f64 | 8 | chr2 | 0.81 | 0.81 | 1.59 | 1.57 | 52.28 | 50.74 | 198.54 | 198.67 |

**Aligned builds (placement, B33): not D9's set; recorded.** f64 p = 8 reads B 4.37 ms (2.2 %) slower against A's spread
of 3.95 ms, the ranges overlapping (B's runs 198.58–211.35 ms, A's 196.51–200.46); in the normal set the same row reads B
1.17 ms faster. Every other aligned row is within A's spread.

### Untimed (the summary's median of 10 evaluations)

| backend | precision | p | part | strategy main | strategy branch | main (ms) | branch (ms) | spread main (ms) | Δ median | ranges | errors equal |
| --- | --- | ---: | --- | --- | --- | --- | --- | ---: | ---: | --- | --- |
| host | f32 | 3 | chr2 | Batched | Batched | 74.28, 74.72, 73.39, 74.36, 78.45 | 74.53, 77.32, 80.34, 78.63, 79.70 | 5.05 | +4.27 (+5.7%) | overlap | yes |
| host | f32 | 6 | chr2 | Batched | Batched | 109.49, 113.23, 112.37, 110.89, 110.55 | 114.37, 113.95, 111.32, 112.29, 111.09 | 3.75 | +1.40 (+1.3%) | overlap | yes |
| host | f32 | 8 | chr2 | PlaneWave | PlaneWave | 145.52, 147.08, 147.16, 148.99, 148.45 | 148.04, 147.05, 148.24, 148.19, 147.42 | 3.47 | +0.88 (+0.6%) | overlap | yes |
| host | f64 | 3 | chr2 | Batched | Batched | 111.90, 112.54, 111.72, 106.67, 114.14 | 119.42, 111.27, 111.23, 118.72, 110.07 | 7.47 | -0.64 (-0.6%) | overlap | yes |
| host | f64 | 6 | chr2 | Batched | Batched | 153.63, 155.56, 155.47, 156.62, 155.06 | 155.38, 152.53, 150.44, 150.64, 156.11 | 2.99 | -2.94 (-1.9%) | overlap | yes |
| host | f64 | 8 | chr2 | PlaneWave | PlaneWave | 196.51, 200.46, 198.62, 199.63, 198.25 | 205.27, 202.99, 201.72, 211.35, 198.58 | 3.95 | +4.37 (+2.2%) | overlap | yes |

### Kinds timed (`sync`: medians over the runs of the kind table's means)

| backend | precision | p | part | load main | load branch | output main | output branch | other main | other branch | evaluation main | evaluation branch |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| host | f32 | 3 | chr2 | 0.63 | 0.65 | 1.21 | 1.21 | 34.50 | 35.02 | 76.63 | 77.14 |
| host | f32 | 6 | chr2 | 0.65 | 0.65 | 1.22 | 1.19 | 34.27 | 35.72 | 110.88 | 113.28 |
| host | f32 | 8 | chr2 | 0.65 | 0.65 | 1.19 | 1.20 | 34.45 | 35.48 | 147.69 | 150.01 |
| host | f64 | 3 | chr2 | 0.81 | 0.81 | 1.56 | 1.58 | 52.19 | 54.19 | 109.84 | 114.17 |
| host | f64 | 6 | chr2 | 0.80 | 0.80 | 1.39 | 1.52 | 52.22 | 50.87 | 155.91 | 154.34 |
| host | f64 | 8 | chr2 | 0.79 | 0.78 | 1.53 | 1.55 | 53.11 | 52.48 | 200.23 | 201.15 |

## 2. locust (NEON, host and CUDA)

locust (GH200: 72 Grace cores, one H100), 2026-12-18 05:28–05:45 under the slot ledger's hold (group B had released it),
`GATE=1 BACKENDS=host,cuda PARTS=chr2`, both sides built `--features cuda` by rustc 1.99.0 at the chain's start (A at
05:28, B at 05:30). A = `main` 3e4cce46 (tree `/data/ucahtbe/fmm/detached-3e4cce46`), B = the branch at 73e7ac0c (every
member, H7's `device.rs` split included; the later commits change records only). 1 rank, the bench's default threads.
The gate: load 0.16 and the GPU idle at the start; every run passed it at once, the other processes' peak 4–5 % of a core
during each run, none repeated. Raw outputs `~/projects/fmm-archive/locust/group-h/d9/`.

**Every row within A's spread; errors equal on every row. Pass.** The closest rows: CUDA f32 p = 6, B +0.93 ms against
A's spread of 1.00 ms; CUDA f64 p = 3 and 6, B +3.29 and +3.18 ms against 4.39 and 4.24, both sides' runs falling in the
same two clusters (about 40 and 44–47 ms), as in group A's anchor. The kinds-timed build's evaluation agrees within
0.6 ms on the CUDA f32 rows and 1.6 ms on every row.

### Untimed (the summary's median of 10 evaluations)

| backend | precision | p | part | strategy main | strategy branch | main (ms) | branch (ms) | spread main (ms) | Δ median | ranges | errors equal |
| --- | --- | ---: | --- | --- | --- | --- | --- | ---: | ---: | --- | --- |
| cuda | f32 | 3 | chr2 | Dense | Dense | 22.90, 22.44, 23.19, 22.58, 22.41 | 23.35, 23.69, 21.69, 22.40, 22.74 | 0.78 | +0.16 (+0.7%) | overlap | yes |
| cuda | f32 | 6 | chr2 | PlaneWave, merge and shift on the device | PlaneWave, merge and shift on the device | 23.81, 23.59, 24.03, 23.03, 23.09 | 24.07, 25.03, 23.79, 24.68, 24.52 | 1.00 | +0.93 (+4.0%) | overlap | yes |
| cuda | f32 | 8 | chr2 | PlaneWave, merge and shift on the device | PlaneWave, merge and shift on the device | 24.79, 25.02, 24.70, 25.33, 24.89 | 25.03, 26.06, 23.92, 25.65, 25.08 | 0.64 | +0.18 (+0.7%) | overlap | yes |
| cuda | f64 | 3 | chr2 | Dense | Dense | 43.67, 40.39, 44.34, 39.95, 40.19 | 43.67, 39.88, 44.34, 43.77, 41.26 | 4.39 | +3.29 (+8.1%) | overlap | yes |
| cuda | f64 | 6 | chr2 | PlaneWave, merge and shift on the device | PlaneWave, merge and shift on the device | 46.62, 43.26, 46.42, 42.38, 43.10 | 47.15, 43.21, 46.71, 43.49, 46.43 | 4.24 | +3.18 (+7.3%) | overlap | yes |
| cuda | f64 | 8 | chr2 | PlaneWave, merge and shift on the device | PlaneWave, merge and shift on the device | 45.87, 44.99, 45.41, 45.77, 47.02 | 48.59, 45.02, 45.49, 45.33, 49.31 | 2.03 | -0.28 (-0.6%) | overlap | yes |
| host | f32 | 3 | chr2 | Batched | Batched | 45.80, 43.94, 45.50, 44.55, 45.46 | 45.21, 44.68, 44.54, 44.64, 45.67 | 1.86 | -0.78 (-1.7%) | overlap | yes |
| host | f32 | 6 | chr2 | Batched | Batched | 59.47, 59.81, 59.68, 58.80, 60.15 | 59.16, 60.14, 59.66, 59.53, 60.73 | 1.35 | -0.02 (-0.0%) | overlap | yes |
| host | f32 | 8 | chr2 | PlaneWave | PlaneWave | 63.67, 64.06, 64.58, 63.62, 64.38 | 64.30, 62.91, 63.89, 64.62, 63.07 | 0.96 | -0.16 (-0.3%) | overlap | yes |
| host | f64 | 3 | chr2 | Batched | Batched | 79.33, 77.74, 78.08, 77.96, 76.25 | 78.46, 77.00, 79.74, 79.06, 76.44 | 3.08 | +0.51 (+0.6%) | overlap | yes |
| host | f64 | 6 | chr2 | Batched | Batched | 96.99, 100.53, 98.24, 97.39, 97.34 | 98.65, 98.53, 99.41, 99.62, 99.37 | 3.54 | +1.98 (+2.0%) | overlap | yes |
| host | f64 | 8 | chr2 | PlaneWave | PlaneWave | 100.76, 103.02, 99.70, 99.87, 100.15 | 102.69, 101.64, 100.92, 104.58, 99.33 | 3.31 | +1.49 (+1.5%) | overlap | yes |

### Kinds timed (`sync`: medians over the runs of the kind table's means)

| backend | precision | p | part | load main | load branch | output main | output branch | other main | other branch | evaluation main | evaluation branch |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| cuda | f32 | 3 | chr2 | 0.26 | 0.25 | 0.93 | 0.94 | 15.45 | 15.98 | 20.68 | 21.19 |
| cuda | f32 | 6 | chr2 | 0.25 | 0.26 | 0.97 | 0.94 | 15.16 | 15.59 | 22.10 | 22.53 |
| cuda | f32 | 8 | chr2 | 0.26 | 0.26 | 0.96 | 0.99 | 15.36 | 15.23 | 23.85 | 23.59 |
| cuda | f64 | 3 | chr2 | 0.48 | 0.47 | 1.31 | 1.37 | 31.77 | 33.31 | 39.64 | 41.16 |
| cuda | f64 | 6 | chr2 | 0.48 | 0.48 | 1.37 | 1.35 | 31.69 | 30.86 | 42.06 | 41.18 |
| cuda | f64 | 8 | chr2 | 0.47 | 0.48 | 1.35 | 1.37 | 31.75 | 32.19 | 44.40 | 44.79 |
| host | f32 | 3 | chr2 | 0.23 | 0.23 | 0.61 | 0.60 | 29.83 | 29.67 | 46.95 | 46.84 |
| host | f32 | 6 | chr2 | 0.22 | 0.22 | 0.60 | 0.60 | 31.32 | 31.85 | 59.23 | 59.57 |
| host | f32 | 8 | chr2 | 0.23 | 0.23 | 0.60 | 0.59 | 28.83 | 29.06 | 62.28 | 62.50 |
| host | f64 | 3 | chr2 | 0.25 | 0.25 | 0.64 | 0.64 | 42.96 | 41.85 | 79.39 | 78.22 |
| host | f64 | 6 | chr2 | 0.25 | 0.25 | 0.66 | 0.65 | 45.62 | 45.09 | 99.53 | 99.23 |
| host | f64 | 8 | chr2 | 0.27 | 0.26 | 0.64 | 0.63 | 39.12 | 37.59 | 100.75 | 99.23 |
