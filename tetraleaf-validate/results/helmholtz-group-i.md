# Helmholtz group I: CHA.9 and CHA.10

Record `docs/helmholtz/tasks/group-i.md`. Documents, scripts, manifests and CI, plus the code the reviews asked for:
tetraleaf-octree's manifest and test-only generator, `Plan::from_key_types` removed, tetraleaf-kernels' shared helpers,
tetraleaf-exec's private precision module, the Helmholtz tidies. No output changes; the Laplace code touched is timed by
D9 below.

## 0. What the group measured

| measure | before | after |
| --- | ---: | ---: |
| exec's public `///` lines with a task ID / with narration (decision 1's heuristic) | 1,314 / 188 | 1,250 / 63 |
| validate's / tables' / simd's / kernels' / plan's / ref's / octree's narration lines | 34 / 6 / 3 / 2 / 4 / 8 / 2 | 4 / 5 / 0 / 0 / 4 / 7 / 0 |
| crate CLAUDE.md files over 40,000 bytes or with a line over 400 characters | exec (59.1 kB), kernels (46.7), plan (44.8; a line of 10,358) | none |
| `tools/helmholtz/` scripts at the top | 227 | 19 living + `README.md`; 208 in `tasks/` |
| `tools/scaling/run.sh` lines | 1,553 | 900 (+ `records.sh` 682: 24 finished sweeps) |
| MPI test executables neither listed nor named one-rank | 19 (unchecked) | 0 (CI checks) |
| `TypeId` chains in tetraleaf-exec | 9 (+ 2 `same_type`, `is_f64`) | 1 (`precision::of`) + the device's, after group B |

The remaining narration lines are private items, tests or a plain "before" (the index before the plan). The paths of the
moved scripts: 1,612 rewritten in 443 files; every Python script imports from `/tmp` under `python3 -I` and every shell
script parses; the 32 sweeps of `tools/scaling/run.sh` print the same commands and exit codes in dry runs before and
after (macOS).

## 1. Kathleen (AVX-512): D9

Laplace's benchmark (`tools/bench/run.sh`, N = 10⁶, the cube with gradients, 2 warm-ups and 10 timed evaluations, every
BLAS thread variable at 1) on `main` (A, 311ebdae, the merge base; tree `src/detached-311ebdae`) and the branch (B,
167bfc60: every Laplace change of the group; the later commits touch tools, records and CI), five runs a side in the
order A B B A A B B A A B, by `tools/helmholtz/tasks/group-a-kathleen.sh` (stages `anchor`, part `chr2`, and
`aligned`, both sides at `-C llvm-args=-align-loops=64`); tables by `tools/helmholtz/tasks/group-a-tables.py`. Job
693675, one exclusive `singlenode` node (node-c11a-023; c11b-004 and c11b-013 excluded), host only, 1 rank × 40 threads,
1,707 s. Raw outputs `~/projects/fmm-archive/kathleen/group-i/d9/`. The reading, set in the plan before the runs (D9 as
signed off): a row fails where B's median is slower than A's by more than A's spread (max − min of A's five run
medians); "errors equal": the bench's error columns the same over all ten runs.

**Normal builds (D9's set): every row within A's spread; errors equal on every row. Pass.** The largest move, f64 p = 8
(PlaneWave), is +5.05 ms against A's spread 5.80, the ranges overlapping. The aligned set (a diagnosis, not D9's set)
gives f64 p = 8 +4.10 ms against A's spread 3.59, the ranges again overlapping, every other row within: group H's aligned
run read the same row +4.37 against 3.95 on a branch that moved no evaluation code. Here too no host evaluation line
changed (the host build compiles none of the kernels' changes; octree's itertools 0.16 is in the tree's build, outside
the timed evaluations; `Plan::from_key_types` had no library caller), so the row's move is read as the node's noise,
recorded, not a failure.

### Normal builds

#### Untimed (the summary's median of 10 evaluations)

| backend | precision | p | part | strategy main | strategy branch | main (ms) | branch (ms) | spread main (ms) | Δ median | ranges | errors equal |
| --- | --- | ---: | --- | --- | --- | --- | --- | ---: | ---: | --- | --- |
| host | f32 | 3 | chr2 | Batched | Batched | 77.30, 77.44, 74.91, 76.14, 76.78 | 77.09, 75.14, 76.88, 77.99, 78.75 | 2.53 | +0.31 (+0.4%) | overlap | yes |
| host | f32 | 6 | chr2 | Batched | Batched | 107.89, 110.92, 110.77, 110.08, 111.59 | 110.00, 112.15, 110.31, 112.00, 109.91 | 3.70 | -0.46 (-0.4%) | overlap | yes |
| host | f32 | 8 | chr2 | PlaneWave | PlaneWave | 148.61, 153.21, 152.12, 150.72, 153.26 | 145.54, 148.11, 147.44, 147.29, 149.81 | 4.65 | -4.67 (-3.1%) | overlap | yes |
| host | f64 | 3 | chr2 | Batched | Batched | 111.35, 111.84, 116.59, 106.60, 107.00 | 116.02, 111.93, 109.25, 108.32, 112.31 | 9.98 | +0.58 (+0.5%) | overlap | yes |
| host | f64 | 6 | chr2 | Batched | Batched | 154.30, 157.85, 154.71, 148.85, 150.32 | 148.97, 165.92, 155.66, 159.84, 155.50 | 8.99 | +1.37 (+0.9%) | overlap | yes |
| host | f64 | 8 | chr2 | PlaneWave | PlaneWave | 197.85, 202.74, 199.08, 196.95, 199.27 | 200.45, 205.40, 208.90, 192.20, 204.13 | 5.80 | +5.05 (+2.5%) | overlap | yes |

#### Kinds timed (`sync`: medians over the runs of the kind table's means)

| backend | precision | p | part | load main | load branch | output main | output branch | other main | other branch | evaluation main | evaluation branch |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| host | f32 | 3 | chr2 | 0.65 | 0.64 | 1.20 | 1.20 | 35.15 | 35.39 | 78.13 | 77.57 |
| host | f32 | 6 | chr2 | 0.65 | 0.66 | 1.23 | 1.16 | 35.37 | 35.03 | 111.14 | 110.50 |
| host | f32 | 8 | chr2 | 0.65 | 0.67 | 1.19 | 1.21 | 35.05 | 35.80 | 150.19 | 150.16 |
| host | f64 | 3 | chr2 | 0.81 | 0.81 | 1.54 | 1.56 | 50.23 | 51.80 | 108.32 | 111.12 |
| host | f64 | 6 | chr2 | 0.82 | 0.80 | 1.54 | 1.58 | 52.23 | 53.08 | 154.78 | 156.44 |
| host | f64 | 8 | chr2 | 0.79 | 0.83 | 1.55 | 1.60 | 50.52 | 52.88 | 199.09 | 203.17 |

### Aligned builds (`-align-loops=64`)

#### Untimed (the summary's median of 10 evaluations)

| backend | precision | p | part | strategy main | strategy branch | main (ms) | branch (ms) | spread main (ms) | Δ median | ranges | errors equal |
| --- | --- | ---: | --- | --- | --- | --- | --- | ---: | ---: | --- | --- |
| host | f32 | 3 | chr2 | Batched | Batched | 79.67, 75.56, 77.42, 75.77, 76.73 | 78.23, 77.17, 78.51, 77.70, 76.09 | 4.11 | +0.97 (+1.3%) | overlap | yes |
| host | f32 | 6 | chr2 | Batched | Batched | 112.44, 111.24, 112.02, 113.99, 111.11 | 113.17, 111.06, 113.08, 110.77, 111.91 | 2.88 | -0.11 (-0.1%) | overlap | yes |
| host | f32 | 8 | chr2 | PlaneWave | PlaneWave | 150.13, 151.16, 152.36, 154.04, 153.25 | 148.85, 150.09, 149.60, 150.22, 151.37 | 3.91 | -2.27 (-1.5%) | overlap | yes |
| host | f64 | 3 | chr2 | Batched | Batched | 107.24, 115.21, 112.95, 115.31, 108.23 | 108.59, 114.31, 111.22, 112.44, 110.07 | 8.06 | -1.73 (-1.5%) | overlap | yes |
| host | f64 | 6 | chr2 | Batched | Batched | 156.53, 158.20, 158.84, 156.50, 155.89 | 155.02, 157.01, 154.77, 148.71, 157.67 | 2.95 | -1.51 (-1.0%) | overlap | yes |
| host | f64 | 8 | chr2 | PlaneWave | PlaneWave | 197.39, 197.93, 198.76, 200.98, 200.57 | 205.41, 200.67, 202.87, 213.72, 202.67 | 3.59 | +4.10 (+2.1%) | overlap | yes |

#### Kinds timed (`sync`: medians over the runs of the kind table's means)

| backend | precision | p | part | load main | load branch | output main | output branch | other main | other branch | evaluation main | evaluation branch |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| host | f32 | 3 | chr2 | 0.65 | 0.64 | 1.18 | 1.18 | 36.26 | 35.71 | 79.11 | 78.46 |
| host | f32 | 6 | chr2 | 0.67 | 0.64 | 1.22 | 1.19 | 36.10 | 35.74 | 113.40 | 112.70 |
| host | f32 | 8 | chr2 | 0.65 | 0.66 | 1.18 | 1.17 | 34.87 | 35.97 | 150.57 | 152.73 |
| host | f64 | 3 | chr2 | 0.81 | 0.81 | 1.61 | 1.55 | 53.16 | 52.81 | 112.33 | 112.36 |
| host | f64 | 6 | chr2 | 0.80 | 0.81 | 1.41 | 1.37 | 52.21 | 53.27 | 155.19 | 156.99 |
| host | f64 | 8 | chr2 | 0.79 | 0.83 | 1.55 | 1.59 | 52.15 | 53.72 | 202.81 | 203.98 |

## 2. locust (NEON, H100): D9

locust (GH200: 72 Grace cores, one H100), 2026-12-18 13:16–13:42 under the slot ledger's hold (group D had released it),
`GATE=1 BACKENDS=host,cuda`, parts `chr2` (each side's defaults) and `dense` (`--strategy dense` on CUDA, the strategy
both sides share), both sides built `--features cuda` by rustc 1.99.0. A = `main` b258393d (tree
`/data/ucahtbe/fmm/detached-b258393d`, after #413, #416, #415), B = the branch at 90146907 (every member and those
merges). 1 rank, the bench's default threads. The gate: load 0.07 and the GPU idle at the start; every run passed it at
once, the other processes' peak 4 % of a core during each run but one (65 %, run 7, under the gate's 300 %), none repeated.
Raw outputs `~/projects/fmm-archive/locust/group-i/d9/`. The reading as for Kathleen (§1).

**Every row within A's spread; errors equal on every row. Pass.** The closest: CUDA f32 p = 8 dense +0.63 ms against
A's spread 0.91; host f64 p = 3 +2.22 against 3.36; host f64 p = 6 +0.97 against 1.50, the one row whose ranges lie
apart (B's fastest run 0.44 ms above A's slowest), within the spread and so a pass by D9's rule, recorded. The host build
changed no evaluation line (the kernels' helpers are CUDA's; the precision module is Helmholtz's and the device's cast at
build), and the CUDA rows, where the kernels' shared `#[cube]` helpers run, move both ways (−6.5 % to +2.0 %).

#### Untimed (the summary's median of 10 evaluations)

| backend | precision | p | part | strategy main | strategy branch | main (ms) | branch (ms) | spread main (ms) | Δ median | ranges | errors equal |
| --- | --- | ---: | --- | --- | --- | --- | --- | ---: | ---: | --- | --- |
| cuda | f32 | 3 | chr2 | Dense | Dense | 23.20, 22.00, 22.08, 22.44, 22.83 | 22.28, 23.58, 22.94, 22.23, 22.20 | 1.20 | -0.16 (-0.7%) | overlap | yes |
| cuda | f32 | 3 | dense | Dense | Dense | 22.18, 22.18, 21.95, 21.99, 22.47 | 22.00, 21.52, 22.05, 21.92, 22.20 | 0.52 | -0.17 (-0.8%) | overlap | yes |
| cuda | f32 | 6 | chr2 | PlaneWave, merge and shift on the device | PlaneWave, merge and shift on the device | 23.79, 23.99, 23.73, 23.92, 24.25 | 23.25, 23.14, 25.05, 22.42, 23.09 | 0.52 | -0.77 (-3.2%) | overlap | yes |
| cuda | f32 | 6 | dense | Dense | Dense | 25.18, 25.32, 24.98, 25.10, 26.51 | 26.16, 24.62, 25.43, 24.89, 26.24 | 1.54 | +0.24 (+1.0%) | overlap | yes |
| cuda | f32 | 8 | chr2 | PlaneWave, merge and shift on the device | PlaneWave, merge and shift on the device | 26.28, 25.00, 24.91, 25.61, 25.55 | 25.20, 25.30, 24.70, 25.28, 25.44 | 1.37 | -0.27 (-1.1%) | overlap | yes |
| cuda | f32 | 8 | dense | Dense | Dense | 31.60, 31.20, 30.69, 31.48, 31.34 | 32.07, 31.00, 31.80, 37.02, 31.96 | 0.91 | +0.63 (+2.0%) | overlap | yes |
| cuda | f64 | 3 | chr2 | Dense | Dense | 42.95, 42.82, 42.79, 39.87, 42.92 | 40.17, 40.70, 40.34, 40.38, 39.97 | 3.08 | -2.48 (-5.8%) | overlap | yes |
| cuda | f64 | 3 | dense | Dense | Dense | 43.72, 39.84, 45.92, 40.23, 43.39 | 44.17, 40.05, 42.10, 40.55, 39.25 | 6.09 | -2.84 (-6.5%) | overlap | yes |
| cuda | f64 | 6 | chr2 | PlaneWave, merge and shift on the device | PlaneWave, merge and shift on the device | 42.25, 45.93, 42.56, 49.88, 45.54 | 47.00, 43.42, 47.06, 43.22, 47.56 | 7.63 | +1.46 (+3.2%) | overlap | yes |
| cuda | f64 | 6 | dense | Dense | Dense | 48.46, 48.28, 45.22, 44.37, 48.82 | 49.11, 46.23, 46.52, 45.64, 45.47 | 4.45 | -2.06 (-4.3%) | overlap | yes |
| cuda | f64 | 8 | chr2 | PlaneWave, merge and shift on the device | PlaneWave, merge and shift on the device | 51.73, 44.85, 48.13, 45.44, 48.62 | 49.06, 44.40, 48.62, 45.04, 46.04 | 6.88 | -2.09 (-4.3%) | overlap | yes |
| cuda | f64 | 8 | dense | Dense | Dense | 57.59, 54.21, 57.50, 55.64, 57.43 | 59.59, 54.40, 59.43, 55.04, 53.52 | 3.39 | -2.38 (-4.2%) | overlap | yes |
| host | f32 | 3 | chr2 | Batched | Batched | 45.31, 44.30, 45.36, 44.80, 44.97 | 44.77, 44.18, 44.49, 45.18, 44.72 | 1.06 | -0.25 (-0.6%) | overlap | yes |
| host | f32 | 6 | chr2 | Batched | Batched | 59.56, 59.31, 60.10, 58.67, 59.55 | 59.24, 59.36, 58.29, 60.23, 59.10 | 1.43 | -0.31 (-0.5%) | overlap | yes |
| host | f32 | 8 | chr2 | PlaneWave | PlaneWave | 62.74, 63.69, 63.62, 63.32, 63.62 | 62.86, 65.04, 63.34, 64.06, 63.35 | 0.95 | -0.27 (-0.4%) | overlap | yes |
| host | f64 | 3 | chr2 | Batched | Batched | 77.11, 79.04, 76.61, 78.97, 75.69 | 78.30, 79.56, 79.14, 80.27, 79.33 | 3.36 | +2.22 (+2.9%) | overlap | yes |
| host | f64 | 6 | chr2 | Batched | Batched | 98.23, 96.89, 97.20, 98.39, 98.17 | 98.83, 100.30, 98.95, 100.48, 99.14 | 1.50 | +0.97 (+1.0%) | apart, branch slower | yes |
| host | f64 | 8 | chr2 | PlaneWave | PlaneWave | 98.46, 102.76, 99.37, 100.46, 101.35 | 103.64, 102.81, 98.44, 100.63, 99.25 | 4.30 | +0.16 (+0.2%) | overlap | yes |

#### Kinds timed (`sync`: medians over the runs of the kind table's means)

| backend | precision | p | part | load main | load branch | output main | output branch | other main | other branch | evaluation main | evaluation branch |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| cuda | f32 | 3 | chr2 | 0.25 | 0.26 | 0.95 | 0.95 | 15.31 | 15.80 | 20.49 | 21.08 |
| cuda | f32 | 3 | dense | 0.26 | 0.26 | 0.97 | 0.94 | 15.34 | 15.49 | 20.61 | 20.67 |
| cuda | f32 | 6 | chr2 | 0.26 | 0.26 | 1.04 | 1.00 | 15.31 | 15.37 | 22.37 | 22.41 |
| cuda | f32 | 6 | dense | 0.26 | 0.26 | 0.95 | 0.99 | 15.63 | 15.55 | 24.27 | 24.13 |
| cuda | f32 | 8 | chr2 | 0.26 | 0.26 | 0.97 | 1.01 | 15.34 | 15.30 | 23.73 | 23.68 |
| cuda | f32 | 8 | dense | 0.25 | 0.26 | 1.04 | 1.06 | 15.90 | 16.45 | 30.21 | 30.88 |
| cuda | f64 | 3 | chr2 | 0.48 | 0.48 | 1.35 | 1.36 | 33.64 | 31.13 | 41.59 | 38.92 |
| cuda | f64 | 3 | dense | 0.48 | 0.48 | 1.40 | 1.37 | 30.69 | 30.94 | 38.62 | 38.82 |
| cuda | f64 | 6 | chr2 | 0.47 | 0.48 | 1.37 | 1.34 | 30.84 | 34.43 | 41.20 | 44.71 |
| cuda | f64 | 6 | dense | 0.48 | 0.47 | 1.34 | 1.37 | 33.59 | 31.26 | 46.52 | 44.14 |
| cuda | f64 | 8 | chr2 | 0.49 | 0.48 | 1.37 | 1.36 | 34.09 | 31.23 | 46.77 | 43.84 |
| cuda | f64 | 8 | dense | 0.50 | 0.50 | 1.41 | 1.36 | 34.83 | 31.05 | 56.99 | 53.05 |
| host | f32 | 3 | chr2 | 0.23 | 0.23 | 0.61 | 0.60 | 29.34 | 28.72 | 46.48 | 45.83 |
| host | f32 | 6 | chr2 | 0.22 | 0.23 | 0.58 | 0.59 | 31.45 | 31.61 | 59.05 | 59.12 |
| host | f32 | 8 | chr2 | 0.23 | 0.23 | 0.61 | 0.60 | 28.93 | 28.93 | 62.38 | 62.38 |
| host | f64 | 3 | chr2 | 0.25 | 0.25 | 0.64 | 0.63 | 40.88 | 44.18 | 77.33 | 80.56 |
| host | f64 | 6 | chr2 | 0.26 | 0.26 | 0.63 | 0.65 | 43.51 | 45.12 | 97.47 | 98.92 |
| host | f64 | 8 | chr2 | 0.27 | 0.27 | 0.66 | 0.65 | 37.77 | 40.32 | 99.24 | 101.33 |
