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

Pending: queued behind group D's hold.
