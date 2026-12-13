# Helmholtz CH8.1d: the local store without the ghosts' locals

Task record `docs/helmholtz/tasks/CH8.1d.md`; CH8.1a's question 2, signed off 2026-12-12 on #333 ("Q1-3 as recommended"):
the local store held a local for every held box, ghosts included, which no level call writes or reads (CH8.1a's report
§4: 206–239 MiB per rank at kD = 1000, 40–50 % of the stores). The plan's sign-off (2026-12-13): questions 1–4 as
recommended (one window per level; `chunk(t)` by box index with the slice's start; the device path's layouts kept;
CHA.7c's D9). Runs by `tools/helmholtz/ch8-1b-runs.sh` (CH8.1b's, unchanged), tables by `tools/helmholtz/ch8-1d-tables.py`
(on `common.py`, `ch8-1a-tables.py`, `ch8-1b-tables.py`); D9 by `tools/helmholtz/cha-7c-d9.sh` and `cha-7c-d9.py`; raw
outputs in `~/projects/fmm-archive/kathleen/ch8-1d/` and `~/projects/fmm-archive/locust/ch8-1d/`. Reproduce (`<R>` an
out-dir, `<B>` `target/release/examples/helmholtz_accuracy`, `<A>` a checkout of `main`):

```sh
tools/helmholtz/ch8-1b-runs.sh <B> <R>/kathleen-2n 80 cap-500 w3cap-500 cap-1000     # 2 nodes, test
tools/helmholtz/ch8-1b-runs.sh <B> <R>/kathleen-4n 160 cap-500 w3cap-500 cap-1000    # 4 nodes, small
tools/helmholtz/ch8-1d-tables.py <R>/kathleen-2n <R>/kathleen-4n --before <CH8.1b's>/kathleen-2n <CH8.1b's>/kathleen-4n
tools/helmholtz/cha-7c-d9.sh <A> . <R>/d9-<machine>; tools/helmholtz/cha-7c-d9.py <R>/d9-<machine>
```

## 1. The change

- **The window.** On each level the boxes whose locals a view writes or reads are the targets of the `v`, `x` and `l2l`
  rows, the parents that the next level's `l2l` rows name, and the boxes of the `l2p` rows: the rank's own boxes and the
  `Global` ancestors of its blocks, the boxes whose range meets its one contiguous range of blocks. `Plan::local_window`
  is the smallest range of box indices that holds them, computed from the rows when the plan is built; on the octree's
  trees it holds no ghost (the tests and every run below count them: 0).
- **`tetraleaf-plan`.** `LevelBuffers::windowed` (the multipoles keep `from_index`, every box), `first`, `boxes`;
  `LevelSlice` and `LevelSliceMut` carry the window's start: `chunk(t)` takes the box index, so every row-driven
  operator is unchanged, and code that walks a level by position reads item k as box `first() + k`. The evaluator
  builds its locals from the windows; views, lists, exchanges and host-data events are unchanged.
- **`tetraleaf-exec`.** The shared host drivers (`Execution::boxes`, `blocks`, `parents`) hand their bodies absolute box
  indices, which covers every host M2L, P2L and L2L of Laplace and Helmholtz; Laplace's plane-wave M2L (the parent
  runs, the split by child), Helmholtz's Rotation by pairs, plane-wave and diagonal M2L take the window's start.
  `Fmm::expansions` keeps its layout (every held box; the host scatters its windows into it, so the device comparison
  is unchanged); the device path keeps its own full-layout stores and mirrors and never reads the host store.
  `LevelMemory::local_boxes`, `window_ghosts`; `HelmholtzFmm::local_window`.
- **`tetraleaf-validate`.** The harness gathers the two fields and appends "locals saved MiB max" ((held − window) ×
  local size) and "window ghosts max" to "Top and stores per level", after the checksum (the existing columns keep their
  order and meaning); `scaling.rs`'s `MemoryModel` ("a slot for every held box") is now an upper bound, named in its doc.

## 2. The runs

Machine: Kathleen, Intel Xeon Gold 6248 (AVX-512), 2 × 20 cores, 192 GB per node, Open MPI 4.1.6 over Omni-Path, one rank
per core (`--map-by ppr:20:socket:PE=1 --bind-to core`), BLAS threads 1: job 691279 (2 nodes, `test`, node-c11a-[078,083]),
691278 (4 nodes, `small`, node-c11a-[054-055,068-069]); the build 691276; the branch at af0aa23c (the harness before the
review moved its two new columns after the checksum; the tables read them by name). CH8.1b's three cases, the same
launches as its capped runs (690851, 690850): W1 at kD = 500 (N = 1,989,437) and 1000 (7,957,748), W3 at 10⁶ points and
kD = 500, ε = 10⁻⁶, the library's defaults (the byte cap's default, 1 GiB per node, included), the work-weighted cut off,
one evaluation, `--levels --top --node-memory 20`. Memory and bits only; the evaluation's seconds are CH8.2's (decision 11).

| out-dir | stage | ranks × threads | nodes | ranks per node | stores MiB rank | stores MiB node | locals saved MiB rank | window ghosts | Pss peak GB | checksum |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| kathleen-2n | cap-1000 | 80 × 1 | 2 | 40 | 278.1 | 8385.1 | 209.6 | 0 | 39.695 | 674f1ef4da0032c2 |
| kathleen-2n | cap-500 | 80 × 1 | 2 | 40 | 76.3 | 2230.4 | 61.2 | 0 | 12.623 | 43c84381e23db8ea |
| kathleen-2n | w3cap-500 | 80 × 1 | 2 | 40 | 75.7 | 2517.1 | 65.4 | 0 | 12.335 | 90a8b29d243bb93b |
| kathleen-4n | cap-1000 | 160 × 1 | 4 | 40 | 254.9 | 6845.2 | 206.4 | 0 | 36.112 | 674f1ef4da0032c2 |
| kathleen-4n | cap-500 | 160 × 1 | 4 | 40 | 71.8 | 1894.0 | 60.4 | 0 | 11.808 | 43c84381e23db8ea |
| kathleen-4n | w3cap-500 | 160 × 1 | 4 | 40 | 63.8 | 2056.6 | 59.7 | 0 | 11.244 | 90a8b29d243bb93b |

"Stores" are the multipoles and locals (MiB of f64 values; per rank the largest rank's, per node the largest node's sum);
"locals saved" is Σ over the levels of the largest rank's (held − window) × local size; "window ghosts" the largest
count of ghosts inside a rank's window on any level.

## 3. Against CH8.1b

| out-dir | case | ranks × threads | stores MiB rank, CH8.1b → CH8.1d | stores MiB node, CH8.1b → CH8.1d | stores removed GiB node | Pss peak GB, CH8.1b → CH8.1d | Pss fall GB | fall / removed |
| --- | --- | --- | --- | --- | ---: | --- | ---: | ---: |
| kathleen-2n | W1 kD = 1000 | 80 × 1 | 476.4 → 278.1 | 14407.9 → 8385.1 | 5.882 | 46.014 → 39.695 | 6.319 | 1.00 |
| kathleen-2n | W1 kD = 500 | 80 × 1 | 134.7 → 76.3 | 3977.7 → 2230.4 | 1.706 | 14.442 → 12.623 | 1.819 | 0.99 |
| kathleen-2n | W3 (N = 1000000) kD = 500 | 80 × 1 | 137.2 → 75.7 | 4477.8 → 2517.1 | 1.915 | 14.390 → 12.335 | 2.055 | 1.00 |
| kathleen-4n | W1 kD = 1000 | 160 × 1 | 452.7 → 254.9 | 12453.1 → 6845.2 | 5.476 | 41.993 → 36.112 | 5.881 | 1.00 |
| kathleen-4n | W1 kD = 500 | 160 × 1 | 130.5 → 71.8 | 3529.9 → 1894.0 | 1.598 | 13.514 → 11.808 | 1.706 | 0.99 |
| kathleen-4n | W3 (N = 1000000) kD = 500 | 160 × 1 | 119.9 → 63.8 | 3821.5 → 2056.6 | 1.724 | 13.084 → 11.244 | 1.840 | 0.99 |

The stores per node fall by 1.6–5.9 GiB and the node's peak Pss (summed Pss, sampled every 20 ms) by 1.7–6.3 GB, 0.99–1.00
of the stores removed: the locals of the ghosts were resident (the reset zeroes the whole store every evaluation), and
the change returns all of it. Per rank the stores fall 42–47 %. Against CH8.1b's runs without the byte cap (`off-1000`,
CH8.1a's top and stores) the node's peak at kD = 1000 falls by 8.5 GB at 2 × 40 (48.19 → 39.70 GB) and 7.7 GB at 4 × 40
(43.84 → 36.11): the byte cap and the windows together.

## 4. The reading (stated in the plan before the runs)

1. W1 kD = 1000: 674f1ef4da0032c2 (one checksum, CH8.1a's).
1. W1 kD = 500: 43c84381e23db8ea (one checksum, CH8.1a's).
1. W3 (N = 1000000) kD = 500: 90a8b29d243bb93b (one checksum, CH8.1a's).
2. No ghost inside a local window on 6 of 6 launches.
3. The node's peak Pss falls by at least half the node's stores removed on 6 of 6 pairs with a sample.

The stores per rank fall by the locals saved within the tables' rounding (the largest rank's of each is not always the
same rank); that the local store holds exactly the window's locals is `check_level_memory` (`helmholtz_fmm`, 1–4 ranks)
and `tetraleaf-validate`'s `check_top`.

## 5. D9 (constraint 1.4)

As CHA.7c (its script unchanged, `tools/helmholtz/cha-7c-d9.sh`; tables `cha-7c-d9.py`): five runs per side in the order
A B B A A B B A A B, A `main` at a1ab3101 (a detached checkout with its own target directory), B the branch (af0aa23c:
`main` merged, the same code as the PR's but for its tests, docs and debug assertions); each run tetraleaf-bench at
N = 10⁶ on the cube, 10 timed evaluations after 2 warm-ups, host only, every core, one rank, so every window is its whole
level and D9 measures what the change adds on Laplace's path (an offset per box and per `chunk`). Per row the spread is
max − min of `main`'s five run medians; a row fails if the branch's median of medians is slower by more than the spread,
and a failing row may be repeated once, both reported. Code placement is told from work as at CH2.0 and CHA.7c: both
sides rebuilt with `RUSTFLAGS="-C llvm-args=-align-loops=64"` into fresh target directories, the failing parts rerun.

### locust (GH200, 72 threads)

The first launch (09:30–09:46) overlapped another lane's runs on every core and was stopped and discarded
(`d9-locust-contaminated` in the archive); the launch below ran 09:47–10:11 on an otherwise idle machine (load sampled
every minute beside the outputs, at most 21, the bench's own).

#### Untimed (the summary's median of 10 evaluations)

| precision | p | strategy (part) | main (ms) | branch (ms) | spread (ms) | Δ median | within noise | errors equal |
| --- | ---: | --- | --- | --- | ---: | ---: | --- | --- |
| f32 | 3 | Batched (auto) | 44.60, 44.86, 46.26, 45.10, 45.44 | 44.98, 44.73, 46.31, 45.70, 45.75 | 1.66 | +0.60 (+1.3%) | yes | yes |
| f32 | 6 | Batched (auto) | 58.68, 59.12, 58.37, 59.56, 59.28 | 58.18, 59.20, 59.32, 59.29, 59.50 | 1.20 | +0.18 (+0.3%) | yes | yes |
| f32 | 6 | Classes (classes) | 92.83, 92.00, 92.63, 92.59, 92.78 | 93.41, 93.63, 94.77, 94.88, 94.36 | 0.83 | +1.73 (+1.9%) | **no** | yes |
| f32 | 6 | Dense (dense) | 76.90, 77.19, 77.28, 77.37, 77.16 | 77.04, 77.59, 77.22, 77.39, 76.87 | 0.47 | +0.03 (+0.0%) | yes | yes |
| f32 | 6 | Rotation (rotation) | 93.27, 93.08, 93.24, 92.92, 92.91 | 92.61, 93.26, 92.70, 92.07, 92.17 | 0.36 | -0.47 (-0.5%) | faster beyond | yes |
| f32 | 8 | PlaneWave (auto) | 62.45, 65.03, 64.47, 62.48, 63.46 | 63.20, 63.86, 63.50, 64.51, 63.70 | 2.58 | +0.23 (+0.4%) | yes | yes |
| f64 | 3 | Batched (auto) | 77.29, 77.53, 77.19, 78.92, 79.27 | 76.59, 80.75, 80.24, 77.08, 76.46 | 2.08 | -0.45 (-0.6%) | yes | yes |
| f64 | 6 | Batched (auto) | 100.04, 96.66, 97.75, 98.77, 99.55 | 99.67, 97.87, 99.16, 100.12, 97.99 | 3.38 | +0.39 (+0.4%) | yes | yes |
| f64 | 6 | Batched (off) | 98.21, 97.75, 98.47, 98.01, 96.82 | 97.19, 96.27, 99.24, 98.84, 99.15 | 1.65 | +0.83 (+0.8%) | yes | yes |
| f64 | 6 | Classes (classes) | 147.08, 143.03, 144.38, 146.16, 145.44 | 144.80, 143.92, 143.50, 145.31, 145.74 | 4.05 | -0.64 (-0.4%) | yes | yes |
| f64 | 6 | Dense (dense) | 138.28, 137.19, 137.88, 138.16, 137.63 | 137.93, 138.04, 137.34, 138.37, 136.89 | 1.09 | +0.05 (+0.0%) | yes | yes |
| f64 | 6 | Rotation (rotation) | 125.27, 124.42, 128.76, 127.50, 124.24 | 128.45, 126.80, 126.79, 124.48, 124.21 | 4.52 | +1.53 (+1.2%) | yes | yes |
| f64 | 8 | PlaneWave (auto) | 103.01, 100.52, 99.53, 102.73, 102.04 | 99.70, 102.16, 102.49, 98.45, 100.03 | 3.48 | -2.01 (-2.0%) | yes | yes |

#### Kinds timed (`sync`: the kind table's mean evaluation)

| precision | p | part | main (ms) | branch (ms) | spread (ms) | Δ median | within noise | errors equal |
| --- | ---: | --- | --- | --- | ---: | ---: | --- | --- |
| f32 | 3 | auto | 45.80, 45.47, 45.68, 46.58, 46.94 | 46.19, 46.66, 46.73, 47.14, 46.06 | 1.47 | +0.87 (+1.9%) | yes | – |
| f32 | 6 | auto | 58.98, 58.61, 59.01, 58.47, 58.89 | 58.58, 59.11, 59.11, 59.37, 59.26 | 0.54 | +0.23 (+0.4%) | yes | – |
| f32 | 6 | classes | 92.26, 91.77, 92.35, 92.34, 92.48 | 93.86, 93.92, 94.48, 94.72, 94.10 | 0.71 | +1.75 (+1.9%) | **no** | – |
| f32 | 6 | dense | 78.02, 77.62, 77.50, 78.21, 77.63 | 77.55, 77.93, 78.08, 77.45, 77.06 | 0.70 | -0.07 (-0.1%) | yes | – |
| f32 | 6 | rotation | 94.24, 93.08, 92.36, 93.08, 93.12 | 94.00, 93.05, 93.26, 92.95, 92.70 | 1.88 | -0.03 (-0.0%) | yes | – |
| f32 | 8 | auto | 61.21, 62.47, 62.91, 60.98, 61.91 | 61.76, 63.34, 62.82, 63.70, 61.03 | 1.93 | +0.91 (+1.5%) | yes | – |
| f64 | 3 | auto | 80.92, 78.76, 79.05, 78.62, 81.45 | 80.81, 78.55, 81.86, 80.22, 80.55 | 2.83 | +1.50 (+1.9%) | yes | – |
| f64 | 6 | auto | 98.21, 97.68, 98.30, 98.22, 99.08 | 98.73, 100.01, 98.95, 99.80, 97.96 | 1.40 | +0.72 (+0.7%) | yes | – |
| f64 | 6 | classes | 146.65, 146.77, 147.99, 147.07, 147.08 | 143.67, 144.27, 146.85, 146.20, 148.41 | 1.34 | -0.87 (-0.6%) | yes | – |
| f64 | 6 | dense | 137.76, 137.22, 137.49, 137.07, 137.91 | 137.75, 138.56, 138.46, 138.19, 138.10 | 0.84 | +0.70 (+0.5%) | yes | – |
| f64 | 6 | rotation | 124.62, 123.57, 125.95, 125.52, 124.43 | 125.44, 127.75, 128.12, 124.78, 127.00 | 2.38 | +2.38 (+1.9%) | yes | – |
| f64 | 8 | auto | 98.74, 102.40, 99.61, 103.87, 100.39 | 100.16, 102.08, 100.15, 98.83, 98.35 | 5.13 | -0.24 (-0.2%) | yes | – |

The one failing row, f32 p = 6 Classes (+1.9 %, spread 0.8), repeated (10:12–10:14, load at most 8): +2.8 % untimed,
+2.5 % kinds timed, again outside the spread. With both sides' loops aligned (10:21–10:27; a first aligned launch at
10:15–10:21 was disturbed by a load of 52–57 from 10:18 to 10:20 that was not this task's, and discarded):

| precision | p | part | main (ms) | branch (ms) | spread (ms) | Δ median | within noise |
| --- | ---: | --- | --- | --- | ---: | ---: | --- |
| f32 | 6 | Classes (untimed) | 93.21, 94.17, 93.88, 94.34, 94.05 | 94.41, 93.66, 94.80, 94.15, 94.90 | 1.14 | +0.37 (+0.4 %) | yes |
| f64 | 6 | Classes (untimed) | 149.82, 145.98, 147.94, 146.40, 148.94 | 147.73, 147.82, 150.07, 149.39, 148.50 | 3.84 | +0.56 (+0.4 %) | yes |
| f32 | 6 | classes (kinds timed) | 94.25, 94.71, 95.00, 94.01, 94.44 | 94.91, 94.31, 95.31, 95.84, 94.54 | 0.99 | +0.47 (+0.5 %) | yes |
| f64 | 6 | classes (kinds timed) | 146.80, 148.64, 148.58, 145.76, 151.69 | 148.93, 148.40, 150.41, 149.74, 149.35 | 5.93 | +0.77 (+0.5 %) | yes |

Aligned, the two sides agree within noise, and the aligned `main` (93.2–94.3 ms) runs at the branch's unaligned time
(92.7–94.9): `main`'s unaligned binary places the Classes M2L well, the branch's does not. Code placement, not work.
Every other row on locust is within noise or faster, with the errors equal in all ten runs.

### Kathleen (AVX-512, 40 threads)

Job 691277 (node-c11a-066, `singlenode`, exclusive, 09:24–10:04; both benches built in the job):

#### Untimed (the summary's median of 10 evaluations)

| precision | p | strategy (part) | main (ms) | branch (ms) | spread (ms) | Δ median | within noise | errors equal |
| --- | ---: | --- | --- | --- | ---: | ---: | --- | --- |
| f32 | 3 | Batched (auto) | 77.61, 75.04, 73.64, 77.33, 78.55 | 74.74, 73.64, 76.52, 75.32, 77.17 | 4.91 | -2.02 (-2.6%) | yes | yes |
| f32 | 6 | Batched (auto) | 109.34, 111.11, 108.94, 108.36, 112.73 | 111.28, 104.73, 107.43, 111.33, 106.40 | 4.37 | -1.91 (-1.7%) | yes | yes |
| f32 | 6 | Classes (classes) | 284.46, 296.43, 294.59, 285.62, 294.43 | 290.47, 289.84, 289.31, 287.82, 289.06 | 11.97 | -5.12 (-1.7%) | yes | yes |
| f32 | 6 | Dense (dense) | 191.96, 192.20, 188.21, 192.22, 189.38 | 188.68, 188.17, 187.73, 189.58, 187.33 | 4.01 | -3.78 (-2.0%) | yes | yes |
| f32 | 6 | Rotation (rotation) | 315.27, 312.00, 310.43, 316.92, 312.47 | 326.36, 322.22, 325.04, 327.20, 326.38 | 6.49 | +13.89 (+4.4%) | **no** | yes |
| f32 | 8 | PlaneWave (auto) | 152.81, 149.08, 148.33, 148.92, 150.71 | 148.73, 147.01, 149.34, 151.75, 147.52 | 4.48 | -0.35 (-0.2%) | yes | yes |
| f64 | 3 | Batched (auto) | 110.16, 109.68, 114.79, 113.88, 106.23 | 112.63, 113.34, 108.76, 111.30, 110.58 | 8.55 | +1.14 (+1.0%) | yes | yes |
| f64 | 6 | Batched (auto) | 153.56, 150.87, 146.49, 150.99, 151.55 | 160.07, 156.43, 157.94, 162.75, 160.95 | 7.07 | +9.08 (+6.0%) | **no** | yes |
| f64 | 6 | Batched (off) | 154.04, 153.88, 157.63, 152.78, 154.92 | 161.30, 160.86, 156.05, 156.19, 157.38 | 4.84 | +3.34 (+2.2%) | yes | yes |
| f64 | 6 | Classes (classes) | 371.11, 366.92, 357.81, 366.06, 365.99 | 401.21, 404.50, 397.51, 391.70, 395.93 | 13.30 | +31.46 (+8.6%) | **no** | yes |
| f64 | 6 | Dense (dense) | 306.28, 309.47, 307.36, 310.72, 302.78 | 311.50, 314.90, 317.78, 313.65, 319.25 | 7.94 | +7.54 (+2.5%) | yes | yes |
| f64 | 6 | Rotation (rotation) | 370.34, 369.32, 373.66, 356.89, 363.93 | 333.78, 333.76, 338.47, 339.91, 337.23 | 16.77 | -32.09 (-8.7%) | faster beyond | yes |
| f64 | 8 | PlaneWave (auto) | 202.15, 202.17, 196.46, 200.91, 200.81 | 200.19, 196.64, 201.36, 201.83, 201.64 | 5.72 | +0.45 (+0.2%) | yes | yes |

#### Kinds timed (`sync`: the kind table's mean evaluation)

| precision | p | part | main (ms) | branch (ms) | spread (ms) | Δ median | within noise | errors equal |
| --- | ---: | --- | --- | --- | ---: | ---: | --- | --- |
| f32 | 3 | auto | 76.98, 78.59, 76.37, 75.91, 78.34 | 78.52, 76.51, 75.85, 77.58, 73.48 | 2.68 | -0.47 (-0.6%) | yes | – |
| f32 | 6 | auto | 110.08, 110.57, 109.78, 111.39, 109.61 | 109.29, 110.89, 107.87, 110.66, 108.94 | 1.77 | -0.80 (-0.7%) | yes | – |
| f32 | 6 | classes | 293.19, 295.02, 292.07, 291.37, 290.85 | 296.88, 294.89, 291.98, 287.83, 296.40 | 4.17 | +2.82 (+1.0%) | yes | – |
| f32 | 6 | dense | 197.00, 192.87, 192.67, 196.47, 190.66 | 187.70, 188.12, 190.37, 188.22, 192.07 | 6.35 | -4.65 (-2.4%) | yes | – |
| f32 | 6 | rotation | 313.88, 319.34, 317.47, 313.65, 319.62 | 325.14, 335.65, 324.37, 327.27, 326.16 | 5.97 | +8.69 (+2.7%) | **no** | – |
| f32 | 8 | auto | 149.72, 151.94, 148.18, 149.83, 149.22 | 148.14, 151.00, 148.29, 148.30, 147.96 | 3.76 | -1.43 (-1.0%) | yes | – |
| f64 | 3 | auto | 106.29, 109.45, 111.03, 110.97, 109.63 | 111.46, 109.24, 109.14, 112.97, 107.57 | 4.75 | -0.39 (-0.4%) | yes | – |
| f64 | 6 | auto | 155.27, 150.26, 154.18, 152.62, 148.68 | 154.88, 157.75, 152.93, 155.53, 155.68 | 6.59 | +2.91 (+1.9%) | yes | – |
| f64 | 6 | classes | 362.55, 363.44, 360.69, 366.59, 378.47 | 392.95, 391.07, 395.26, 400.23, 392.61 | 17.78 | +29.51 (+8.1%) | **no** | – |
| f64 | 6 | dense | 303.22, 310.18, 307.37, 311.19, 306.79 | 321.99, 322.24, 325.30, 322.45, 322.14 | 7.97 | +14.87 (+4.8%) | **no** | – |
| f64 | 6 | rotation | 371.95, 367.01, 369.10, 364.24, 371.00 | 345.71, 347.76, 339.70, 340.73, 342.27 | 7.71 | -26.83 (-7.3%) | faster beyond | – |
| f64 | 8 | auto | 202.57, 199.41, 205.50, 201.61, 199.83 | 196.91, 195.93, 199.49, 200.31, 202.24 | 6.09 | -2.11 (-1.0%) | yes | – |

KATHLEEN_FOLLOWUP

## 6. Checks

Kathleen, on the final tree (44858d24, `main` at a1ab3101 merged), at CI's opt-level 1
(`CARGO_PROFILE_DEV_OPT_LEVEL=1`, `CARGO_PROFILE_DEV_DEBUG=line-tables-only`):
- `check.sbatch root strict`, job 691283 (node-c11a-067): `cargo fmt -- --check`, Clippy (default, `--examples`, and
  `--workspace --all-targets -D warnings`), `cargo test` (every default member at one rank, the Helmholtz executables
  included), `cargo doc`, `cargo test --workspace`: all passed (36 min).
- `mpi.sbatch 1 2 4 8 80` (`RUN_TIMEOUT=1800`), job 691284 (2 nodes, `small`, node-c11a-[072,084]): the whole MPI list
  (`mpi_regressions`, `mpi_exec`, `mpi_threading`, `invariance`, the five Helmholtz executables, `node_window`, the octree
  examples) passed at 1, 2, 4, 8 and 80 ranks, 48 of 50 runs, but `helmholtz_m2l` at 8 and 80 ranks, which fails in
  `check_table_store` ("the defaults" on the sphere: a rank's share of the table parts under the tables per node is
  empty), as on `main` (CH8.1b's job 690908, bb0c5fcc): CHA.18, not this task's.

The M6 (`HWLOC_COMPONENTS=-darwin`): `cargo fmt --all`; Clippy `-D warnings` of `tetraleaf-plan`, `tetraleaf-exec` and
`tetraleaf-validate` with `--all-targets`; `cargo doc -D warnings` of the three; `tetraleaf-plan`'s unit tests and
`mpi_regressions` at 1, 2, 4, 6, 8 ranks (debug; again at 1, 2, 4 after the review); at opt-level 1 `mpi_exec`,
`mpi_threading`, `invariance`, `helmholtz_fmm` at 1, 2, 4 ranks, `helmholtz_m2l`, `helmholtz_near`, `helmholtz_yukawa`,
`helmholtz_node`, `mpi_regressions` at 2 and 4, `tetraleaf-validate`'s `helmholtz_accuracy` at one rank; `device_ranks`
(release, the ignored C5.1 gate) at 2 ranks on the CPU runtime and Metal (Apple M6), outside the sandbox: the host
fallback bit for bit the host, the device within the bounds, `check_expansions` (host and device multipoles and locals
compared in the full layout). All passed. Not run: CUDA (type-checked by CI's `cargo check --features cuda`), the
`rustfft` feature (no φ-step code changed). CI runs on the PR.
