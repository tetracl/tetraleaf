# Helmholtz CHA.7c: one timing wrapper and one operator wrapper

Record: `docs/helmholtz/tasks/CHA.7c.md`. Branch `tbetcke/h-cha-7c`; `main` at 1b8a7aac. Review 2026-12-03, L11.

## 1. What changed

- `tetraleaf-exec/src/kinds.rs` (new, crate-private): `Timed<O>`, the one per-(level, kind) timer of every level
  call of both FMMs, over any operator implementing the crate-private `TimedCalls` (where a kind runs, how a call's
  timer starts and stops, which calls do no work). `KindRecorder`, `EventClock`, `CallClock`, `LevelCall` moved
  there from `fmm.rs` verbatim, and the one `delegate!` made generic. `operator_enum!` implements `FmmOperator` for
  an enum of operators: Laplace's `Engine` (host, device) and the Helmholtz FMM's `Calls` (level calls, pair
  bodies).
- Laplace: `ExecOperator<T>` is `Timed<Engine<T>>`; the device's windows and syncs are `Engine`'s `TimedCalls`.
- Helmholtz: the evaluator's operator is `Timed<Calls<T>>`, the host clock always on;
  `HelmholtzFmm::kind_timings()` returns Laplace's `KindTimings` of the last evaluation (eight kinds, per level, the
  calls counted). A call that does no work (a pruned level, an M2L left out; `HelmholtzOperator::skips`) is
  neither timed nor counted, as before. `HelmholtzOperator::{kind_times, m2l_times, p2p_times}` and `TIMED_KINDS`
  are removed (the user, 2026-12-10: "Remove (Recommended)"); the passes' `plane_wave_times` and `diagonal_times`
  stay in the operator.
- `pipeline::agree` is generic over the error (`OtherRank`), the Helmholtz copy removed.
- The harness (`helmholtz_accuracy`): `m2l_seconds`, `p2p_seconds` and `kind_seconds` read from `kind_timings`,
  their order and meaning unchanged (the last evaluation, the slowest rank, per level; the six kinds P2M, M2M, L2L,
  L2P, P2L, M2P).

## 2. Bits

- Laplace: `tests/mpi_exec.rs` at 2, 4 (the MPI list) and 8 ranks, every case through `evaluate_threaded`;
  `invariance`; the shadow host-data check; the kind-timing tests; the device path on the CPU runtime and on CUDA
  (§5). D9's error columns equal in every run on both machines (§3).
- Helmholtz, `helmholtz_accuracy`'s checksums, `main`'s binary against the branch's
  (`tools/helmholtz/tasks/cha-7a2-runs.sh` stages `real rules after yukawa complex trees`, compared by
  `cha-7a2-compare.py`: every table cell but the times and memory):
  - the M6 (NEON), 2 ranks, threads 1 and 2: 8 of 8 outputs equal, 2,440 rows, 38,480 cells, 102 checksums;
    the V rule after the plan replanned in 24 cells, Yukawa's `Chosen` second plan in 216 M2L cells. Raw outputs
    `~/projects/fmm-archive/m6/cha-7c/checksums/`.
  - the M6's branch binary was built at c466c2f5; 6550a4e2 after it changed `skips` under `pair_calls` (which the
    harness never sets) and comments.
  - Kathleen (AVX-512; job 690419, node-c11b-048, 13 min, both binaries built in the job, the branch at 6550a4e2),
    40 × 1 and 1 × 40: 16 of 16 outputs equal, 2,440 rows, 38,480 cells; replanned after the plan in 22 cells,
    `Chosen`'s second plan in 216 M2L cells. One node rather than the plan's 2 × 40: the runs script maps the ranks
    within one node (as CHA.7a2's Kathleen run). Raw outputs `~/projects/fmm-archive/kathleen/runs/cha-7c/`.

## 3. D9

As signed off: five runs per side, A B B A A B B A A B, A `main` (1b8a7aac, a detached worktree with its own target
directory), B the branch; each run `tools/bench/run.sh` (tetraleaf-bench) at N = 10⁶ on the cube, 10 timed
evaluations after 2 warm-ups, host only, every core (`tools/helmholtz/tasks/cha-7c-d9.sh`; tables
`tools/helmholtz/tasks/cha-7c-d9.py`). Per row the spread is max − min of `main`'s five values; the branch fails if its
median is slower than `main`'s by more than the spread, and a failing row may be repeated once, the repeat counting.
The bench times its summary on a build with the kinds untimed (Laplace's default path) and its kind table on a second
build with the kinds timed (`sync`, the path that moved): both are compared. The part `off` (`--kinds off`) repeats the
untimed f64 p = 6 Batched case. The M6 did not run (the user, 2026-12-10: "Skip M6 D9").

### locust (72 threads)

2026-12-10 22:47–23:09, idle (load 0.1; another user's idle vLLM process held GPU memory, 0 % utilisation). B at
c466c2f5; the code since differs in Helmholtz generic code and comments only (§6).

Untimed (the summary's median of 10 evaluations, ms):

| precision | p | strategy (part) | main | branch | spread | Δ median | within noise | errors equal |
| --- | ---: | --- | --- | --- | ---: | ---: | --- | --- |
| f32 | 3 | Batched (auto) | 46.36, 45.79, 44.90, 45.41, 45.92 | 45.97, 45.00, 45.93, 45.27, 46.08 | 1.45 | +0.14 (+0.3%) | yes | yes |
| f32 | 6 | Batched (auto) | 59.94, 59.02, 58.40, 58.86, 59.26 | 58.74, 59.15, 58.20, 58.87, 58.98 | 1.54 | -0.15 (-0.3%) | yes | yes |
| f32 | 6 | Classes (classes) | 93.54, 94.01, 93.68, 93.62, 93.39 | 93.59, 93.98, 94.30, 93.90, 94.44 | 0.62 | +0.36 (+0.4%) | yes | yes |
| f32 | 6 | Dense (dense) | 77.68, 76.97, 77.27, 76.89, 77.74 | 77.25, 77.47, 78.27, 78.27, 77.88 | 0.86 | +0.61 (+0.8%) | yes | yes |
| f32 | 6 | Rotation (rotation) | 91.55, 90.52, 90.71, 90.97, 91.63 | 92.00, 92.13, 93.98, 92.23, 93.75 | 1.11 | +1.25 (+1.4%) | **no** | yes |
| f32 | 8 | PlaneWave (auto) | 63.29, 63.58, 62.38, 63.33, 63.72 | 62.10, 62.82, 66.21, 64.28, 62.77 | 1.34 | -0.52 (-0.8%) | yes | yes |
| f64 | 3 | Batched (auto) | 80.67, 80.09, 77.30, 79.35, 80.33 | 78.61, 76.93, 80.45, 78.19, 79.53 | 3.37 | -1.48 (-1.9%) | yes | yes |
| f64 | 6 | Batched (auto) | 99.42, 97.91, 99.61, 99.28, 99.17 | 99.36, 98.10, 98.77, 101.38, 101.45 | 1.70 | +0.07 (+0.1%) | yes | yes |
| f64 | 6 | Batched (off) | 98.99, 96.61, 98.47, 96.76, 97.02 | 95.75, 96.42, 97.25, 98.88, 97.31 | 2.38 | +0.23 (+0.2%) | yes | yes |
| f64 | 6 | Classes (classes) | 143.40, 146.16, 143.82, 146.72, 145.79 | 145.69, 148.08, 148.27, 146.08, 144.50 | 3.33 | +0.29 (+0.2%) | yes | yes |
| f64 | 6 | Dense (dense) | 137.75, 137.66, 137.74, 138.22, 138.92 | 138.83, 137.79, 138.09, 138.07, 138.90 | 1.26 | +0.34 (+0.2%) | yes | yes |
| f64 | 6 | Rotation (rotation) | 123.62, 125.94, 122.35, 126.53, 127.87 | 124.11, 127.03, 123.82, 125.90, 124.64 | 5.53 | -1.30 (-1.0%) | yes | yes |
| f64 | 8 | PlaneWave (auto) | 102.30, 100.31, 99.24, 101.92, 98.43 | 102.15, 99.87, 103.81, 99.75, 101.30 | 3.87 | +0.99 (+1.0%) | yes | yes |

Kinds timed (`sync`: the kind table's mean evaluation, ms):

| precision | p | part | main | branch | spread | Δ median | within noise |
| --- | ---: | --- | --- | --- | ---: | ---: | --- |
| f32 | 3 | auto | 46.70, 46.31, 46.57, 45.84, 46.22 | 46.38, 46.50, 45.95, 46.50, 48.98 | 0.86 | +0.19 (+0.4%) | yes |
| f32 | 6 | auto | 58.47, 58.23, 58.53, 59.24, 59.17 | 58.08, 58.66, 59.13, 58.84, 59.31 | 1.01 | +0.32 (+0.5%) | yes |
| f32 | 6 | classes | 93.51, 94.17, 92.81, 93.48, 92.86 | 94.09, 92.89, 93.67, 93.94, 94.55 | 1.36 | +0.46 (+0.5%) | yes |
| f32 | 6 | dense | 77.07, 78.09, 77.16, 77.37, 78.29 | 78.30, 77.62, 78.17, 77.81, 79.00 | 1.22 | +0.79 (+1.0%) | yes |
| f32 | 6 | rotation | 91.20, 90.96, 91.37, 90.71, 91.88 | 93.04, 91.76, 92.37, 93.08, 93.68 | 1.17 | +1.84 (+2.0%) | **no** |
| f32 | 8 | auto | 64.03, 63.56, 62.28, 61.61, 62.51 | 61.73, 63.55, 64.19, 62.32, 63.04 | 2.42 | +0.53 (+0.9%) | yes |
| f64 | 3 | auto | 80.78, 80.48, 80.68, 79.61, 81.58 | 80.57, 78.51, 81.55, 82.23, 81.23 | 1.97 | +0.55 (+0.7%) | yes |
| f64 | 6 | auto | 98.97, 97.97, 100.21, 99.77, 99.85 | 98.20, 98.15, 100.51, 101.41, 99.49 | 2.24 | -0.28 (-0.3%) | yes |
| f64 | 6 | classes | 146.34, 147.64, 143.64, 147.60, 145.57 | 143.76, 146.20, 146.48, 146.02, 145.06 | 4.00 | -0.33 (-0.2%) | yes |
| f64 | 6 | dense | 139.18, 138.01, 137.74, 138.00, 137.56 | 137.37, 139.39, 137.55, 137.40, 138.44 | 1.62 | -0.45 (-0.3%) | yes |
| f64 | 6 | rotation | 123.76, 126.05, 125.46, 127.66, 125.38 | 126.74, 126.84, 125.42, 124.23, 126.97 | 3.90 | +1.28 (+1.0%) | yes |
| f64 | 8 | auto | 99.02, 102.70, 99.17, 102.40, 99.62 | 103.19, 103.32, 103.45, 99.14, 98.14 | 3.68 | +3.56 (+3.6%) | yes |

The repeat of f32 p = 6 Rotation (23:09–23:12, B at 2756da5b; `PARTS=rotation PRECISION=f32`) failed again:

| table | main | branch | spread | Δ median | within noise | errors equal |
| --- | --- | --- | ---: | ---: | --- | --- |
| untimed | 91.12, 91.75, 91.12, 92.32, 91.33 | 93.04, 92.69, 92.69, 92.42, 91.65 | 1.20 | +1.37 (+1.5%) | **no** | yes |
| kinds timed | 91.02, 91.77, 91.00, 92.33, 91.54 | 93.00, 93.03, 91.99, 92.90, 91.46 | 1.34 | +1.36 (+1.5%) | **no** | – |

The difference is the M2L kind alone (the kind tables' medians, both launches): M2L 47.13 against 48.49 ms (repeat)
and 47.34 against 48.77 ms (first), `main`'s spread 0.19 ms; P2M, M2M, L2L, L2P, P2P, load and output within ±0.13 ms.
The M2L level call's code (`LaplaceOperator::m2l`, the Rotation driver) is unchanged, and the wrapper adds a fixed
cost per call (a handful of M2L calls an evaluation). The same row with both sides built with
`RUSTFLAGS="-C llvm-args=-align-loops=64"` (fresh target directories, 23:12–23:16):

| table | main | branch | spread | Δ median | within noise | errors equal |
| --- | --- | --- | ---: | ---: | --- | --- |
| untimed | 92.23, 92.95, 93.13, 92.67, 92.77 | 92.64, 92.63, 92.35, 93.09, 92.84 | 0.90 | -0.13 (-0.1%) | yes | yes |
| kinds timed | 91.65, 94.97, 92.47, 93.02, 93.34 | 92.38, 92.21, 91.96, 93.11, 94.09 | 3.33 | -0.64 (-0.7%) | yes | – |

Equal with the loops aligned: code placement of the Rotation M2L kernel in the bench's binary, not work, as CH2.0
found for Kathleen's f64 p = 6 Dense and Classes (accepted then as placement). These rows accepted as placement too
(the user, 2026-12-11: "decision as recommended").

Raw outputs `~/projects/fmm-archive/locust/logs/cha-7c/` (`cha-7c-d9`, `cha-7c-d9-repeat`, `align`).

### Kathleen (40 threads)

Job 690417 (node-c11b-018, `singlenode`, exclusive, 22:51–23:33, one rank × 40 threads, P2P AVX-512;
`tools/kathleen/submit.sh --time=03:00:00 --exclude=node-c11b-004,node-c11b-013 -- run.sbatch 'bash
<root>/src/tbetcke_h-cha-7c/tools/helmholtz/tasks/cha-7c-d9.sh <root>/src/detached-1b8a7aac <root>/src/tbetcke_h-cha-7c
<root>/runs/cha-7c-d9'`). B at c466c2f5 until run 6, which rebuilt at 6550a4e2 (§6).

Untimed (the summary's median of 10 evaluations)

| precision | p | strategy (part) | main (ms) | branch (ms) | spread (ms) | Δ median | within noise | errors equal |
| --- | ---: | --- | --- | --- | ---: | ---: | --- | --- |
| f32 | 3 | Batched (auto) | 75.24, 73.99, 73.03, 74.46, 74.77 | 70.73, 74.95, 75.49, 72.49, 72.15 | 2.21 | -1.97 (-2.7%) | yes | yes |
| f32 | 6 | Batched (auto) | 107.00, 110.04, 108.22, 105.36, 103.89 | 103.84, 105.24, 104.36, 104.90, 109.55 | 6.14 | -2.10 (-2.0%) | yes | yes |
| f32 | 6 | Classes (classes) | 286.45, 284.89, 279.27, 286.16, 283.46 | 282.55, 281.17, 285.32, 284.93, 280.12 | 7.18 | -2.34 (-0.8%) | yes | yes |
| f32 | 6 | Dense (dense) | 179.93, 181.45, 178.91, 180.51, 177.23 | 179.62, 178.81, 178.48, 182.44, 179.17 | 4.22 | -0.76 (-0.4%) | yes | yes |
| f32 | 6 | Rotation (rotation) | 325.21, 318.05, 318.60, 321.09, 319.90 | 303.00, 302.86, 302.99, 303.69, 305.62 | 7.16 | -16.90 (-5.3%) | faster beyond | yes |
| f32 | 8 | PlaneWave (auto) | 146.43, 144.43, 141.91, 142.34, 143.47 | 145.79, 146.47, 144.29, 145.69, 144.54 | 4.52 | +2.22 (+1.5%) | yes | yes |
| f64 | 3 | Batched (auto) | 111.93, 111.32, 114.14, 107.88, 114.74 | 110.70, 112.60, 108.20, 111.57, 105.10 | 6.86 | -1.22 (-1.1%) | yes | yes |
| f64 | 6 | Batched (auto) | 150.90, 149.68, 152.74, 144.34, 144.04 | 148.61, 149.79, 150.47, 146.78, 149.87 | 8.70 | +0.11 (+0.1%) | yes | yes |
| f64 | 6 | Batched (off) | 148.34, 150.06, 147.52, 147.19, 148.62 | 149.43, 145.88, 145.26, 149.65, 148.15 | 2.87 | -0.19 (-0.1%) | yes | yes |
| f64 | 6 | Classes (classes) | 388.19, 389.23, 392.74, 399.97, 393.89 | 394.13, 393.95, 388.77, 392.73, 386.74 | 11.78 | -0.02 (-0.0%) | yes | yes |
| f64 | 6 | Dense (dense) | 299.13, 302.38, 295.27, 309.49, 303.24 | 305.56, 299.23, 304.31, 309.92, 308.87 | 14.22 | +3.19 (+1.1%) | yes | yes |
| f64 | 6 | Rotation (rotation) | 336.08, 333.04, 344.47, 339.39, 345.75 | 363.03, 355.11, 356.02, 368.20, 356.01 | 12.70 | +16.63 (+4.9%) | **no** | yes |
| f64 | 8 | PlaneWave (auto) | 197.33, 199.44, 190.67, 195.73, 197.68 | 191.11, 200.80, 191.68, 197.52, 198.19 | 8.76 | +0.19 (+0.1%) | yes | yes |

Kinds timed (`sync`: the kind table's mean evaluation)

| precision | p | part | main (ms) | branch (ms) | spread (ms) | Δ median | within noise | errors equal |
| --- | ---: | --- | --- | --- | ---: | ---: | --- | --- |
| f32 | 3 | auto | 74.98, 75.86, 73.81, 72.40, 72.84 | 74.38, 74.26, 74.74, 74.09, 75.18 | 3.46 | +0.57 (+0.8%) | yes | – |
| f32 | 6 | auto | 107.03, 108.78, 104.97, 107.27, 108.33 | 105.22, 105.47, 104.97, 105.69, 104.16 | 3.81 | -2.05 (-1.9%) | yes | – |
| f32 | 6 | classes | 284.62, 289.41, 286.89, 290.26, 286.15 | 283.41, 284.07, 289.28, 282.81, 285.73 | 5.64 | -2.82 (-1.0%) | yes | – |
| f32 | 6 | dense | 181.81, 180.50, 180.70, 181.55, 181.38 | 178.35, 180.79, 183.44, 178.96, 183.43 | 1.31 | -0.59 (-0.3%) | yes | – |
| f32 | 6 | rotation | 324.18, 322.64, 325.61, 323.00, 323.14 | 307.00, 311.82, 310.27, 308.77, 306.81 | 2.97 | -14.36 (-4.4%) | faster beyond | – |
| f32 | 8 | auto | 145.52, 144.35, 145.04, 143.90, 146.09 | 145.45, 145.19, 144.57, 146.34, 143.26 | 2.19 | +0.15 (+0.1%) | yes | – |
| f64 | 3 | auto | 111.21, 111.91, 110.71, 108.19, 105.56 | 106.91, 109.56, 106.60, 106.08, 105.25 | 6.35 | -4.11 (-3.7%) | yes | – |
| f64 | 6 | auto | 148.79, 151.58, 151.25, 154.53, 151.78 | 150.52, 154.93, 155.36, 149.34, 148.38 | 5.74 | -1.06 (-0.7%) | yes | – |
| f64 | 6 | classes | 389.93, 388.35, 391.73, 383.24, 383.96 | 397.04, 390.75, 393.31, 384.99, 390.34 | 8.50 | +2.40 (+0.6%) | yes | – |
| f64 | 6 | dense | 307.01, 306.47, 310.79, 309.47, 310.80 | 307.44, 308.47, 307.94, 308.81, 313.70 | 4.33 | -1.00 (-0.3%) | yes | – |
| f64 | 6 | rotation | 345.78, 336.71, 338.78, 343.33, 335.00 | 356.37, 363.22, 358.01, 357.42, 350.72 | 10.79 | +18.64 (+5.5%) | **no** | – |
| f64 | 8 | auto | 194.31, 196.78, 194.53, 200.00, 201.97 | 199.44, 197.44, 201.63, 203.71, 194.45 | 7.67 | +2.66 (+1.4%) | yes | – |

The two Rotation rows move in opposite directions, and only in the M2L kind (the kind tables' medians, B − A): f32
M2L −16.0 ms of 238.7 (−6.7 %, `main`'s spread 4.8), f64 M2L +22.6 ms of 217.2 (+10.4 %, spread 5.4); P2P, L2P and P2M
within ±0.3 ms.

Job 690422 (node-c11b-018 again, 23:44–23:58): the repeat of f64 p = 6 Rotation (`PARTS=rotation PRECISION=f64`, B at
2756da5b) failed again:

Untimed (the summary's median of 10 evaluations)

| precision | p | strategy (part) | main (ms) | branch (ms) | spread (ms) | Δ median | within noise | errors equal |
| --- | ---: | --- | --- | --- | ---: | ---: | --- | --- |
| f64 | 6 | Rotation (rotation) | 340.10, 334.13, 342.04, 331.26, 334.86 | 358.60, 354.16, 353.13, 350.97, 359.33 | 10.78 | +19.31 (+5.8%) | **no** | yes |

Kinds timed (`sync`: the kind table's mean evaluation)

| precision | p | part | main (ms) | branch (ms) | spread (ms) | Δ median | within noise | errors equal |
| --- | ---: | --- | --- | --- | ---: | ---: | --- | --- |
| f64 | 6 | rotation | 335.16, 339.47, 345.35, 337.23, 346.36 | 363.19, 354.25, 363.49, 361.98, 365.62 | 11.20 | +23.72 (+7.0%) | **no** | – |

then f32 and f64 p = 6 Rotation with both sides built with `RUSTFLAGS="-C llvm-args=-align-loops=64"` (fresh target
directories): equal.

Untimed (the summary's median of 10 evaluations)

| precision | p | strategy (part) | main (ms) | branch (ms) | spread (ms) | Δ median | within noise | errors equal |
| --- | ---: | --- | --- | --- | ---: | ---: | --- | --- |
| f32 | 6 | Rotation (rotation) | 322.55, 326.17, 322.30, 318.90, 323.89 | 321.30, 323.86, 326.52, 324.37, 325.08 | 7.27 | +1.82 (+0.6%) | yes | yes |
| f64 | 6 | Rotation (rotation) | 360.12, 362.20, 364.00, 361.80, 356.99 | 356.62, 358.58, 350.80, 362.87, 360.70 | 7.01 | -3.22 (-0.9%) | yes | yes |

Kinds timed (`sync`: the kind table's mean evaluation)

| precision | p | part | main (ms) | branch (ms) | spread (ms) | Δ median | within noise | errors equal |
| --- | ---: | --- | --- | --- | ---: | ---: | --- | --- |
| f32 | 6 | rotation | 328.81, 324.22, 328.42, 336.84, 331.61 | 327.72, 322.91, 327.44, 321.44, 328.83 | 12.62 | -1.37 (-0.4%) | yes | – |
| f64 | 6 | rotation | 366.32, 366.64, 369.78, 357.27, 362.79 | 363.59, 357.59, 360.44, 359.37, 360.86 | 12.51 | -5.88 (-1.6%) | yes | – |

With the loops aligned `main`'s f64 Rotation takes 357–364 ms, the branch's unaligned time: the unaligned `main` binary
places the f64 kernel well and the branch's the f32 kernel. Code placement, not work, as on locust.

Raw outputs `~/projects/fmm-archive/kathleen/runs/cha-7c/` (`cha-7c-d9`, `cha-7c-d9-repeat`, `cha-7c-align`).

### Summary

Every untimed and every kind-timed row within D9's noise or faster but f32 p = 6 Rotation on locust (+1.4–1.5 %, both
launches) and f64 p = 6 Rotation on Kathleen (+4.9–7.0 %, both launches; f32 there −5.3 %, faster beyond). In each,
only the M2L kind moves, and both sides built with aligned loops agree within noise: code placement of the Rotation
M2L kernel in the bench's binary (CH2.0's finding, accepted then by the user as placement). Errors equal in every run
of every row on both machines. Not run on the M6 (the user).

## 4. The Helmholtz FMM's kind timings in the harness

Every kind's level calls are timed per level by the wrapper and reach the harness's columns as before
(`Row::m2l_seconds`, `p2p_seconds`, `kind_seconds`, read from `HelmholtzFmm::kind_timings`; `check_harness` holds their
lengths and that every level with work has a time). `helmholtz_accuracy --kd 30 --eps 1e-6 --levels` (W1, 7,162 points, the
example's own settings, Rotation; the M6, one rank, the branch's binary), its table "Translations and leaf expansions":

| Workload | N | kD | degrees | M2L | ranks × threads | level | p | boxes | ran | P2M s | M2M s | L2L s | L2P s | M2L s |
| --- | ---: | --- | --- | --- | --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| W1 | 7162 | 30 | ε = 1e-6 | rotation | 1 × 1 | 0 | 0 | 1 | rotation | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| W1 | 7162 | 30 | ε = 1e-6 | rotation | 1 × 1 | 1 | 0 | 8 | rotation | 0.0000 | 0.0002 | 0.0000 | 0.0000 | 0.0000 |
| W1 | 7162 | 30 | ε = 1e-6 | rotation | 1 × 1 | 2 | 17 | 64 | rotation | 0.0000 | 0.0024 | 0.0002 | 0.0001 | 0.0342 |
| W1 | 7162 | 30 | ε = 1e-6 | rotation | 1 × 1 | 3 | 15 | 384 | rotation | 0.0011 | 0.0000 | 0.0027 | 0.0031 | 0.1052 |

and in "Leaves" and "Leaf operators" P2P 0.0114 s, P2L 0.0023 s, M2P 0.0053 s, M2L 0.1395 s.

## 5. Checks

The M6 (macOS, Rust 1.99.0), at the branch's last code commit (6550a4e2; 2756da5b after it changes the D9 scripts):

| Check | Result |
| --- | --- |
| `cargo fmt --all -- --check` | ok |
| `cargo clippy --all-targets -- -D warnings`; `--workspace` | ok; ok |
| `cargo clippy -p tetraleaf-exec --all-targets --features cpu,metal`; `--features rustfft` | ok; ok |
| `cargo clippy -p tetraleaf-validate --all-targets --features rustfft -- -D warnings` | ok |
| `cargo check -p tetraleaf-exec --features cuda`; `-p tetraleaf-validate -p tetraleaf-bench --all-targets --features cpu` | ok; ok |
| `RUSTDOCFLAGS="-D warnings" cargo doc --no-deps` | ok |
| `RUST_MIN_STACK=8388608 cargo test --workspace` (opt-level 1; at ec39d519) | ok |
| `cargo test -p tetraleaf-exec -p tetraleaf-validate` (opt-level 1; at 6550a4e2) | ok, 34 executables |
| `run-mpi-tests.sh` (the MPI list) at 2 and 4 ranks, twice (before and after the self-review's fixes, 6550a4e2) | 34 of 34 passed each |
| `mpi_exec` at 8 ranks, release | ok (51 s) |
| `cargo test -p tetraleaf-exec --features cpu --release` | ok |
| the same `-- --ignored` (the CPU runtime's device gates) | `accuracy`, `adaptive`, `device_fmm`, `device_ranks`, `dipoles`, the `helmholtz` reach test ok; `multi_rank` at one rank stopped by hand after about 15 min (the host gate, run on its own below) |
| `cargo test -p tetraleaf-exec --features metal --release -- --ignored` (outside the sandbox, `multi_rank` skipped) | ok: `metal_device_path`, `device_fmm_gate`, `device_on_several_ranks`, `accuracy`, `adaptive`, `dipoles`, the `helmholtz` reach test, the Metal operator tests (7) |
| `multi_rank` (ignored, release) at 2 ranks, branch and `main` side by side (beside the CPU-runtime tests) | stopped by the 3,600 s limit on both, at the same point: 69 and 68 rows, each `0 of 3200000` values different from one rank, the rows of both alike in every column but the times |
| `multi_rank` at 2, 4, 8 ranks, the branch alone, limit 10,800 s each | ok at each: 70 rows, every one `0 of 3200000` values different from one rank (2,830, 2,125, 2,253 s) |
| `python3 tools/helmholtz/common.py selftest` | ok |

locust (GH200, `tools/gh200/remote.sh`, at 6550a4e2): `cargo clippy -p tetraleaf-exec --all-targets --features
cpu,cuda -- -D warnings` ok; `cargo test -p tetraleaf-exec --features cuda --release` ok; the same `-- --ignored` under
a 3,600 s limit: `accuracy` (412 s), `adaptive`, `device_cuda` (`cuda_device_path`), `device_fmm` (`device_fmm_gate`,
1,282 s), `device_ranks`, `dipoles` and the `helmholtz` reach test ok; the limit stopped the last, the host-only
`multi_rank` at one rank (covered on the M6). Log `~/projects/fmm-archive/locust/logs/cha-7c/cha-7c-cuda.log`; the M6's
logs `~/projects/fmm-archive/m6/cha-7c/tests/`.

The mutation (record, "As built"): `Calls::untimed` returning `false` for level calls fails the pruning check ("a
pruned level's expansions or calls").

## 6. Notes

- The D9 runs' branch side: locust's first launch and Kathleen's first runs at c466c2f5; the commits after it change
  only Helmholtz generic code that the Laplace bench does not instantiate (`HelmholtzOperator::skips`,
  `Calls::untimed`), comments and scripts. Kathleen's job rebuilt the branch's bench when a sync for another job
  reached its tree mid-run.
- Helmholtz timings: the wrapper's clock now also spans the dispatch of `Calls` (tens of nanoseconds a call), and under
  `pair_calls` (a test setting) the calls are timed too. Times are per evaluation where the operator's were since the
  tables were chosen; the harness took the difference over the last evaluation before, the same quantity.
