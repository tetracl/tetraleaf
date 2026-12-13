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
