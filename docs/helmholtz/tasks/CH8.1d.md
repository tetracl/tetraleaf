# CH8.1d The local store without the ghosts' locals

Started 2026-12-13 on `tbetcke/h-ch8-1d`. Roadmap: "CH8.1d The local store without the ghosts' locals. Added at CH8.1a (its
question 2, signed off 2026-12-12 on #333: "Q1-3 as recommended"), on the priority list before CH8.2. … *Done when:*
`tetraleaf-plan`'s evaluator holds locals for the boxes with rows only (no ghost), Laplace's outputs bit for bit and its
benchmarks within D9's spread (constraint 1), the device path's layouts and the host-data events kept; every Helmholtz
output the one-rank FMM's bits at 1–4 ranks (CI) and 2 × 40 on Kathleen; the stores per rank and node measured on
CH8.1a's runs. *Needs:* CH8.1b. *Machines:* Kathleen, locust (D9 on both, none on the M6). *Sign-off:* the plan
(constraint 1, `tetraleaf-plan`)." Proposal: no §10 row (added at CH8.1a); §2 constraints 1 and 2; §6.6 (the stores
per rank, amended at CH8.1a).

## Goal
Each rank's local store holds a local only for the boxes whose locals a level call writes or reads, so the ghosts'
locals (40–50 % of the stores at kD = 1000, CH8.1a §4) are no longer allocated, with every output's bits unchanged.

## Acceptance (the roadmap's *Done when*; no proposal §10 row)
`tetraleaf-plan`'s evaluator holds locals for the boxes with rows only (no ghost), Laplace's outputs bit for bit and its
benchmarks within D9's spread (constraint 1), the device path's layouts and the host-data events kept; every Helmholtz
output the one-rank FMM's bits at 1–4 ranks (CI) and 2 × 40 on Kathleen; the stores per rank and node measured on
CH8.1a's runs.

## Read first
- `tetraleaf-plan/src/store.rs` (`LevelBuffers`, `LevelSlice`, `LevelSliceMut`: box i of level l at
  `offsets()[l] + i · size(l)`, every held box a slot), `index.rs` (boxes in Morton order per level, ghosts among
  them), `lists.rs` ("a box view of level l has exactly one row per box of the level, ghosts included … so row t lines
  up with chunk t"), `operator.rs` (`M2l`, `P2l`, `L2l`, `L2p`: `locals`, `parent_locals`), `evaluator.rs`
  (`Data::new`: `LevelBuffers::from_index` for both stores; `Evaluator::locals`).
- `tetraleaf-octree`: each rank holds a contiguous range of blocks, the weighted cut included (`lib.rs` l. 102,
  `implementation.rs` l. 732).
- The consumers of the locals (a survey of the workspace, 2026-12-13): `tetraleaf-exec/src/driver.rs` (`Execution::boxes`,
  `blocks`, `chunks`, `parents`, `parent_pieces`; `m2l`, `p2l`, `l2l`, `m2l_block`), `operator.rs` (Laplace's plane-wave
  M2L), `operator_plane_wave.rs`, `helmholtz/batched.rs`, `helmholtz/operator_rcr.rs` (`rotation_m2l`),
  `helmholtz/operator_plane_wave.rs` (`plane_wave_m2l`), `helmholtz/operator_diagonal.rs` (`targets_pass`,
  `diagonal_m2l`), `helmholtz/operator.rs` (the block width), `fmm.rs` (`Fmm::expansions`), `helmholtz/fmm.rs`
  (`expansions`, `level_memory`); `device.rs` (its own stores and host mirrors, `index.len(l)` per level; it drops the
  batch's locals on every call).
- CH8.1a's report §4 (the ghosts' locals), CH8.1b's runs script and tables (`tools/helmholtz/ch8-1b-*`), CHA.7c's D9
  (`tools/helmholtz/tasks/cha-7c-d9.sh`, `.py`).

## Changes
**The window (question 1).** On every level the boxes whose locals any view writes or reads are the targets of the
`v`, `x` and `l2l` rows, the parents that level l + 1's `l2l` rows name, and the boxes of the `l2p` rows. These are the
rank's own boxes and the `Global` boxes that are ancestors of its blocks: the boxes whose range meets the rank's
contiguous Morton range, so on each level they are one contiguous run of box indices with no ghost and no other `Global`
box inside. The plan computes, per level, `local_window(level)`: the smallest range of box indices that covers them
(empty on a level with none; on one rank every box of the level). The plan does not rely on the argument above: a
plan test counts the ghosts inside every window (zero on every test tree and rank count), and the harness reports them.

**`tetraleaf-plan`** (its interface changes: sign-off):
- `Plan::local_window(level) -> Range<usize>` (computed with the lists, from the rows).
- `LevelBuffers::windowed(windows: &[Range<usize>], sizes)`; `LevelBuffers::first(level)`, the box index of the
  level's chunk 0 (0 for `new` and `from_index`, so the multipole store is unchanged). `len(level)` is the window's length.
- `LevelSlice` and `LevelSliceMut` carry `first` (`first()`, 0 for the multipoles): `chunk(t)` and `chunk_mut(t)` take
  the box index t and read chunk t − first (question 2: the box numbering kept in every view and call); `len()`,
  `as_slice()`, `chunks()` cover the window, item k being box first + k. `LevelBuffers::chunk(level, i)` likewise.
- The evaluator builds its local store with `windowed(plan.local_window(..))`; `reset` zeroes it as before;
  `Evaluator::locals()`'s contract says so. Every view, list and event is unchanged; ghosts keep their (empty) rows.
- Docs: `store.rs`'s layout, `operator.rs`'s "box t at t · size" for the locals, `lists.rs`'s row/chunk guarantee (row t
  lines up with chunk t − first of the locals).

**`tetraleaf-exec`** (the positional consumers, each given the absolute box index):
- `driver.rs`: `Execution::boxes`, `blocks`, `chunks`, `parents` take the slice's `first` and hand the bodies absolute
  box indices (`first + k`); `m2l_block`'s block base absolute. This one change covers every host M2L (Batched, pair
  paths), P2L and L2L of Laplace and Helmholtz.
- Laplace's plane-wave M2L (`operator.rs`, `operator_plane_wave.rs`): `starts`, `parent_pieces`, the by-child split
  and the slicing by absolute index (the run's start at `first`).
- Helmholtz: `batched.rs` (through `blocks`), `operator_rcr.rs` (`locals[(first − w) · size..]`),
  `operator_plane_wave.rs`, `operator_diagonal.rs` (`t0 = first + j · chunk`), `operator.rs` (the block width from the
  window's length: changes no bit).
- `Fmm::expansions` keeps its public layout (every held box, ghosts zero): the host arm scatters the window into it, so
  `check_expansions` still compares with the device's download (question 3). `HelmholtzFmm::expansions(level)` returns
  the window's locals, with `HelmholtzFmm::local_window(level)`; `LevelMemory` gains `local_boxes` (the window's length)
  and `locals` becomes `local_boxes × local_size`.
- The device path is unchanged: its stores and host mirrors keep the full layout (`index.len(l)`), and it never reads or
  writes the host store (question 3).

**`tetraleaf-validate`**: the harness's memory columns (the stores per level now from the window; the column "ghost
locals MiB" becomes "locals saved MiB", (held − window) × local size; a column for the ghosts inside the windows,
expected 0); `tests/helmholtz_accuracy.rs`'s level-memory check. `src/scaling.rs`'s `MemoryModel` (Laplace, "a slot for
every held box") stays as it is, now an upper bound, named in the report.

**Records and tools**: CH8.1b's `tools/helmholtz/tasks/ch8-1b-runs.sh` unchanged (its stages `cap-500`, `w3cap-500`,
`cap-1000`: CH8.1b's three cases at the default cap, the same launches; no new runs script) and
`ch8-1d-tables.py` (on `common.py`, `ch8-1a-tables.py`, `ch8-1b-tables.py`); report
`tetraleaf-validate/results/helmholtz-ch8-1d.md`. Conventions: none (CONVENTIONS §3.6's per-box layout unchanged).

Size: about 250 lines in `tetraleaf-plan` with its tests, 200–300 in `tetraleaf-exec`, 50 in `tetraleaf-validate`,
the script and report; one PR.

## Tests that prove it
- **`tetraleaf-plan` unit tests**: `LevelBuffers::windowed` (offsets, `first`, `chunk(t)` at the window's ends,
  `parent_child_mut`/`child_parent_mut` across two windows, `clear`); a debug assertion when `chunk(t)` is outside
  the window. `evaluator_tests`' markers and call recorder against the window (`run_markers` loops over each window;
  the recorder asserts `len() == local_window(l).len()` and `first()`).
- **`mpi_regressions`** (CI 2 and 4 ranks; the Mac 1–8): every view's local reads and writes inside the window (every
  `l2l` parent in level l − 1's window, every `l2p` box, every `v`, `x`, `l2l` target); no ghost and no `Global`
  non-ancestor inside any window, on every scenario (the cube, the sphere, the work-weighted cut); one rank: the window is
  every box. The one-rank comparison of every non-ghost local (`check_against_one_rank`) through the windows: bit for
  bit, as now.
- **Laplace bit for bit** (constraint 1.3): the existing fixtures and identity tests, `mpi_exec`, `invariance`,
  `mpi_threading`, `overlap_stress`, the device tests' `check_expansions` (host and device expansions equal) where
  they run (Metal on the M6 by hand; CUDA not run here, its `cfg` type-checked by CI's `cargo check --features cuda`).
- **Helmholtz**: `helmholtz_fmm`'s one-rank bits (`check_one_rank`) at 1–4 ranks (CI, the Mac) and at 8 and 80 on
  Kathleen; `check_level_memory` expects `locals = local_boxes × local_size` and `local_boxes ≤ held − ghosts`; the
  rest of the Helmholtz executables unchanged (they compare outputs, not stores).
- **`tetraleaf-validate`'s `helmholtz_accuracy`**: the level memory's new fields; checksums unchanged.

## Checks
`/verify`: on the Mac `cargo fmt --all`, Clippy and the tests of `tetraleaf-plan`, `tetraleaf-exec`,
`tetraleaf-validate` (opt-level 1), `mpi_regressions` at 1, 2, 4, 6, 8 ranks, `helmholtz_fmm` at 1–4, `mpi_exec` and
`invariance` at 2 and 4, Metal's device tests by hand (`check_expansions`); `cargo doc` with `-D warnings`; `cargo
check --features cuda` of exec (CI). On Kathleen: `check.sbatch root strict` and the MPI list at 1, 2, 4, 8 and 80 ranks
at CI's opt-level 1 (`CARGO_PROFILE_DEV_OPT_LEVEL=1`, `RUN_TIMEOUT=1800`: CH8.1b's job 690875 found three executables
over 900 s at opt-level 0); `helmholtz_m2l` at 8 and 80 fails in `check_table_store` on `main` as well (CHA.18) and is
reported as such. The report says where each ran.

## Machine runs
Kathleen only for the stores, memory and bits; no time decides anything here but D9 (decision 11: the evaluation's times
go to CH8.2).
1. **The stores** (the roadmap: "measured on CH8.1a's runs"): CH8.1b's three cases, W1 at kD = 500 and 1000 and W3
   (10⁶ points) at kD = 500, ε = 10⁻⁶, the library's defaults (the byte cap's default included), `--levels --top
   --evaluations 1 --node-memory 20`, one thread per rank, at 2 × 40 (`test`) and 4 × 40 (`small`): six runs, two jobs,
   the slow nodes excluded. Compared with CH8.1b's capped runs (690851, 690850: the same flags and cases).
2. **D9** (constraint 1.4), as at CHA.7c: five runs per side, A B B A A B B A A B, A `main` (a detached worktree with its
   own target directory), B the branch; `tools/helmholtz/tasks/cha-7c-d9.sh` unchanged (tetraleaf-bench at N = 10⁶ on the cube,
   10 timed evaluations after 2 warm-ups, host only, every core), its 13 rows, on locust (`remote.sh`, idle checked)
   and Kathleen (one `singlenode` job). One rank: the window is every box, so D9 measures the offset arithmetic, which
   is what constraint 1.4 protects (question 4). Not re-measured: the C3S.4 P2P gate (tetraleaf-simd unchanged), the
   device benchmarks (the device path unchanged), the cost constants (no kernel changed).

The reading, stated before the runs:
1. **Bits.** Every checksum of a case equal to CH8.1a's (W1 kD = 500 `43c84381e23db8ea`, 1000 `674f1ef4da0032c2`, W3
   `90a8b29d243bb93b`) at 80 and 160 ranks.
2. **The windows.** No ghost inside any window, on every rank of every run (the harness's column, 0).
3. **The stores.** Each rank's local store falls by exactly its held boxes outside the window × the local size (the
   harness, values); the node's peak Pss (summed Pss) falls, against CH8.1b's capped run of the same case and nodes, by at
   least half the node's locals removed, or the shortfall is named (CH8.1b's reading 3).
4. **D9.** Per row the spread is max − min of `main`'s five run medians; the branch fails a row if its median of medians
   is slower than `main`'s by more than the spread (a failing row may be repeated once, both reported); faster passes
   with the errors equal in all ten runs.

## Constraints and risks
- **Constraint 1** binds: `tetraleaf-plan` (the store, the evaluator) and `tetraleaf-exec`'s host drivers and
  Laplace's plane-wave M2L are Laplace's paths. 1.1: an offset added to an index, no dispatch. 1.2: CONVENTIONS §3.6's
  per-box layout unchanged; the level buffer's box range is no convention, and the device's layouts and the on-disk
  tables are untouched. 1.3: Laplace's bits by the existing tests (at one rank the window is every box; at 2–80 ranks
  `mpi_exec`, `invariance` compare with one rank). 1.4: D9 on locust and Kathleen.
- **Constraint 2**: no arithmetic changes order; the thread partition of a level's targets may move with the window,
  and every output is invariant to it (the determinism guarantee, tested across thread counts).
- **Risk: a positional site missed.** Silent at one rank (window = level), wrong at several: the multi-rank bit
  tests (CI 2 and 4, Kathleen 8 and 80) and `chunk(t)`'s debug assertion catch it. The survey lists 54 such sites.
- **Risk: the plane-wave parent runs at the window's ends.** A parent's children may straddle the window's start (ghost
  siblings, empty rows); the run then starts at the window's first box, and the rows of the left-out siblings are empty,
  so no contribution changes. Checked by the multi-rank bits.
- **Risk:** the harness's and `scaling.rs`'s memory models ("a slot for every held box") overstate the locals after the
  change; the harness's are updated, `MemoryModel` is named as an upper bound.
- Laplace gains the same saving on several ranks (its ghosts' locals); not measured here.

## Pending runs
None. D9 on Kathleen: 691277, the repeat of the failing parts 691297 and the same parts with both sides' loops aligned
691296; on locust the launch of 09:47, the Classes repeat and the aligned Classes rerun (report §5).

## Results
Report `tetraleaf-validate/results/helmholtz-ch8-1d.md`; raw outputs `~/projects/fmm-archive/kathleen/ch8-1d/`,
`~/projects/fmm-archive/locust/ch8-1d/`.
- Bits: every checksum CH8.1a's at 80 and 160 ranks (W1 kD = 500, 1000; W3); every Helmholtz output the one-rank FMM's
  bits at 1–4 ranks (the M6, CI) and at 8 and 80 on Kathleen (`helmholtz_fmm`, 691284); Laplace's `mpi_exec`,
  `invariance`, `mpi_threading` at 1–80 ranks; `device_ranks` on the CPU runtime and Metal at 2 ranks.
- The windows: no ghost inside a window on any rank of any run, scenario or test (the harness's column 0 in all six
  launches; `mpi_regressions`: 1,053 and 3,801 boxes outside the windows at 2 and 4 ranks, exactly the ghosts).
- The stores: per rank −42 to −47 % (W1 kD = 1000 at 80 ranks 476.4 → 278.1 MiB), per node −1.6 to −5.9 GiB; the node's
  peak Pss −1.7 to −6.3 GB, 0.99–1.00 of the stores removed (reading 3: 6 of 6).
- D9: locust within noise on every row but f32 p = 6 Classes (+1.9 %, repeated +2.8 %), equal within noise with the
  loops aligned (+0.4 %): code placement. Kathleen: four rows beyond the spread in 691277 (f64 p = 6 Classes +8.6 %, f64 Batched +6.0 %, f32 Rotation +4.4 %, f64 Dense timed +4.8 %; f64 Rotation −8.7 %), three again in the repeat 691297, every row within noise with the loops aligned (691296): code placement (question 1).

## Deviations
- The runs reuse `tools/helmholtz/tasks/ch8-1b-runs.sh` (its capped stages are CH8.1b's launches) instead of a new
  `ch8-1d-runs.sh` (the plan's Changes, corrected in the plan).
- The harness keeps "ghost locals MiB max" and appends "locals saved MiB max" and "window ghosts max" after the checksum
  (the plan proposed renaming the column; the crate's rule keeps old columns, the self-review's finding 1). The Kathleen
  runs used the harness at af0aa23c, with the two new columns before the checksum; the tables read them by name.
- "One rank: the window is every box" holds only where no box at a level's end lost its rows to the empty-box rule (with
  separate targets); the tests check the windows against the one-rank run box by box instead (`local_or_zero`), and
  `Plan::local_window`'s doc says "every box with rows" (the self-review's finding 3).
- The Kathleen MPI list ran once, at opt-level 1 and `RUN_TIMEOUT=1800`, at 1, 2, 4, 8 and 80 ranks in one 2-node job
  (CH8.1b's lesson: two jobs in one tree race on the list's file, and opt-level 0 passes 900 s).
- locust's first D9 launch overlapped another lane's runs and was discarded; so was a disturbed aligned launch.

## Self-review
By a subagent (the plan, the roadmap line, §2, the branch): nothing blocking; should-fix taken: the harness's columns kept
and appended (1), `ch8-1d-tables.py` fails a missing column and pairs by nodes too (2); nits taken: the window's doc on one
rank (3), debug assertions in `LevelBuffers::chunk` and that the multipoles are not windowed where code relies on it (4,
5), a misattached doc comment, stale and long doc lines (6, 7); noted: no test asserts "no `Global` non-ancestor in a
window" (it arises only for hand-built maps, and the window is defined by the rows) (8).

## Test times
At opt-level 1 on the M6 (shared with the other lanes): `helmholtz_fmm` at one rank 21.7 s (CH8.1b's 25.9 s), at 2 and 4
ranks 18.6 and 17.4 s; `tetraleaf-validate`'s `helmholtz_accuracy` at one rank 40.2 s; `mpi_regressions` (debug) 4.0–5.7,
6.3–9.3, 9.1–13.8 s at 1, 2, 4 ranks. No test added that runs more than a second.

## Open questions
Question 1 of the PR, signed off 2026-12-13: "Accept as placement (Recommended)". As asked: accept D9's rows beyond the spread as code placement, Kathleen f64 p = 6 Classes
(+7.1 to +8.6 %), f32 p = 6 Rotation (+2.7 to +4.6 %), f64 p = 6 Dense kinds timed (+2.3 to +4.8 %), f64 p = 6 Batched
untimed (+6.0 % in 691277, within noise in the repeat) and locust f32 p = 6 Classes (+1.9 to +2.8 %): each repeated,
each within noise with both sides' loops aligned (Kathleen every row −2.2 to +2.8 %, locust Classes +0.4 %), f64 Rotation
5–9 % faster on Kathleen likewise; the change adds an offset per box and per `chunk` (recommended, as CHA.7c's question 4,
signed off 2026-12-11); or hold CH8.1d until the M2L kernels' placement is pinned.

The plan's questions, signed off 2026-12-13 (in this session): "Window per level (Recommended)", "Box index, slice
offsets (Recommended)", "Keep its layout (Recommended)", "CHA.7c's 13 rows (Recommended)": questions 1–4 below as
recommended. As asked:
1. **The layout.** (a) one window per level, the contiguous box range of the boxes with rows (Recommended): ghost-free
   by the contiguous block ranges, every view and index unchanged, the offset held by the slice; (b) a compact local
   numbering (every non-ghost box, a second index per box in the views): the same saving where the windows are clean,
   every view and operator reindexed; (c) the layout kept, ghost pages left untouched by zeroing only the windows (the
   allocator's zeroed pages): no API change, but it rests on the allocator and keeps the virtual size.
2. **The index of a local.** (a) `chunk(t)` takes the box index and the slice holds `first` (Recommended): every row-driven
   operator unchanged, the positional ones given `first`; (b) the views of the locals shifted into the window's numbering:
   the operators' key and row lookups by `t` would then need the shift.
3. **The device path.** (a) its layouts unchanged (Recommended; the roadmap's "the device path's layouts kept"):
   its own stores and mirrors keep every held box, `Fmm::expansions` keeps its public layout; (b) the device windowed
   too, in a later task.
4. **D9.** (a) CHA.7c's thirteen rows with its script, on locust and Kathleen, one rank (Recommended); (b) also a
   multi-rank Laplace timing (where the windows are smaller than the levels) on Kathleen.
