# CH8.0b The M2L families' tables per node

Started 2026-12-09 on `tbetcke/h-ch8-0b`. Roadmap: "CH8.0b The M2L families' tables per node. Dense, Batched,
Classes and the exponential M2L's tables of a Helmholtz build in node windows behind a builder option; the dense,
waves' budgets counted once per node. *Done when:* the outputs bit for bit the private tables' at 1, 2 and 4 ranks
(CI) and at 40 ranks per node on Kathleen; the levels the budgets admit at 40 × 1 reported against private copies.
*Needs:* CH8.0a. *Machines:* Kathleen." Proposal: none (CH8.0 has no §10 row; added at CH4.0, #211's question 1);
§2 constraints 1, 2, 7 and 9; §7. Design: `docs/design/node-tables.md` (CH8.0a), §3–§7.

## Goal
One copy per node of the matrix M2L families' tables (Dense, Batched, Classes) behind a builder option, read by
every rank of the node, with the outputs bit for bit the private tables' and the dense budget counted once per node.

## Acceptance (roadmap *Done when*, verbatim)
The outputs bit for bit the private tables' at 1, 2 and 4 ranks (CI) and at 40 ranks per node on Kathleen; the
levels the budgets admit at 40 × 1 reported against private copies.

Signed off at this plan, 2026-12-09 (all four as recommended):
- the waves and RCR budgets stay per rank, the roadmap's line and `node-tables.md` §1 corrected, an Also on CH8.0c
  (the user: "Per rank, correct (Recommended)");
- the exponential M2L's tables left per rank, the measurement below the reason (the user: "Leave per rank
  (Recommended)");
- tetraleaf-exec depends on tetraleaf-node, and an owned read guard (`NodeWindow::read_arc`, `SharedRead`) held for the
  tables' lifetime, no new `unsafe` block (the user: "Owned guard + dependency (Recommended)");
- under the option a rank's dense budget is `min(dense_budget, dense_node_budget)`, undivided (the user: "min(per-rank,
  node), undivided (Recommended)").
One PR over four crates (tetraleaf-tables, -node, -exec, -validate): the node and validate edits are small.

## Two findings against the roadmap line (questions at the plan)
1. **The waves budget is not a table budget.** `plane_wave_budget` (`DEFAULT_PLANE_WAVE_NODE_BUDGET`, 8 GiB, divided by
   the ranks per node in `fmm/build.rs`'s `operator` step) bounds the exponential M2L's *waves buffer*
   (`with_plane_wave_buffer`): each rank's own boxes' waves during an evaluation, which differ from rank to rank and
   cannot be shared. Counting it once per node would let 40 ranks each take the node's 8 GiB. It stays per rank.
   The same holds for `rcr_budget` (the RCR contributions by pairs, a per-rank evaluation buffer), which CH8.0c's
   line names: noted there as an Also. `docs/design/node-tables.md` §1 lists all four as table budgets; corrected.
2. **The exponential M2L's tables are small and no budget binds them.** Measured here (f64, `MergeLevel::bytes`, a
   temporary test): 1.4–7.2 MB per level at p = 10, 2.5–9.7 MB at p = 20, 6.2–15.3 MB at p = 32 (iprec 1–3), against
   Dense's 74 MB, 983 MB and 6.0 GB per level at the same degrees. A tree has a few such levels: at most a few tens
   of MB per rank, about 1–2 GB per node at 40 × 1, and no level goes to Rotation for them. Sharing them means
   replacing twelve `Vec` fields of `PlaneWaveLevel` and `MergeLevel` (and the shifts' `Vec<Vec<T>>`) by window
   ranges, for no change of the levels any layout runs. Recommended: left per rank, with this measurement as the
   reason; CH8.0d's resident memory per node shows what they cost.

## Read first
- `docs/design/node-tables.md` (all), `tetraleaf-node/src/window.rs` ("Finalisation", `read`, `WindowRead`).
- `tetraleaf-tables/src/helmholtz/{dense,batched,classes}.rs`: `levels: Vec<(usize, Option<Arc<Vec<T>>>)>`,
  `level_parts`, `matrix`, `planes`; `store.rs` (`Stored::Matrices`).
- `tetraleaf-exec/src/helmholtz/operator.rs`: `select_tables`, `matrix_levels`, `build_tables`, the M2L dispatch
  (`Kernel::m2l`, the batched level call); `fmm/build.rs`: `agree_settings` (the node split), `plan_shapes` (the
  dense budget over the ranks per node), `operator`, `tables`.

## Changes
1. **tetraleaf-tables** (MPI-free, `forbid` kept): a module `shared` with `SharedValues<T>`, the values a table holds:
   either an `Arc<Vec<T>>` (as now; the store's parts) or an `Arc<dyn ValuesHolder<T>>`, a caller's owner
   (`Send + Sync`, `fn values(&self) -> &[T]`, `fn bytes_on_rank(&self) -> usize`); `Deref<Target = [T]>`, `Clone`.
   `DenseM2l`, `BatchedM2l`, `ClassM2l` hold `Option<SharedValues<T>>` per level instead of `Option<Arc<Vec<T>>>`;
   each gets `level_len(level)` (values, from the degree and planes), `with_shared(self, f)`, which replaces each
   level's values by `f(level, &[T])`'s holder (checked: the same length), and `bytes_on_rank()`. Class transforms
   stay per rank. No value, layout or application changes: `matrix`, `planes` and `m2l` read `&[T]` as now.
2. **tetraleaf-node**: an owned read guard, `NodeWindow::read_arc(self: &Arc<Self>) -> SharedRead<T>` (`Deref<Target =
   [T]>`, holding the `Arc` and one count in `READERS` for its life), so a table holds its window's values for its
   lifetime with no guard per call: a finalisation with an FMM of shared tables alive then aborts (as with any
   guard), instead of freeing the window under it. No new `unsafe` block: `WindowRead::deref`'s block moves into one
   private function both guards call, its `// SAFETY:` argument extended to the owned guard. Its test in
   `node_window`, and `finalize_guard`'s child with an owned guard alive (aborts).
3. **tetraleaf-exec** (dependency `tetraleaf-node` through `[workspace.dependencies]`):
   - `HelmholtzFmmBuilder::node_tables(NodeTables)`: `NodeTables::PerRank` (default; today's behaviour, bit for bit)
     or `PerNode`. Under `PerNode` the dense budget of a rank is `min(dense_budget, dense_node_budget)`, not divided
     by the ranks per node, so every layout admits the levels that one rank per node admits today
     (`docs/design/node-tables.md` §7); the waves and RCR budgets unchanged (finding 1). `HelmholtzFmm::node_tables()`
     reports the setting.
   - `HelmholtzOperator::build_tables_on(self, node: &Node)` (collective over the node): `select_tables` with the
     node; after each matrix family is chosen, the leader builds it as now (pool, store), every rank makes one window
     per family (all its levels at offsets, `Node::window`), the leader copies its levels in, and every rank's table
     holds its levels as ranges of the window (`with_shared`, a holder of the owned guard). Non-leaders build no
     matrix. `select_tables` without a node (every setter, `build_tables`) is unchanged: private tables.
   - `T` is `f32` or `f64` (`SimdScalar` is sealed to them): the window is made at the concrete type by `TypeId`
     and `Any` downcasts, in safe code, so no bound changes on the public types.
   - The build step `tables` splits the node once more (`Node::split`) under `PerNode` and calls `build_tables_on`.
   - `HelmholtzOperator::{dense,class,batched}_bytes` unchanged (the tables' bytes); new `*_bytes_on_rank` (0 on a
     non-leader under `PerNode`).
4. **tetraleaf-validate**: `helmholtz_accuracy --node-tables` and `--dense-node-budget`, and the rank's table bytes
   column, for the Kathleen runs.
5. **Docs**: `docs/design/node-tables.md` §1, §5, §7 (finding 1, the owned guard, the budget rule); the crates'
   `CLAUDE.md` (tetraleaf-exec's allowed dependencies and its "Helmholtz's paths" budget line, tetraleaf-node's guard
   rule); root `CLAUDE.md`'s MPI test list (the new executable).

Conventions: none. Laplace: no Laplace path or default (no Laplace file in the diff).

## Tests that prove it
- **tetraleaf-tables, no MPI** (`tests/helmholtz/shared.rs`): `SharedValues` from a `Vec` and from a test holder give
  the same slice; Dense, Batched and Classes (Helmholtz two planes, Yukawa one plane, f32 and f64) rebuilt
  `with_shared` over a test holder of copies: every `matrix`/`planes` slice bit for bit the private table's, and
  `m2l` on random multipoles bit for bit; a holder of the wrong length panics.
- **tetraleaf-node**: `node_window` reads through `read_arc` bit for bit at 1, 2, 4, 6 ranks; `finalize_guard`'s
  child with a `SharedRead` alive at `MPI_Finalize` dies by `SIGABRT`.
- **tetraleaf-exec, a new MPI executable `tests/helmholtz_node.rs`** (small and fast, so it runs at 80 ranks on
  Kathleen): for Dense, Classes, Batched, Auto (the default builder, Batched levels and waves), Yukawa (one plane),
  f64 and f32, 1 and 2 threads: `PerNode` against `PerRank` with the same levels (`dense_node_budget(usize::MAX)`,
  `dense_budget` the same) bit for bit, every output; the levels under `PerNode` with a node budget that the ranks
  per node would cut are the levels of `PerRank` at one rank per node (a function of the budget alone); every
  evaluation also against the one-rank FMM (`check_one_rank`). Failures agreed (fail on every rank or none).
  Registered in `run-mpi-tests.sh` (CI at 2 and 4 ranks) and root `CLAUDE.md`; `cargo test` runs it at 1.
- Unchanged and rerun: `helmholtz_m2l`, `helmholtz_fmm`, `helmholtz_yukawa`, `helmholtz_near` at 2 and 4 ranks (the
  default path untouched); `tests/helmholtz/` (operator tests).

## Checks
`/verify` (fmt, Clippy default/workspace all targets, docs `-D warnings`, `cargo test` at opt-level 1, `--workspace`,
`run-mpi-tests.sh` at 2 and 4 ranks with `helmholtz_node`, `cargo deny --locked check licenses`).
`cargo test -p tetraleaf-node`, and `helmholtz_node`, `node_window` at 1, 2, 4, 6 ranks on the M6.

## Machine runs
Kathleen (Cascade Lake, AVX-512), `tools/kathleen/sync.sh` then `submit.sh`:
1. `helmholtz_node` at 2 nodes × 40 ranks (`test` QoS): the bit identity at 40 ranks per node (acceptance).
2. One node, 40 × 1: `helmholtz_accuracy` on W1 at kD = 100 and 500 at 10⁻⁶ under the defaults, `--node-tables`
   off and on: the levels each family admits (`dense_levels`, the M2L per level) and the rank's table bytes; and
   `--node-tables` on against off with `--dense-node-budget max --dense-budget <min(1 GiB, 8 GiB)>` (the same
   levels): every checksum equal (acceptance's "reported against private copies"). Accuracy and checksums only, no
   time decided (CH8.0d times). One setting per launch anyway.
How the pass reads: bit identity is every output cell equal (the checksums of every vector and gradient); "the
levels admitted" is reported, not gated.

## Constraints and risks
- Constraint 1: no Laplace file changes. Constraint 2: the default `PerRank` is today's path bit for bit; `PerNode`
  holds the same values (leader's build, copied), so the bits follow. Constraint 7: the dense budget counted once
  per node under `PerNode`. Constraint 9: the levels are a function of the agreed budgets, under `PerNode` no longer
  of the ranks per node.
- Collectives: `Node::window` runs on every rank for every family whose levels are chosen, in one order; the choice
  is agreed, so no rank skips one. Dropping a `HelmholtzFmm` under `PerNode` is collective over the node (documented
  on the setter and the type).
- The guard held for the tables' lifetime: an FMM under `PerNode` alive at `MPI_Finalize` aborts the process. Tests
  drop every FMM before the universe.
- Rayon workers read the tables by `&` only; no table is cloned into a worker (checked: `Kernel` holds them, the
  level calls borrow).
- Leader memory: during the fill the leader holds its private copy and the window (one family at a time), and with
  a table store also the store's parts within its cap. CH8.0d measures; a fill computed into the window is a later
  option.

## As built (where the plan's names changed)
- tetraleaf-tables: `SharedValues` and `ValuesHolder` in `helmholtz::shared`; each family gets `level_len_for(p,
  planes)`, `level_values(level)`, `from_shared(k̂₀, degrees, values, report)` (a constructor, not `with_shared`: the
  non-leaders have no built table to transform) and `bytes_on_rank()`. Class transforms built on every rank.
- tetraleaf-node: `NodeWindow::read_arc` and `SharedRead` as planned; both guards' slices from one private
  `counted_values` (the one `unsafe` block, moved, its `// SAFETY:` extended). From the self-review: a window dropped
  while its thread panics aborts the process with a message, rather than wait in `MPI_Win_free` for ranks that may
  never come (`finalize_guard`'s fourth child).
- tetraleaf-exec: `HelmholtzOperator::build_tables_on_node(node)` (planned as `build_tables_on`), one
  `matrix_bytes_on_rank()` (planned per family), the private module `helmholtz/node_tables.rs` (`per_node`, the window
  holder, the f32/f64 dispatch), `NodeTables` re-exported from `helmholtz`. From the self-review: `node_tables` agreed in
  the build's step 2 (`HelmholtzFmmError::NodeTables` on every rank where ranks differ), and the leader's level lengths
  agreed over the node before the window, so that its `fill` cannot panic.
- tetraleaf-validate: `Case::{dense_node_budget, node_tables}`, `Row::{node_tables, matrix_bytes_on_rank}` (the largest
  rank's), the example's `--dense-node-budget MB|max` and `--node-tables rank|node`, the column "M2L" ending
  `/node <MB>`; `check_node_tables`.

## Results
Report: `tetraleaf-validate/results/helmholtz-ch8-0b.md`.
- Bit for bit, per node against per rank at the same levels, every case of `helmholtz_node` (Dense, Classes, Batched,
  f32, 2 threads, Auto, Yukawa; the one-rank FMM too): the M6 at 1, 2, 4, 6 ranks; Kathleen at 2 nodes × 40 (job
  689973, node-c11a-[013,023], the final code; 689961 before the self-review's fixes). The budget per node keeps the
  finest level where per rank sends it to Rotation from 2 ranks per node on (40 on Kathleen).
- Kathleen 40 × 1 and 1 × 40 (job 689972, node-c11a-046, the final code; 689962 and 689968 before, the same
  checksums): under `--m2l batched` W1's finest Batched level (331 MB at kD = 100, 531 MB at kD = 500, ε = 10⁻⁶) goes to
  Rotation per rank at 40 × 1 (205 MiB a rank) and stays Batched per node, as at 1 × 40, bit for bit 1 × 40's output;
  with the node budget off per rank and per node agree bit for bit at 40 × 1. Under the defaults W1 runs no matrix level
  at ε = 10⁻³, 10⁻⁶, 10⁻⁸ (kD = 100, 500; AVX-512): no window, the same bits. A follow-up on CH8.0d (roadmap).
- Kathleen's first jobs built nothing new: rsync keeps the local mtimes, older than the previous job's build, so cargo
  took the old library as fresh (job 689969's test build failed on the new variant, its run reused the old executable).
  The sources were touched on Kathleen and 689972 and 689973 compiled `tetraleaf-exec` (in their logs).
- Checks (the M6, load 20–35 from other work): fmt; Clippy default, `--examples`, workspace all targets; docs
  `-D warnings`; `cargo deny --locked check licenses`; no `fftw-sys`; at opt-level 1 `cargo test` (1,603 passed) and
  `--workspace` (1,647); `run-mpi-tests.sh` at 2 and 4 ranks, all 17 executables passed (`helmholtz_node` 6.1 and 4.7 s);
  `print_the_hashes` equal on `main` and the branch. Debug time of `helmholtz_node` at one rank, opt-level 0: 42.4 s
  (load 20), within tetraleaf-exec's minute.

## Pending runs
None.

## Open questions
None open (the four of the plan signed off above).
