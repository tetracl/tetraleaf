# CH8.0c1 The diagonal form's tables per node

Started 2026-12-09 on `tbetcke/h-ch8-0c1`. Roadmap: "CH8.0c1 The diagonal form's tables per node. The diagonal form's
transfer functions and conversions in node windows under `NodeTables::PerNode` (the leader builds, every rank of the
node reads, as CH8.0b); complex values in a window through `tetraleaf-node`'s `Plain` for `Complex<f32>` and
`Complex<f64>` (a dependency on num-complex); under `PerNode` a level's conversions counted once per node, against the
signature budget undivided, the rest of its scratch against the rank's share. *Done when:* the outputs bit for bit the
private tables' at 1, 2 and 4 ranks (CI) and at 40 ranks per node on Kathleen; the diagonal tables' bytes per rank and
per node and the levels the scratch check admits at 40 × 1 reported against private copies, on W1 at kD = 500 and 1000
at 10⁻⁶. *Needs:* CH8.0b. *Machines:* Kathleen." Proposal: none (CH8.0 has no §10 row; added at CH4.0, #211's question
1); §2 constraints 1, 2, 7 and 9; §5.4; §7. Design: `docs/design/node-tables.md` (CH8.0a), §3–§7.

## Goal
One copy per node of the diagonal form's tables (each level's transfer functions and conversions) behind
`NodeTables::PerNode`, read by every rank of the node, the outputs bit for bit the private tables', and the conversions
counted once per node in the form's scratch check.

## Acceptance (roadmap *Done when*, verbatim)
The outputs bit for bit the private tables' at 1, 2 and 4 ranks (CI) and at 40 ranks per node on Kathleen; the
diagonal tables' bytes per rank and per node and the levels the scratch check admits at 40 × 1 reported against private
copies, on W1 at kD = 500 and 1000 at 10⁻⁶.

Signed off at this plan, 2026-12-09 (all as recommended):
- CH8.0c split into CH8.0c1 (this task), CH8.0c2 (the coarse signatures per node, with the writable window; a parallel
  fill of this task's tables considered there) and CH8.0c3 (the RCR tables, measured first) (the user: "c1 diag, c2
  sigs, c3 RCR (Recommended)");
- `tetraleaf-node` depends on num-complex (a workspace dependency already; no new crate in `Cargo.lock`) and implements
  its sealed `Plain` for `Complex<f32>` and `Complex<f64>` (`#[repr(C)]`), no new `unsafe` block (the user: "node
  depends on num-complex (Recommended)");
- under `PerNode` a level's conversions are counted once per node: the level fits where its conversions fit the
  signature budget undivided and the rest of its scratch (threads, sources' signatures, the floor of accumulators) fits
  the rank's share, the pattern of CH8.0b's dense rule (the user: "Once per node (Recommended)").

## Sizes (why it matters)
From the tables' formulas (`DiagonalM2l::bytes_for`, `Conversions::bytes_for`, f64): at p = 240 (W1 at kD = 1000, level
2) a class's transfer functions are 481 rings × N_φ samples, 3.7 MB, so 34 classes 127 MB, and the conversions 112 MB;
at p = 128 (level 3) 36 MB and 17 MB. Per node at 40 × 1 that is 9.5 GB and 2.1 GB of copies. The conversions are in
the scratch check (`scratch_shape`'s `tables`), which at 40 × 1 has 205 MiB a rank: level 3 of W1 at kD = 1000 fails
on 7 of 40 ranks (CH4.3b2c §7), so the conversions once per node may admit it. Level 2 stays out: its signatures alone
(about 50 sources × 3.7 MB) exceed the share, which is CH8.0c2's.

## Read first
- `docs/design/node-tables.md` (all); `docs/helmholtz/tasks/CH8.0b.md` ("As built").
- `tetraleaf-exec/src/helmholtz/node_tables.rs` (`per_node`, `shared_as`, `WindowPart`).
- `tetraleaf-tables/src/helmholtz/diagonal/transfer.rs` (`DiagonalM2l`, `build_with`, `class_samples`, `bytes`),
  `diagonal/mod.rs` (`Conversions::new`, `build_in`, the readers of `legendre` and `phi`), `diagonal/level.rs`
  (`scratch_shape`, `Conversions::bytes_for`), `shared.rs`.
- `tetraleaf-exec/src/helmholtz/operator_diagonal.rs` (`DiagonalSettings::fits`, `select`, `DiagonalLevel`),
  `operator.rs` (`select_tables_on`, `diagonal_bytes`), `fmm/build.rs` (`operator`: the budgets over the ranks per node).

## Changes
1. **tetraleaf-node**: dependency `num-complex` (workspace); `Plain` for `num_complex::Complex<f32>` and
   `Complex<f64>`, sealed as the others; `node_window`'s test over both (bit for bit, NaNs by bits). The crate's
   `CLAUDE.md` and README: the types.
2. **tetraleaf-tables** (MPI-free, `forbid` kept, no value or layout change):
   - `DiagonalM2l` holds each stored class's samples as `SharedValues<Complex<T>>` (owned from its build and the store,
     as now); new `class_len_for(p)` (the samples of one class), `from_shared(p, k̂, classes, values, report)` (the maps
     and positions as the build makes them; each class's length checked), `bytes_on_rank()`.
   - `Conversions` holds `legendre` and `phi` as `SharedValues<T>`; its layout (the offsets `legendre_at`, `phi_at`,
     the azimuth map) computed apart from its values by a private function both `new` and the new `from_shared(p,
     legendre, phi)` call; `values_len_for(p) -> (legendre, phi)`, `legendre_values()`, `phi_values()`,
     `bytes_on_rank()`.
   - Tests (`tests/helmholtz/diagonal_shared.rs`, in the helmholtz test target): both tables rebuilt from held copies
     (a test holder) at f64 and f32, direct and interpolated, every class's samples and the conversions' values bit for
     bit, and S → F, the pair and F → R on random multipoles bit for bit the built tables'; a wrong length panics.
     `print_the_hashes` before and after (no table bit changes).
3. **tetraleaf-exec**:
   - `operator_diagonal.rs`: `select` split into the choice of each level's classes (`choose`, every rank alike, from
     agreed inputs) and the build of a chosen level (`build_level`), `select` their composition (unchanged behaviour);
     `DiagonalSettings` gains `tables_budget: Option<usize>`: `Some(node budget)` counts the conversions once per node
     (`fits`: conversions ≤ the node budget, the rest ≤ the rank's share; `scratch_shape` gains a form without the
     tables, `scratch_shape_shared` or a flag, in tetraleaf-tables), `None` as now. Operator setter
     `with_diagonal_tables_budget(Option<usize>)`.
   - `node_tables.rs`: `diagonal_per_node(node, chosen, build)`: the transfer functions of every chosen level in one
     window of `Complex<P>` (every level's classes at offsets), the distinct conversions (by degree and the power scale's
     bits) in one window of `P`; the leader builds the chosen levels as per rank (pool, store), the lengths agreed over
     the node and checked against the leader's before the windows, every rank's levels from the windows
     (`from_shared`); the φ step's plans per rank. `shared_as` generalised over the element (real or complex).
   - `operator.rs`: `select_tables_on` calls it under a node; `HelmholtzOperator::diagonal_bytes_on_rank()` (0 on a
     non-leader under `PerNode`); `build_tables_on_node`'s docs name the diagonal form too.
   - `fmm/build.rs`: under `PerNode` the operator gets `with_diagonal_tables_budget(Some(diagonal_budget))`, the share
     `diagonal_budget / ranks_per_node` as now. `HelmholtzFmmBuilder::node_tables`'s and `diagonal_budget`'s docs, the
     module docs' "Tables per node".
4. **tetraleaf-validate**: `helmholtz_accuracy`'s rank's diagonal bytes on rank (the largest rank's) beside the existing
   diagonal bytes, for the Kathleen runs; the levels the form takes are already in its "M2L" column.
5. **Docs**: `docs/design/node-tables.md` §1, §5, §7 (the diagonal tables as built, the conversions' budget rule); the
   crates' `CLAUDE.md` (tetraleaf-node's types and dependency, tetraleaf-exec's budget line and "Tables per node",
   tetraleaf-tables' `shared` line).

Conventions: none. Laplace: no Laplace path or default (no Laplace file in the diff). tetraleaf-plan's interface:
unchanged.

## Tests that prove it
- **tetraleaf-tables, no MPI**: above (2), against the built tables bit for bit (the trusted path is the private build).
- **tetraleaf-node**: `node_window` with `Complex<f32>` and `Complex<f64>` at 1, 2, 4, 6 ranks (M6), bit for bit
  against private copies.
- **tetraleaf-exec, `tests/helmholtz_node.rs`** (the CH8.0b executable, kept small for Kathleen's 80 ranks): new cases
  with the diagonal form, `PerNode` against `PerRank` at the same levels (`diagonal_budget(usize::MAX)` and the dense
  node budget off), every output bit for bit, the same M2L and diagonal classes per level, at least two diagonal levels
  (so the windows hold levels at offsets), the diagonal bytes on each rank (the node's copy on the leader alone), and the
  one-rank FMM (`check_one_rank`): the cube at kD = 40 + 2i, ε = 10⁻⁴ (Rotation with `HelmholtzDiagonal::Rule`,
  direct and interpolated builds), f32 there (D3: ε ≥ 10⁻⁴), 2 threads, and the library's defaults on a case where
  Auto takes the form. `check_diagonal_budget`: a signature budget that admits a level's scratch with its conversions
  once per node but not with them in every rank's share: per node keeps the form on that level at every ranks per node
  (the levels of one rank per node), per rank drops it from 2 ranks per node on. Failures agreed. Registered already
  (CI at 2 and 4 ranks); `cargo test` runs it at 1.
- Unchanged and rerun: `helmholtz_m2l` (the diagonal checks, the default `PerRank` path) and the other Helmholtz
  executables at 2 and 4 ranks; `tests/helmholtz/` (operator tests).

How the pass reads: bit identity is every output value's bits equal (potentials and gradients, two vectors); the
bytes and admitted levels on Kathleen are reported, not gated.

## Checks
`/verify` (fmt; Clippy default and workspace all targets; docs `-D warnings`; `cargo test` at opt-level 1 and
`--workspace`; `run-mpi-tests.sh` at 2 and 4 ranks; `cargo deny --locked check licenses`, no `fftw-sys` in the default
graph). `cargo test -p tetraleaf-node`, `node_window` and `helmholtz_node` at 1, 2, 4, 6 ranks on the M6;
`print_the_hashes` on `main` and the branch; `helmholtz_node`'s debug time at one rank, opt-level 0.

## Machine runs
Kathleen (Cascade Lake, AVX-512), `tools/kathleen/sync.sh` then `submit.sh` (sources touched on Kathleen first: rsync's
old mtimes, CH8.0b):
1. `helmholtz_node` at 2 nodes × 40 ranks (`test` QoS): the bit identity at 40 ranks per node (acceptance).
2. One node, 40 × 1: `helmholtz_accuracy` on W1 at kD = 500 and 1000, 10⁻⁶, under the defaults, `--node-tables rank`
   and `node`: the levels the form takes (column "M2L"), the diagonal tables' bytes per rank (the largest rank's) and per
   node, and the checksums. Expected: per node equal or more form levels (W1 at kD = 1000's level 3 if its seven failing
   ranks fit without the conversions), the outputs bit for bit wherever the levels agree; where they differ, the per-node
   output is compared with 1 × 40's (`--node-tables rank`, one rank per node), which takes the same levels. Accuracy,
   bytes and checksums only, no time decided (CH8.0d times); one setting per launch anyway. Build seconds of the
   diagonal tables reported (the leader's serial build against every rank's).

## Constraints and risks
- Constraint 1: no Laplace file changes. Constraint 2: `PerRank` is today's path bit for bit; `PerNode` holds the
  leader's values, each part the same function of agreed inputs, so the bits follow (the interpolated build calls libm,
  the same within one run). Constraint 7: the conversions counted once per node under `PerNode`. Constraint 9: the
  levels a function of the agreed budgets and counts; under `PerNode` the conversions' part no longer depends on the
  ranks per node.
- Collectives: two windows per build at most, made on every rank of the node in one order (the chosen levels are
  agreed); no window where no level takes the form (all lengths 0, on every rank alike). Dropping the operator is
  collective over the node (as CH8.0b).
- The store: the leader builds with its store as per rank; the windows' values never enter the store.
- `Conversions` shared by `Arc` between levels of one degree and scale (the store) stays so per rank; per node the
  distinct ones share one range.
- Leader memory: its private copy and the windows during the fill (one family at a time); CH8.0d measures.

## As built (where the plan's names changed)
- tetraleaf-tables: `DiagonalM2l::{class_len_for, from_shared, bytes_on_rank}`; `Conversions::{values_len_for,
  from_shared, legendre_values, phi_values, bytes_on_rank}`, its layout made by a private `ConversionLayout` that `new`
  checks its own offsets against (`debug_assert_eq!`); `scratch_shape_without_tables` (planned as a form of
  `scratch_shape`). `print_the_hashes` gained the diagonal form's tables (both builds, S → F and F → R), committed first,
  so its before and after run on the branch.
- tetraleaf-exec: `diagonal::select` replaced by `choose` (the levels and classes, `ChosenLevel`) and `build_level` /
  `build_levels` (the tables), its only caller `select_tables_on`; `DiagonalLevel::from_tables`; the operator's
  `with_diagonal_tables_budget`, `diagonal_tables_budget`, `diagonal_bytes_on_rank`, `diagonal_table_bytes`; the
  module `operator_diagonal` (`diagonal`) visible to the `helmholtz` module for `node_tables`.
- tetraleaf-validate: also `Case::diagonal_budget` and `--diagonal-budget MB|max` (the runs' `bits` stages need the
  budget off on both sides; the harness had no option), `Row::{diagonal_table_bytes, diagonal_bytes_on_rank}`, the
  column "M2L" carrying `; diagonal tables <MB> MB[/node <MB>]`, and the "Diagonal-form scratch" table following the
  FMM's budget and, under `--node-tables node`, the rule per node (from the self-review: it counted the conversions per
  rank under both settings).
- The plan's MPI `check_diagonal_budget` became two checks: the rule itself in the operator test
  `the_conversions_once_per_node` (exact sizes, no MPI: the budget at the floor without the conversions, with them, the
  node's bytes one byte short) and the builder's wiring in `helmholtz_node`'s `check_diagonal_wiring` (the conversions'
  budget passed under `PerNode` alone, undivided; the share over the ranks per node in both). An MPI check of the
  levels at several ranks per node would need the agreed source counts, which the builder does not expose.

## Results
Report: `tetraleaf-validate/results/helmholtz-ch8-0c1.md`.
- Bit for bit, per node against per rank at the same levels: `helmholtz_node` on the M6 at 1, 2, 4, 6 ranks and on
  Kathleen at 2 nodes × 40 (job 690065, node-c11a-[064,112]; 690030 before failed the defaults case, vacuous on AVX-512,
  fixed by naming the leaf size and the costs); a mutation (no transfer functions copied) failed both ranks.
  `print_the_hashes` the same before and after (the diagonal form's two cases included).
- Kathleen 40 × 1 and 1 × 40 (job 690029, node-c11a-112), W1 at kD = 500 and 1000, 10⁻⁶, the defaults: per node and
  per rank take the same levels and give the same checksums at 40 × 1, with and without the signature budget, and
  equal 1 × 40's where they take its levels. The diagonal tables: 130 MB per rank at kD = 500 (5.2 GB per node at
  40 × 1, 130 MB with the tables per node), 38 MB at kD = 1000 under the budget, 499 MB without it (20.0 GB per node against
  499 MB). The conversions once per node change no level there: kD = 1000's levels 2 and 3 stay off the form at 40 × 1,
  bound by their source signatures (224 MiB and 400 MiB a rank against 205 MiB), not the conversions; the plan's
  "Sizes" expected level 3 might come back (it estimated 7 ranks over from CH4.3b2c at p = 128; these runs measure 15 of
  40 at p = 129). CH8.0c2's signatures are what binds; without the budget the evaluation at kD = 1000 took 18.0 s
  against 49.9 s (single launches).
- The diagonal tables' build: the leader alone builds them serially, as every rank did: 9.5 s per node against 9.9 s
  per rank at kD = 500, 40 × 1 (single launches); the parallel fill is CH8.0c2's Also.
- Checks: the M6 (load 2–4): fmt; Clippy default, `--examples`, workspace all targets; docs `-D warnings`;
  `cargo deny --locked check licenses`; no `fftw-sys` or rustfft in the default graph; at opt-level 1 `cargo test` (1,608
  passed) and `--workspace` (1,652); `run-mpi-tests.sh` at 2 and 4 ranks, all 17 executables passed (`helmholtz_node` 6.9
  and 4.5 s); `helmholtz_node` and `node_window` at 1, 2, 4, 6; `print_the_hashes` equal before and after. Debug time of
  `helmholtz_node` at one rank, opt-level 0: 70.4 s (load 3–4), above tetraleaf-exec's minute (CH8.0b: 42.4 s), flagged
  in the PR. Self-review by a subagent: no code defect; the builder's wiring check added, stale docs fixed.

## Pending runs
None.

## Open questions
None open (the three of the plan signed off above).
