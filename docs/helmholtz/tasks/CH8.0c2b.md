# CH8.0c2b The diagonal tables filled in parallel on the node

Started 2026-12-10 on `tbetcke/h-ch8-0c2b`. Roadmap: "CH8.0c2b The diagonal tables filled in parallel on the node. The
diagonal tables of CH8.0c1 filled by the node's ranks in parallel with CH8.0c2a's window type (each a share of the
(class, ring) parts; the leader alone builds them serially, about 10 s at 40 × 1 on Kathleen, CH4.3b2c §8), measured,
adopted or left with the reason. *Done when:* the tables bit for bit the leader's build at 1, 2 and 4 ranks (CI) and at
40 ranks per node on Kathleen; the build's seconds at 40 × 1 against the leader's. *Needs:* CH8.0c2a. *Machines:*
Kathleen." Proposal: none (CH8.0 has no §10 row; added at CH4.0, #211's question 1); §2 constraints 1, 2, 7 and 9.
Design: `docs/design/node-tables.md` §4 ("A parallel fill … is a later option") and §5.

## Goal
Under `NodeTables::PerNode` the diagonal form's transfer functions and conversions built once per node by all of the
node's ranks, each a share, rather than by the leader alone, the tables bit for bit the leader's, so that the build's
wall time at 40 × 1 falls from the leader's serial 9.5 s (W1, kD = 500) and 32.3 s (kD = 1000, levels 2–7) towards a
fortieth.

## Acceptance (roadmap *Done when*, verbatim)
The tables bit for bit the leader's build at 1, 2 and 4 ranks (CI) and at 40 ranks per node on Kathleen; the build's
seconds at 40 × 1 against the leader's.

## Read first
- `docs/design/node-tables.md` §4, §5, §7; `docs/helmholtz/tasks/CH8.0c1.md`, `CH8.0c2a.md`.
- `tetraleaf-exec/src/helmholtz/node_tables.rs` (`diagonal_per_node`, `shared_as`), `operator_diagonal.rs` (`choose`,
  `build_level`, `build_levels`, `DiagonalLevel::from_tables`), `operator.rs` (the diagonal step of `build_tables`).
- `tetraleaf-tables/src/helmholtz/diagonal/transfer.rs` (`DiagonalM2l::build_with`: per class an angle table under the
  interpolated build, then one part per (class, ring); each class's values a function of p, k̂, the class and the build
  alone), `diagonal/mod.rs` (`Conversions::new`, `build_in`).
- `tetraleaf-node/src/window.rs` (`NodeBuffer`: segments in rank order, the collective `write`, the borrowed guard).

## Design
**The unit of work is a class of a level** (its transfer functions, (2p + 1) N_φ samples) and **a distinct conversion**
(by degree and power scale), not a (class, ring) part as the roadmap's parenthesis suggests: under the default
interpolated build each class first builds an angle table that all its rings read, so a share by rings would build that
table on every rank that holds one of the class's rings. A class built alone, `DiagonalM2l::build_by(p, k̂, &[its
classes], build, parts)`, gives its values bit for bit the full build's (the tables crate's parts are functions of their
key alone; a test below shows it). Within a rank the rings stay parts on its pool, as now. At 40 × 1 a level has 34
classes and five or six levels are chosen (170–204 units on W1), so a share is four to five units.

**The assignment** (`node_tables.rs`, a pure function of the agreed choice and the ranks per node, so every rank makes
it alike): the units by decreasing cost, ties by (kind, level, class), each to the rank of the node with the smallest
load so far, ties to the lower rank (longest processing time first). The cost of a unit is its values (a class's
(2p + 1) N_φ complex samples, a conversion's Legendre plus φ values): the build's work per value varies less between
units than the values do (p = 20 to 241). The report states each rank's build seconds, so the balance is measured.

**The fill** (each rank, under `PerNode` and not the leader's fill below):
1. build its units: per chosen level its classes in one `DiagonalM2l::build_by` (or `build_in` with the rank's table
   store), and its conversions (`Conversions::new`, or `build_in`), on its pool;
2. check the lengths against the choice, agreed over the node before any window (as now: a window's `fill` must not
   panic);
3. one `NodeBuffer` of `Complex<T>` (its segment the rank's classes' samples, in its units' order) and one of `T` (its
   conversions' Legendre then φ values), each written once in its collective `write`; the rank's own copies dropped;
4. the two windows of CH8.0c1, unchanged in layout, the leader filling each from the buffers (every unit at its
   owner's segment and offset), then the buffers dropped (collective, every rank in the same order);
5. every rank's levels from the windows as now (`DiagonalM2l::from_shared`, `Conversions::from_shared`).

So the tables live in the same windows as under CH8.0c1 (the leader's pages, read through the owned guard), and
`NodeBuffer` keeps its rules (no owned guard, written only in `write`): the buffer is the transport of the shares, and
the copy into the window costs one pass over 0.13–0.5 GB on the leader. The alternative, an owned read guard on a
`NodeBuffer` frozen after one write (no copy, no second transient copy), would change `tetraleaf-node`'s signed-off
design (CH8.0c2a: "has no owned guard") for a copy that costs a fraction of a second; not taken. The node's transient
peak is the tables twice (buffers and window) during step 4; the ranks' own copies are dropped before it.

**The leader's fill kept** as a doc-hidden measurement setting, `HelmholtzFmmBuilder::diagonal_tables_by_leader(bool)`
(default false; under `PerNode` alone; agreed in the build's step 1 with the node settings, `HelmholtzFmmError::
NodeTables`), the CH8.0c1 path unchanged, and the operator's `with_diagonal_tables_by_leader`. The harness gains
`--diagonal-fill leader|node` (default `node`).

**Reports.** Each rank's `TableBuild` for the diagonal levels counts the units it built (`built`, `reused`, `seconds`,
its own share's `bytes`), so the node's sum is the per-rank build's count; `diagonal_build_time(l)` is the rank's own
transfer and conversion time on level l. `TableTimings::diagonal` stays the step's wall time on the rank (the waits in
the buffers' and windows' barriers included), so its largest over the node is the node's wall time.

**The table store.** With a store each rank builds its units with `build_in`, so its store holds its share (a rebuild
at the same ranks per node gives each rank the same units, so it reuses them); under the leader's fill the leader's
store holds every unit, as now. The store's output is the storeless one's (its rule), so the bits do not depend on it.

## Changes
- `tetraleaf-exec/src/helmholtz/node_tables.rs`: the assignment (`diagonal_units`, private), the parallel fill in
  `diagonal_per_node` (taking the build's inputs rather than a closure: the chosen levels, the settings, the parts, the
  store), the leader's fill as before behind the setting; module docs.
- `operator.rs`, `operator_diagonal.rs`: the setting through the operator, the call; no change to `choose` or the level
  calls.
- `fmm.rs`, `fmm/build.rs`: the builder's doc-hidden setting, its agreement in step 1, its report.
- `tetraleaf-validate/examples/helmholtz_accuracy.rs`: `--diagonal-fill leader|node`; the diagonal tables' wall time
  as the largest over the ranks (`TableTimings::diagonal`, an all-reduce of the max) and the node's sum of thread-seconds,
  in the build table.
- `tools/helmholtz/tasks/ch8-0c2b-runs.sh` (from `ch8-0c1-runs.sh`), `tools/helmholtz/tasks/ch8-0c2b-tables.py` (imports
  `tools/helmholtz/common.py`).
- Docs: `docs/design/node-tables.md` §4 (the parallel fill as built), tetraleaf-exec `CLAUDE.md` (the rule's line on
  tables per node), the module docs of `helmholtz::fmm` ("Tables per node").
- No public API outside the doc-hidden setting; no convention; no dependency; no change to `tetraleaf-node`,
  `tetraleaf-plan` or Laplace's paths.

## Tests that prove it
- `tetraleaf-tables/tests/helmholtz/diagonal_shared.rs`: a class built alone or with any subset of the classes
  (`build_by(p, k̂, &[c, …])`) is the full build's class bit for bit, direct and interpolated, f32 and f64, and with a
  store (`build_in`); the trusted path is the full serial build.
- `node_tables.rs` unit tests (no MPI): the assignment gives every unit exactly once, is the same for the same input,
  keeps every rank's load within the mean plus the largest unit, leaves ranks empty only when the units are fewer than
  the ranks, and at one rank gives the one rank everything.
- `tetraleaf-exec/tests/helmholtz_node.rs`, each diagonal case: the per-node run (now the parallel fill) also against
  `diagonal_tables_by_leader(true)`: the same classes per level, every output bit for bit (and both bit for bit the
  per-rank tables and, in f64, the one-rank FMM, as now); the units built summed over the node's ranks are the chosen
  classes plus the distinct conversions, each once; at two or more ranks per node and with at least two units no rank
  built them all (the fill is not the leader's in disguise); under the leader's fill the leader built them all. The
  2-thread case also with a table store, built twice (the second build reuses each rank's share, same bits). At 1, 2, 4
  and 6 ranks on the M6 (CI: 2 and 4), and at 2 × 40 on Kathleen. Every check agreed by an all-reduce.
- The disagreement check: ranks that differ in `diagonal_tables_by_leader` under `PerNode` all fail with
  `HelmholtzFmmError::NodeTables`.
- Mutation by hand (recorded): the leader reads each unit at its own segment rather than its owner's; the bits check
  must fail on every rank at two ranks.
- `print_the_hashes` (tetraleaf-tables, ignored) unchanged: no table formula changes.

## Checks
`/verify` (fmt; Clippy default, `--examples`, workspace all targets; docs `-D warnings`; `cargo deny --locked check
licenses`; `cargo test` and `--workspace` at opt-level 1; `run-mpi-tests.sh` at 2 and 4 ranks). `helmholtz_node` at 1,
2, 4, 6 ranks on the M6; its debug time at one rank, opt-level 0, recorded (CH8.0c2a: 94.7 s).

## Machine runs
Kathleen (no M6 timing):
- correctness: `tools/kathleen/submit.sh --qos=test --nodes=2 --export=ALL,MPI_TESTS_ONLY=helmholtz_node -- mpi.sbatch
  80` (2 × 40, bit for bit).
- the build's seconds: one node, 40 × 1, W1 at kD = 500 and 1000, ε = 10⁻⁶, the library's defaults with the pruning,
  `--node-tables node`, one launch per setting and kD (`--diagonal-fill leader`, then `node`, then `leader` again, then
  `node`: A B A B, each a launch), plus one 1 × 40 launch (40 threads) for reference; the column read is the diagonal
  tables' wall time, the largest over the ranks of `TableTimings::diagonal`, and the build's total; the checksums
  equal across the fills.

**How the pass is read (before the runs):** the parallel fill is adopted under `PerNode` if, at both kD, its diagonal
tables' wall time (largest over the ranks, the median of its two launches) is below the leader fill's, with every
checksum equal. The expectation is a factor of 10 or more; a gain below 1.5× at kD = 1000 is reported as such, and the
PR then asks whether to keep the parallel fill as the default under `PerNode`. Seconds of single launches are not used
for a decision.

## Constraints and risks
- Constraint 1 (Laplace): no Laplace file touched.
- Constraint 2 (determinism): a unit's values are a function of its key alone, so where it is built changes no bit;
  the tests check it against the leader's fill, per rank, and the one-rank FMM.
- Constraint 7 and 9: the choice of levels and classes is unchanged and agreed; the assignment is a function of
  agreed values and the node's size.
- Collectives: two buffers and two windows per build, made and dropped in the same order on every rank of the node;
  each rank's build of its units must not panic after the agreement (the build's asserts are on agreed inputs, checked
  before any buffer).
- Memory: the transient copy (the buffers beside the window, 0.13 GB at kD = 500, 0.5 GB at kD = 1000) for the length
  of the copy; recorded for CH8.0d.
- Bandwidth: 40 ranks building at once share the node's memory bandwidth and the interpolated build reads its angle
  tables; the speed-up may be below 40.

## As built (where the plan changed)
- The order of the timed launches: two passes, `a` leader then node, `b` node then leader (A B B A over the passes), as
  `tetraleaf-validate/CLAUDE.md` requires, not the plan's A B A B.
- The harness: no new column. The table "Build"'s "diagonal tables s" (`TableTimings::diagonal`, the slowest rank's)
  already is the node's wall time; the plan's "node's sum of thread-seconds" was not added. The example's docs say that
  the table "Diagonal M2L"'s per-level build columns are the largest rank's share under `node`.
- `check_fill_store` runs on the direct one-thread case, not the 2-thread one.
- `check_fill` bounds the parts built over the node between the classes plus one and the classes plus one per level (the
  test cannot name the distinct conversions' count), with no rank building all of them at two or more ranks per node.

## Results
Report `tetraleaf-validate/results/helmholtz-ch8-0c2b.md`.
- Bit for bit: `helmholtz_node` (each diagonal case: the ranks' fill = the leader's fill = per rank = the one-rank FMM)
  at 1, 2, 4, 6 ranks on the M6 and 2 × 40 on Kathleen (job 690140, node-c11a-[065,068]; at most 3 of 70 parts on one
  rank); the subset build in `tetraleaf-tables`; `check_node_tables`. Mutation (the leader copying each unit from its own
  segment): both ranks failed at 2 ranks.
- The build at 40 × 1 (Kathleen job 690141, node-c11a-098; W1, 10⁻⁶, the defaults, `--node-tables node`, medians of two
  launches): the diagonal tables 0.510 s against the leader's 9.578 s at kD = 500 (18.8×), 1.923 s against 32.496 s at
  kD = 1000 (16.9×); the build 1.06 s against 10.12 s and 4.82 s against 35.37 s; checksums equal to 1 × 40's. Read as
  the plan set it: adopted under `PerNode`.

## Pending runs
None.

## Open questions
None.
