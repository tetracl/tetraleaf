# CH8.4 The table store under the tables per node

Started 2026-12-17 on `tbetcke/h-ch8-4`. Roadmap: H8, "CH8.4 The table store under the tables per node" (added at
CH8.0d, its record's "The sign-off and the default"; off the priority list and not in a gate's *Needs*, taken by name
on the Kathleen lane, the user: `/next-task CH8.4`). Proposal: no §10 row (a task's follow-up; the parent rows are
CH2.2's "reuse of levels across an octave sweep shown" and CH8.0's); §2 (constraints 1, 2, 7); §6.3 "Table cache"
(the sweep in octaves reuses every level's tables but the new top level's), §6.4 (the tables per node by default).

## Goal
Measure what an octave sweep with a table store takes from the stores under the tables per node (each rank's store
holds only its share), against per rank, and either give each part an owner that keeps it across k or record why one is
not worth having.

## Acceptance (the roadmap's *Done when*, verbatim)
"the reuse of a sweep under per node measured (parts built and taken, the build's seconds) on W1 over kD = 250, 500,
1000 at 40 × 1 against per rank, and either an assignment that keeps a part's owner across k or the reason it is not
worth one."

## Read first
- `tetraleaf-exec/src/helmholtz/node_tables.rs`: `assign_units` (longest first to the least loaded rank, a function
  of the units' lengths and the node's size), `by_ranks` (the diagonal form's units: each chosen level's classes, then
  the distinct conversions), `rcr_by_ranks` (the RCR tables' parts, `HelmholtzTables::part_lens`).
- `tetraleaf-tables/src/helmholtz/store.rs` (keys, `get`, LRU by build), `helmholtz.rs` (`BuildPlan::key`,
  `part_lens`, `build_share`), `diagonal/transfer.rs` (`DiagonalM2l::build`'s keys), `diagonal/mod.rs`
  (`Conversions::build`'s key).
- `docs/helmholtz/tasks/CH8.0d.md`, "The sign-off and the default" (the finding: `check_diagonal_store` at k doubled,
  rank 1 of 2 rebuilt level 4's 16 parts); `CH8.0c2b.md`, `CH8.0c3.md` (the parallel fill and its stores).
- `tetraleaf-validate/results/helmholtz-ch2-2c.md` (the sweep at 1 × 40: kD = 1000 warm 2.22 s against cold 2.62 s, the
  new coarse level the most of a warm build), `helmholtz-ch8-0c3.md` §4 (at 40 × 1 the RCR fill's time is its largest
  part's: 24–28 parts for 40 ranks).
- `tetraleaf-exec/tests/helmholtz_m2l.rs`: `check_table_store` (its octave under Rotation per rank),
  `check_diagonal_store` (per rank since CH8.0d); `helmholtz_node.rs`'s `check_fill_store` (per node, one k).

## What is affected
Under `NodeTables::PerNode` three families are one copy per node: the matrix families' (built by the leader alone, so
its store holds every part and the octave's reuse is kept: the leader is always node rank 0), the diagonal form's
(CH8.0c2b: units shared by `assign_units`) and the RCR tables' (CH8.0c3: parts shared by `assign_units`). The waves'
tables stay per rank (each rank's store holds them all). So only the diagonal form's and the RCR tables' reuse can be
lost: at 2k the units' list changes (a new coarse level, the levels shifted), longest-first reassigns most units to
other ranks, and a rank builds a part that another rank's store holds.

## Changes
- `tetraleaf-tables` (Helmholtz only; no Laplace table):
  - `TableStore::holds(&self, keys: &[PartKey]) -> Vec<bool>` (crate-private): whether the store holds each key,
    without marking it used (the LRU order and so the eviction are unchanged by a query).
  - Public, documented, each from the inputs alone and cheap (no part computed): `HelmholtzTables::parts_held(k_root,
    degrees, choice, store) -> Vec<bool>` (per part of `part_lens`' layout), `DiagonalM2l::classes_held(p, k_hat,
    classes, build, store) -> Vec<bool>`, `Conversions::held(p, scale, store) -> bool`. The keys stay private.
- `tetraleaf-exec` (`helmholtz/node_tables.rs`, private): `assign_units` takes each unit's holder, the lowest node rank
  whose store holds the unit's part(s) (one all-reduce of the minimum over the node, before any buffer; `ranks` where
  none holds it): a held unit goes to its holder at no load, the others longest first to the least loaded rank as
  before. Without a store no unit is held and the assignment is today's exactly. Every rank assigns alike (the holders
  agreed by the all-reduce). The values are each part's, a function of its key alone (the store's module docs), so the
  outputs are unchanged bit for bit whatever the owners; only who builds what, and so the reports' counts per rank,
  depend on the stores. A diagonal unit is held where the class's transfer functions (or the conversions) are; an RCR
  part where its key is. Module docs ("The parallel fill", "The RCR tables") updated. One collective more per family
  build under `PerNode` (an all-reduce of a few hundred integers over the node), on every rank alike.
- `tetraleaf-validate` (`helmholtz_accuracy`): `TableLevel` gains `built_total`, `reused_total`, `seconds_total`, the
  sums over the ranks (after the existing fields, which stay the largest rank's), and the tables "RCR tables by level"
  and "M2L tables by level" three columns at their ends ("built Σ", "reused Σ", "thread-s Σ"). Under per node the sums
  are the node's work; under per rank, ranks × a rank's. The docs of `--levels` say so.
- `tools/helmholtz/tasks/ch8-4-runs.sh` (stages below) and `ch8-4-tables.py` on `tools/helmholtz/common.py`.
- No convention, no dependency, no `tetraleaf-plan` change, no Laplace path, no default changed (the store is opt-in;
  without one nothing changes).

### Modelled transfer
Nothing moves between ranks or to a device but the holders' all-reduce (one `i32` per unit: ~100 diagonal units and
~30 RCR parts on W1 at kD = 1000, under a kilobyte, once per build) and what the fill moved before (the NodeBuffer and
window copies, unchanged in size: the same values, other owners).

## Tests that prove it
- `tetraleaf-tables` (no MPI): `TableStore::holds` through the public functions: before a build none held; after a
  build of a share (`build_share`) exactly the share's keys held (and a part of the same key elsewhere in the build);
  a build after the query reuses exactly the held parts (`reused` equals the count of held, `built` the rest); the
  query leaves the eviction order (a capped store after a later build keeps the same parts as without the query).
  `DiagonalM2l::classes_held` and `Conversions::held` the same on a small degree; `TransferBuild` and k̂ in the key (a
  class built under `Direct` is not held under `Interpolated`, nor at another k̂).
- `tetraleaf-exec` unit tests of the assignment: no holder gives `assign_units`' owners exactly (the old function's
  cases); every held unit goes to its holder; the unheld are balanced as before from the held units' zero load;
  deterministic.
- `helmholtz_m2l` (MPI, 1, 2 and 4 ranks; CI at 2 and 4): the octaves of `check_diagonal_store` and
  `check_table_store` (Rotation) also under `NodeTables::PerNode`: at k doubled the storeless output bit for bit, and
  summed over the node every level from 3 builds nothing and takes something (the same reading as per rank, now on the
  node's sums). Without the change these fail at 2 ranks (CH8.0d's finding).
- `helmholtz_node`'s `check_fill_store` unchanged (per node, one k, every part of the second build from the store).
- tetraleaf-validate: `check_levels` holds the new sums to the largest rank's (at one rank equal; Σ ≥ max).

## Checks
`/verify` (the Kathleen lane: `cargo fmt`, the crates' Clippy and tests on the M6 for tetraleaf-tables and the tests
touched; the workspace's as `check.sbatch` and the MPI list as `mpi.sbatch` on Kathleen). `cargo test -p
tetraleaf-tables`, `cargo clippy -p tetraleaf-exec --all-targets`, the Helmholtz executables at 2 and 4 ranks
(`run-mpi-tests.sh`), `helmholtz_node`.

## Machine runs
Kathleen, one node (`singlenode`, c11b-004 and c11b-013 excluded), 40 × 1 (`--map-by slot:PE=1 --bind-to core`), BLAS
threads 1, release. W1's sphere at a fixed N, W1's at kD = 1000 (`w1:7957747`, `w1_count(1000)`), so the points and
the domain are the same at every kD and level l + 1 at 2k is level l at k; the sweep kD = 250, 500, 1000 in one launch
(one store per launch, warm from the second kD), ε = 10⁻⁶, gradients, `--levels`, `--settings defaults` (every
library setting, the pruning included) with the tables named. Two binaries of this branch: A before the assignment
(the harness's sums only), B with it; built in the job, A copied aside first. Launches (one setting each, three each,
in the order A B B A … over the settings):
- `rank-store`, `rank-cold`: `--node-tables rank --diagonal-budget max` (per rank at per node's levels: under the
  per-rank budget kD = 1000 sends levels 2–3 to RCR, CH8.0c3 §4), with `--table-store 65536` (no eviction) and without.
- `node-store-a` (binary A), `node-store-b` (binary B): `--node-tables node --table-store 65536`.
- `node-cold`: `--node-tables node`, no store (binary B; without a store B's assignment is A's).

What it decides, read as fixed here before the runs:
- **Counts** (one launch each suffices, they are deterministic): per kD the parts built and taken per family (diagonal,
  RCR), summed over the node, under each setting. The measure of the loss is A's node-built at kD = 500 and 1000 minus
  B's; B is expected to build per kD what per rank builds once (the new coarse level's parts, and parts of one key on
  two ranks at most once each per rank).
- **Times**: the build's "diagonal tables" + "RCR tables" (table "Build", the slowest rank's), the median of three
  launches per setting at kD = 500 and 1000. **The assignment is adopted** if B's median is below A's at kD = 500 or
  1000 by more than the larger of the two settings' spreads (max − min over the three launches) there, with every
  checksum equal to `node-cold`'s at its kD (and per rank's at the same levels). **Else it is not worth one**: the
  report gives the thread-seconds B saves (Σ column) and why the wall time does not follow (the expectation from
  CH8.0c3 §4: at 40 ranks the fill is bound by its largest unit, the new coarse level's, built under both), the
  assignment's code leaves the branch, and the tests of per node's octave are kept only as a record of the loss (the
  plan's question then goes to the user).
- The evaluation's time is reported, not read (the owners change no bit and no table's placement in the window).

## Constraints and risks
- Constraint 1: no Laplace path (the Helmholtz store and `node_tables.rs` only; tetraleaf-tables' Laplace tables
  untouched). No D9.
- Constraint 2 (determinism): every rank assigns from agreed holders; the outputs are each part's bits wherever built,
  so the FMM's output is bit for bit with and without a store and on every rank count (the tests).
- Constraint 7 (memory): a held part stays held by its holder's store; others' stores keep what they had until their
  LRU drops it; no part is held twice more than before.
- Risk: a store evicting between the query and the build (only at a cap below one operator's tables: the store build of
  `select_tables` is open over the families' builds, so a part held at the query is not evicted before its build
  reads it); were it evicted, its holder builds it, the same bits.
- Risk: parts of one key on two ranks (RCR blocks of one degree on two levels) are built on each; unchanged by this
  task (the store does not hold them across ranks either way).

## What was done
- Tests first: `store_held.rs` (tables), the assignment's unit tests and the per-node octaves of `helmholtz_m2l` failed
  without the assignment at 2 ranks (the diagonal octave: level 4 rebuilt 33 parts over the node) and passed with it at
  1, 2 and 4 ranks on the M6. `check_table_store`'s warm build under the defaults per node then compared a rank's
  reused parts with its storeless share; with held units going to the lowest holder a key two ranks built cold moves to
  one of them warm (the node's sum the same, 72), so that check counted over the node.
- Runs (Kathleen): job 693340 built binary A (the tree at `f1fa410b` with `node_tables.rs` as on `main`), job 693341
  built B (`103fcb66`), ran the smoke stage (all five settings, checksums equal) and the timed stage (15 launches,
  node-c11a-010, 07:36–08:01). `ch8-4-tables.py`: the report's §2 and §3.
- The reading: B below A by 0.058 s (kD = 500) and 0.316 s (kD = 1000), the larger spreads 0.184 and 0.641 s: not
  below by more than the spread, so **not worth one**. As the plan says, the assignment's code left the branch
  (`e54c713b` reverts `166a552d`, the assignment in `node_tables.rs` and `103fcb66`); the harness's sums stay, and
  `check_octave_per_node` stays as a record (bit for bit, the node's counts printed, full reuse asserted on a node of one
  rank only).
- Deviation: the sums' test went into the harness's `check_table_store` (its rows with a store and several ranks),
  not `check_levels` as planned.
- Merged `origin/main` (CHA.5g's `HelmholtzFmm::report`, the H9 gate): the new checks call the getters through
  `report()`.

## Pending runs
None (the runs are in the report). The checks of the final tree: see the PR.

## Open questions
Signed off 2026-12-17, the user: "Q1 as recommended" (the assignment left out, as the rule reads).

1. The rule fixed before the runs reads the held-unit assignment as not worth one (B − A within A's spread, which one
   slow pass of A set), and it is left out. Keep it instead? It saves 29–31 % of the node's thread-seconds of a warm
   build and 9–10 % of the step's median, costs one all-reduce per fill and four public query functions in
   `tetraleaf-tables`, and changes no bit; restoring it is reverting `e54c713b` but its test parts.
