# tetraleaf-plan

The root `AGENTS.md` applies as well; it holds every workspace-wide rule. This file
adds only what is specific to this crate.

## Project

`tetraleaf-plan` (Cargo package `tetraleaf-plan`, Rust crate `tetraleaf_plan`, Rust 2024) plans the
**topology and data flow** of a fast multipole method on top of an
`tetraleaf_octree::Octree`: a Morton-ordered integer index of the boxes, the interaction lists
as index arrays, the data stores and ghost exchanges, and the distributed evaluation
order with a level-batched operator interface. It does **not** own point coordinates,
kernel evaluations, or translation operators (M2M / M2L / L2L / near-field arithmetic)
— analytical and kernel-independent FMMs are meant to share this layer. Keep
kernel-specific arithmetic out. The design is `docs/design/fmm-plan-redesign.md`
(signed off; the decisions are recorded in its §12); the distributed parts
`docs/design/distributed-fmm.md` and `docs/design/scale-out.md`.

Real FMM operators belong outside this crate (both families in `tetraleaf-exec`)
and plug in through the `FmmOperator` trait, or `PairOperator` with the `PerPair`
adapter. The crate's own tests use test operators whose values do not matter: they
record and check the calls, the batches and the slices they are handed. The values of
the distributed passes are checked by the FMMs in `tetraleaf-exec`.

- Library only, no binaries. Version `0.1.0-dev`; the public API is unstable.
- What each module does is in its module docs; why it was added and what was measured, in its
  task record (`docs/phase3/`, `docs/phase5/`, `docs/phase5s/`, `docs/phase6/`,
  `docs/helmholtz/tasks/<ID>.md`). The full file before it was cut to its rules (Helmholtz group I):
  `git show 311ebdae:tetraleaf-plan/CLAUDE.md`.

## Code map

| Path | Contents |
| --- | --- |
| `src/lib.rs` | Crate doc (module overview, the compute graph, future extensions) and the `pub mod` lines. |
| `src/index.rs` | `BoxIndex`, `LeafNumbering`: Morton-ordered `u32` box indices per level; `BoxIndex::of_octree` (collective; CH4.0d1b). |
| `src/interaction_manager.rs` | `V_LIST_DIRECTIONS` (CONVENTIONS §3.12) and the private per-key list rule `key_lists`; "The interaction lists" below. |
| `src/lists.rs` | `Csr`, `GroupedCsr` as `VList`/`Children`/`Parents`, `LevelLists`, `offset_index`, `NOFFSETS`, `NOCTANTS`. |
| `src/near.rs` | The near rule (Phase 6 T12; V pairs CH4.0d2): `LeafPair`, `VPair`, `LeafCounts`, `NearRule`, `NearPairs`. |
| `src/empty.rs` | The empty-box rule (CH4.0d1, CH4.0d1b): `EmptyBoxes`, the private `Occupancies`. |
| `src/global.rs` | The assigned `Global` locals (CH8.6a, CH8.7): `GlobalBox`, `GlobalLocals`, `FIRST_ASSIGNED_LEVEL`, the private `assign`. |
| `src/plan.rs` | `Plan::new`, `with_rules`, `with_rules_on` (collective), `from_key_types_with_rules` (local), `with_global_locals_on`, `PlanError`; held keys H and owners (Phase 5S T4, T5). |
| `src/store.rs` | `LevelBuffers` (locals windowed per level, CH8.1d), `LeafStore` and their slice types. |
| `src/exchange.rs` | The exchanges' module docs, `ExchangeError`, `Traffic`, `ExchangeTimes`, the shared helpers; one private submodule per exchange in `src/exchange/`, re-exported (Helmholtz group E). |
| `src/exchange/*.rs` | `source.rs`, `reduction.rs`, `top.rs` (`TopCap`, CH8.1b), `multipole.rs` (routing, `MultipoleBuffers`, CH8.8), `local.rs` (CH8.6a), `level.rs` (`LevelExchange`, the three's per-level exchange), `flight.rs` (non-blocking, Phase 5 T9). |
| `src/exchange_tree.rs` | The multipole exchange's forwarding tree (Phase 5S T8s; `tetraleaf-validate/results/phase5s-t8s.md`), `MultipoleRouting::Tree`. |
| `src/operator.rs` | `FmmSizes`, the level-batched `FmmOperator` and its batches, `PairOperator`, `PerPair`, `HostData` (Phase 5 T7). |
| `src/evaluator.rs` | `Evaluator`: the pass order, the host-data events, `ExchangeOptions`, the owned top tree (Phase 5S T5), the overlapped path (Phase 5 T9). |
| `src/redistribute.rs` | `Redistribution`: points to the owners of their leaves and results back (Phase 5 T5, Phase 5S T8). |
| `src/*_tests.rs` | Serial unit tests (74 in all), included by `#[path]`, one file per module; no MPI. |
| `tests/mpi_regressions/` | The one MPI-owning `#[test]` (`main.rs`, one module per family): the scenarios (`cases`), each against brute-force oracles; its module docs list the checks. |
| `tests/overlap_stress.rs` | One ignored MPI-owning test: 100 overlapped evaluations bit for bit the blocking one (by hand, 8 ranks, release). |
| `examples/plan_build_cost.rs` | Time and heap use of `Plan::new` (release, one rank); its counting allocator is the crate's one `unsafe`. |
| `examples/empty_box_counts.rs` | The empty boxes of Laplace's trees and the entries the empty-box rule leaves out, per level (CH4.0g; counts, no timing; not registered for `run-examples`). |
| `examples/redistribution_cost.rs` | Time and traffic of `Redistribution`, each part of `forward` and `backward` on the full and the library's path (CHA.22; not registered for `run-examples`). |

Read `src/plan.rs`, `src/lists.rs`, `src/evaluator.rs`, `src/redistribute.rs` and
`tests/mpi_regressions/` for how the API actually behaves; prose is a summary, they are the contract.

### Navigating the code

Follow the root navigation rules (LSP first; `rlst` sources in the registry cache, not
`../rlst`). `tetraleaf-octree` is the workspace sibling at `../tetraleaf-octree/src/…`. Within this
crate's small source modules (plus their `*_tests.rs` files), reading a whole
file beats either LSP or `grep`.

## The interaction lists

`Plan::from_key_types_with_rules(all_keys, nlevels, map, &PlanRules::default())` (local, from a
hand-built key map and a `PartitionMap`; what `src/plan_tests.rs` drives) applies the private per-key
rule `interaction_manager::key_lists` to every non-ghost held key but the pruned `Global` boxes of P2
and translates the lists to indices. The held keys are H, the octree's `all_keys`; `Plan::new` takes
the owners of the top-tree keys from its `PartitionMap` locally. The rule is **local — no
collectives**; `Plan::new` adds two all-reduces (the level count, and validation agreed
on every rank). The module docs of `src/interaction_manager.rs` and `src/lists.rs` are
the contract; the points that matter most when changing them:

- **Rows for every box.** A box view of level l has one row per held box of the level,
  ghosts included (with empty rows); a leaf view has one row per local leaf of the
  level. Inapplicable lists (U and W for interior boxes, V and X at levels 0 and 1)
  are empty rows. Rows never contain the box itself, except the near list (U plus the
  leaf itself, design §12 decision 1a).
- **Row order and pruning.** Near and X rows by the entry leaf's (level, key) (P1). A `Global` box
  has its global M2M row on its owner only; a `Global` box that is not an ancestor of the rank's own
  coarse blocks (P2) has no V, X or L2L rows (distributed-fmm.md §5.1, §3.6).
- **Adjacency** means the closed cubes share at least a vertex and neither box
  is an ancestor of the other. Boxes may be at different levels.
- **It relies on the octree's guarantees**: complete, 2:1 balanced across all
  26 directions, plus the one-cell same-level ghost halo. Those let the rule decide
  everything from a neighbour's leaf/interior classification and Morton
  arithmetic without looking children up. If `tetraleaf-octree` ever relaxes balance
  or shrinks the halo, the `.expect`/`debug_assert`s in the rule fire.
- **Every listed key is a held key**, with its own `KeyType` — and, for a ghost, its
  owner rank via `KeyType::ghost_rank`. This holds only when the octree is built with
  `OctreeOptions::with_ghost_children(true)`; `Plan::new` returns
  `PlanError::MissingGhostChildren` otherwise, and checks every entry, the parent of
  every box with rows, every child of a non-ghost interior box and every own coarse
  block (the held-key check; no rank holds another rank's block unless H names it).
- **Listed boxes are routinely ghosts** — V and W entries are children of remote
  neighbours. `exchange` moves their data; the plan provides topology only.
- **The pool** (`PlanRules::pool`, Helmholtz CH4.0k): the held keys' checks and each level's rows built
  in contiguous ranges of boxes on the caller's pool, joined in order on the calling thread (which allocates every array, CH4.0k's D9);
  the serial plan bit for bit and its first error (`a_plan_on_a_pool_is_the_serial_plan`, whose unit-test
  build splits levels from 8 boxes; `mpi_regressions`' empty-box plan on 3 threads, whose levels split from
  4096 boxes only). No collective runs on
  the pool, so `NearRule`'s predicates are `Sync`; a predicate's memo is per thread (tetraleaf-exec's
  `ParentCache`).
- **The rules are optional and change nothing when off.** `Plan::new` is `with_rules` with no rule,
  bit for bit; `with_rules_on` on a prebuilt `BoxIndex::of_octree` is `with_rules`' plan bit for bit
  (`PlanError::IndexMismatch` for an index of other keys).
- **The near rule** (`src/near.rs`) is kernel-agnostic: the operator supplies the predicate and
  the counts, the plan only applies it to W entries that are leaves and X entries of leaves, and
  with `NearRule::with_v_pairs` to V entries of leaves that are leaves, locally, keeping the near
  rows' (level, key) order. `NearRule::new` offers no V pair, so Laplace's plan is unchanged. Never
  put cost constants or kernel arithmetic here, and never convert an interior W box (its points are
  in leaves no list names). A missing count is `PlanError::MissingCount`.
- **The empty-box rule** (`src/empty.rs`) is kernel-agnostic too: it only shortens rows, never
  reorders them, from the points of each box's whole subtree (counts by key, so every rank and one
  rank leave out the same entries; a top-tree key's counts come from every rank's blocks). It leaves
  out exact zeros only (a zero multipole, a local no point reads), so an operator's output equals the
  rule off's as values, −0 and +0 equal. The exchanges follow the rows; the octant batches of an M2M
  view are then no longer complete (the recorder checks batch o against the rows).
- **The assigned `Global` locals** (`PlanRules::global_locals`, `src/global.rs`): each shared
  ancestor of level ≥ 2 goes to one sharer by weight (descending, key ascending, lowest rank on
  ties; sharers' weights must agree, `PlanError::GlobalWeights`); the others' V, X and L2L rows of it
  are empty. The local builds ignore it. `with_global_locals_on` gives `with_rules_on`'s plan bit for
  bit. Without the rule every plan, event and collective is unchanged.

## Stores and exchanges

- `LevelBuffers::chunk(t)` takes the box index; positional code adds `first()` (the locals are
  windowed per level, `Plan::local_window`).
- Every multipole a rank reads arrives once, over the reduction, the replicated top R and the
  multipole exchange. Each exchange names the slots it reads and writes.
- `MultipoleRouting::Direct` (per-level rlst communicators) is the oracle of the forwarding tree
  (`Tree`, the default): the same lists, receive buffers and store bits under both.
- `MultipoleBuffers::Shared` (one scratch and one receive buffer, each the largest level's;
  `PerLevel` the default, Laplace's): a level's `receive_buffer` is valid until the next level's
  forward; the overlapped exchange and stages refuse it on every rank before any communication.
- Zero levels (`ExchangeOptions::zero_levels`, Helmholtz CH2.3e; the `exchange` module docs): the
  operator promises the multipoles and locals of levels 0..n stay zero; no exchange moves them (no
  ghost, no call, no need of R), agreed at build. 0 (Laplace's) changes no list, call or bit.
- `TopCap`: the replicated top is capped in boxes and, as an option Laplace does not take, in bytes
  per rank (`TopExchange::with_cap`).
- `LocalExchange` runs only under the assigned `Global` locals (after each level of
  `Plan::global_local_levels`); without the rule, no collective. The overlapped stages panic on such
  a plan, on every rank before any communication.
- `Redistribution`: within a leaf, items in (origin rank, origin position) order; `forward` and
  `backward` are point to point along the routes, no collective; `forward`'s bits equal the dense
  all-to-all-v of the same payloads (the test oracle). Since Helmholtz CHA.22 (the module docs,
  "Paths") a rank that `stays_local` (one rank, the items on their owners) moves the values in one
  pass between the caller's slices, and values already in send order are sent from the caller's
  slice; since CHA.22a a rank that exchanges packs by a gather into the send buffer and unpacks by a gather out of a
  receive scratch (one pass each, index arrays of the permutation and its inverse); `with_full_paths` (doc-hidden) runs
  every part as before, the copy and the reorders in place by cycles, and is the trusted path
  (`check_paths` in `tests/mpi_regressions/`, bit for bit); `forward_into_timed`,
  `backward_into_timed` and `RedistributionTimes` (doc-hidden) time the parts.

## Host data

`docs/design/distributed-fmm.md` §6. Outside the level calls the evaluator touches its
host stores in exactly five places: `reset`'s zeroing and the four exchanges (the
`evaluator` module docs, "Host data"). Around each it calls `FmmOperator::host_data`
with a `HostData` event and the index lists the movement uses: `Reset`;
`SendSources`/`ReceivedSources`; per reduction level, deepest first,
`SendReduction`/`ReceivedReduction`, each pair before the global M2M that
reads it; `SendMultipoles` (once, after the reduction and before the all-gather of the
replicated top) and `ReceivedTop`; `ReceivedMultipoles` per level. 5 + nlevels + 2 D events per
evaluation (D the deepest block level, the same on every rank), with empty lists and D = 0 on one
rank. Under the assigned `Global` locals (a rule Laplace never sets) also
`SendGlobalLocals`/`ReceivedGlobalLocals` per level of `Plan::global_local_levels`, after the level's
downward calls; `tetraleaf-exec`'s device operator treats them as unreachable.

- **Operators that keep their own copies** of the stores (a device operator, the shadow
  of `tetraleaf-exec`'s tests) must: zero their multipoles, locals and target output at
  `Reset`; write the values of the listed leaves, blocks and boxes into the host store
  at a "send" event; copy the listed slots from the host store or the packed buffers at
  a "received" event; and learn the caller's data (points, charges) from the caller.
  Nothing else of the evaluator touches a store.
- **Keep the coverage exact.** A new read or write of a store by the evaluator or an
  exchange needs an event (or a list in an existing one), the recorder's checks in
  `tests/mpi_regressions/`, and the shadow check of `tetraleaf-exec`
  (`tests/shadow/`), which must stay bit for bit the plain operator on every rank count
  and must differ with the hook disabled.
- The default `host_data` does nothing, and `PerPair` and the Laplace operator keep it:
  the host path is unchanged bit for bit. Never move data, add a collective or change the
  exchange or accumulation order to fire an event.

## Overlap

`docs/design/distributed-fmm.md` §8, decisions 9 and 10 of docs/phase5/README.md; the
`evaluator` module docs, "Overlap", and the `exchange` module docs, "Non-blocking
exchanges", are the contract.

- **Order-preserving only.** `evaluate_overlapped` makes the calls of `evaluate` in the
  same order; only the exchanges move. The output and every store are bit for bit the blocking
  path's; `tests/mpi_regressions/` and `tetraleaf-exec`'s `tests/mpi_exec/` check it. Never reorder a
  level call or an accumulation for overlap (decision 9 offers no reordering).
- **The forwarding tree**: its forwards resend chunks from the staging buffer, never a store, so the
  events are those of the direct exchange; each forward is posted once its inputs have arrived, in
  `test` and in `wait(level)`. Every rank waits for the levels in the same order; never block on a
  message before posting the forwards whose inputs have arrived, or ranks deadlock.
- **Mechanism.** Scoped rsmpi point-to-point (`mpi::request::scope`,
  `immediate_send`/`immediate_receive_into`, `Request::test`/`wait`), never
  `RequestCollection::test_some`/`wait_some`/`test_any` (they panic in rsmpi 0.8.2 once
  every request has completed), never raw MPI or `unsafe`. A request cannot outlive its
  scope, so an overlapped stage is one method that posts, works and waits. A panic inside the
  work with requests pending aborts the process (rsmpi).
- **Progress.** A `test` after every level call, on the calling thread; no worker thread
  calls MPI. The all-gather of the replicated top stays a blocking all-gather-v, inside
  the far field. In the reduction every rank posts level l's sends before it waits for
  level l (deepest first), or ranks deadlock.
- **Events.** The same kinds with the same lists, in the same order among themselves
  (`operator` module docs, "Host data"); keep `expected_overlapped_calls` and the shadow
  check of `tetraleaf-exec` in step with any change.
- **Times.** `OverlapTimes` are for reports only: nothing depends on them, and no test asserts one.

## Dependencies

- All dependencies come from the root `[workspace.dependencies]`, and the package
  fields `edition`, `license`, `homepage` and `repository` from `[workspace.package]`.
  The crate adds the features it needs (`rlst` with `mpi`).
- `rayon` (Helmholtz CH4.0k) for `PlanRules::pool` only: the caller's pool, never the global one.
- `tetraleaf-octree` is the workspace path dependency on `../tetraleaf-octree`. Keep it that way: do not
  switch to a git or crates.io source, which can diverge from the workspace copy.
- `rlst` and `mpi` (rsmpi) come from crates.io. The crate uses rlst's `distributed_tools`
  (`GhostCommunicator`, `ChunkSizes`, `SparseRoutes`, `sparse_all_to_allv`; `all_to_allv` and
  `array_tools::gather_to_all` in the tests). `rand_chacha` and tetraleaf-test-support (the tests'
  generator) are dev-dependencies.

## Crate checks

The root checks cover this crate. For this crate alone, add `-p tetraleaf-plan` (e.g.
`RUST_MIN_STACK=8388608 cargo test -p tetraleaf-plan`).

`cargo test -p tetraleaf-plan` gives the unit tests plus the integration test **on one rank
only**. It exercises no ghost exchange and no ghost layer, which is where the
interesting bugs are.

### Multi-rank runs

CI runs `mpi_regressions` in debug at 2 and 4 ranks on every pull request (the
`run-tests-mpi` job, root `AGENTS.md`, "Checks"). 8 ranks and any ignored test stay by
hand, on the development Mac and on locust (tools/gh200/README.md, "MPI at n ranks"), and so does
the run before you push.

For any change touching the plan, the lists, the exchanges, the evaluator or the
redistribution (whose ghost-dependent and global-level paths only exist on more than one rank),
build the test binary and launch it under MPI, under an external timeout:

```sh
cargo test -p tetraleaf-plan --test mpi_regressions --no-run   # note the executable path it prints
RUST_MIN_STACK=8388608 timeout 600 mpiexec -n 2 target/debug/deps/mpi_regressions-<hash> --test-threads=1
RUST_MIN_STACK=8388608 timeout 600 mpiexec -n 4 target/debug/deps/mpi_regressions-<hash> --test-threads=1
```

Use the executable Cargo prints, not the sibling `.d` file, and note the hash
changes on rebuild.

On macOS, add the loopback flags from the root `AGENTS.md` (and `HWLOC_COMPONENTS=-darwin` on the M6):

```sh
mpiexec --mca btl_tcp_if_include lo0 --mca oob_tcp_if_include lo0 -n 4 <exe> --test-threads=1
```

`tests/mpi_regressions/` is the crate's multi-rank run. No example of this crate is
registered for the weekly `run-examples` job; to have one run there at 3 ranks,
register it with `[[example]]` and `[package.metadata.example.<name>.templated-examples]`
as the root `AGENTS.md` describes.

## Octree input and MPI discipline

Octree fine keys must be valid Morton keys at level `DEEPEST_LEVEL` (16) —
`Octree::new` validates this and panics naming the offending key, so build them
with `points_to_morton(&points, DEEPEST_LEVEL as usize, &bbox)`. Point arrays
are `[3, npoints]`, one point per **column**; `PhysicalBox` is
`[xmin, ymin, zmin, xmax, ymax, zmax]`. Build the octree with
`OctreeOptions::with_ghost_children(true)`; `Plan::new` requires it.

**MPI discipline.** The root MPI rules apply; several test scenarios exist precisely
to cover empty and uneven ranks. `tests/mpi_regressions/` owns the one MPI
initialisation for `tests/`; do not add a second independently initialising test
there. Globally empty octree construction is not covered by any test and should not
be assumed to work.

## Conventions

- Match the existing module layout and rustdoc style. Cite the design as
  `design §x.y` (`docs/design/fmm-plan-redesign.md`) and conventions as
  `CONVENTIONS §3.x`.
- Keep topology tests deterministic and free of translation operators. Serial
  helper tests go next to the helpers (`src/*_tests.rs`, included with `#[path]`);
  anything needing MPI goes in `tests/` or `examples/`.
- Coverage: the serial tests check the per-key rule against hand counts and a brute-force
  geometric oracle, and the index-form views against it; every `tests/mpi_regressions/` scenario
  compares all four index-form lists of every local non-ghost box against a brute-force oracle over
  the gathered global tree, runs the exchanges, a repeated evaluation, the recording operator, the
  one-rank comparison, the redistribution and each rule. Scenarios cover refinement caps (`graded
  corner blob`), duplicate keys (`dense max-level leaf`), empty populations, and uneven and empty ranks.
- Add new `tests/mpi_regressions/` scenarios to the existing `cases` array (`main.rs`) rather
  than as new `#[test]` functions, so MPI ownership stays with one test. The scenario
  set must not shrink.
- Keep the local `../tetraleaf-octree` path dependency unless asked to change it.
- Changes go to the code as it is; there is no parallel reference implementation to keep (Phase 3
  T7 removed the map-based API).
- Do not add a test FMM that propagates values exactly (Phase 5 T2 removed the index FMM): the
  values of the passes are `tetraleaf-exec`'s to check, against the direct sum and, on several
  ranks, against one rank (docs/phase5/README.md).
